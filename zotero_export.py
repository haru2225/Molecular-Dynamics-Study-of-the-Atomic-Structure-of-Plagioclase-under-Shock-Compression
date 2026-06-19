#!/usr/bin/env python3
"""Export a Zotero library or collection to BibTeX/BibLaTeX via the Web API."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path


DEFAULT_API_BASE = "https://api.zotero.org"


def load_env(path: Path) -> None:
    if not path.exists():
        return
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip().strip('"').strip("'")
        if key and key not in os.environ:
            os.environ[key] = value


def env(name: str, default: str | None = None) -> str | None:
    value = os.environ.get(name)
    return value if value not in (None, "") else default


def is_local_api(api_base: str) -> bool:
    return api_base.startswith("http://localhost:23119") or api_base.startswith("http://127.0.0.1:23119")


def library_prefix(library_type: str, library_id: str) -> str:
    if library_type not in {"user", "group"}:
        raise ValueError("library type must be 'user' or 'group'")
    plural = "users" if library_type == "user" else "groups"
    return f"/{plural}/{library_id}"


def request(url: str, api_key: str | None, accept: str = "*/*") -> tuple[bytes, dict[str, str]]:
    headers = {
        "Zotero-API-Version": "3",
        "User-Agent": "Kono-manuscript-zotero-export/1.0",
        "Accept": accept,
    }
    if api_key:
        headers["Zotero-API-Key"] = api_key
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=60) as response:
            return response.read(), dict(response.headers.items())
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Zotero API returned HTTP {exc.code}: {body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Could not reach Zotero API: {exc}") from exc


def next_link(headers: dict[str, str]) -> str | None:
    link_header = headers.get("Link") or headers.get("link")
    if not link_header:
        return None
    for part in link_header.split(","):
        if 'rel="next"' in part:
            match = re.search(r"<([^>]+)>", part)
            if match:
                return match.group(1)
    return None


def endpoint(args: argparse.Namespace) -> str:
    prefix = library_prefix(args.library_type, args.library_id)
    api_base = args.api_base.rstrip("/")
    if args.list_collections:
        return f"{api_base}{prefix}/collections"
    if args.collection_key:
        item_scope = "items/top" if args.top_only else "items"
        return f"{api_base}{prefix}/collections/{args.collection_key}/{item_scope}"
    item_scope = "items/top" if args.top_only else "items"
    return f"{api_base}{prefix}/{item_scope}"


def export_bibliography(args: argparse.Namespace) -> None:
    params = {
        "format": args.export_format,
        "limit": str(args.limit),
        "sort": args.sort,
        "direction": args.direction,
    }
    url = endpoint(args) + "?" + urllib.parse.urlencode(params)

    chunks: list[str] = []
    pages = 0
    while url:
        body, headers = request(url, args.api_key, accept="text/plain, */*")
        text = body.decode("utf-8", errors="replace").strip()
        if text:
            chunks.append(text)
        pages += 1
        url = next_link(headers)
        if url:
            time.sleep(args.pause)

    output = Path(args.output)
    if output.exists() and args.backup:
        backup = output.with_suffix(output.suffix + ".bak")
        shutil.copy2(output, backup)

    output.write_text("\n\n".join(chunks).rstrip() + "\n", encoding="utf-8")
    print(f"Wrote {output} from {pages} Zotero API page(s).")


def list_collections(args: argparse.Namespace) -> None:
    params = {"format": "json", "limit": str(args.limit)}
    url = endpoint(args) + "?" + urllib.parse.urlencode(params)
    while url:
        body, headers = request(url, args.api_key, accept="application/json")
        import json

        for collection in json.loads(body.decode("utf-8")):
            data = collection.get("data", {})
            print(f"{data.get('key')}\t{data.get('name')}")
        url = next_link(headers)
        if url:
            time.sleep(args.pause)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--env-file", default=".env")
    parser.add_argument("--api-base", default=None)
    parser.add_argument("--api-key", default=None)
    parser.add_argument("--library-type", choices=["user", "group"], default=None)
    parser.add_argument("--library-id", default=None)
    parser.add_argument("--collection-key", default=None)
    parser.add_argument("--output", default=None)
    parser.add_argument("--export-format", choices=["bibtex", "biblatex", "ris"], default=None)
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--pause", type=float, default=0.2)
    parser.add_argument("--sort", default="dateModified")
    parser.add_argument("--direction", choices=["asc", "desc"], default="asc")
    parser.add_argument("--top-only", action="store_true", help="export only top-level items")
    parser.add_argument("--no-backup", dest="backup", action="store_false")
    parser.add_argument("--list-collections", action="store_true")
    parser.set_defaults(backup=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    load_env(Path(args.env_file))

    args.api_key = args.api_key or env("ZOTERO_API_KEY")
    args.api_base = args.api_base or env("ZOTERO_API_BASE", DEFAULT_API_BASE)
    args.library_type = args.library_type or env("ZOTERO_LIBRARY_TYPE", "user")
    args.library_id = args.library_id or env("ZOTERO_LIBRARY_ID")
    if not args.library_id and is_local_api(args.api_base):
        args.library_id = "0"
    args.collection_key = args.collection_key or env("ZOTERO_COLLECTION_KEY")
    args.output = args.output or env("ZOTERO_OUTPUT", "references_zotero.bib")
    args.export_format = args.export_format or env("ZOTERO_EXPORT_FORMAT", "bibtex")

    if not args.library_id:
        print("Missing ZOTERO_LIBRARY_ID. Copy .env.example to .env and fill it in.", file=sys.stderr)
        return 2
    if not args.api_key and not is_local_api(args.api_base):
        print("Missing ZOTERO_API_KEY. Private Web API libraries require an API key.", file=sys.stderr)
        return 2

    try:
        if args.list_collections:
            list_collections(args)
        else:
            export_bibliography(args)
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
