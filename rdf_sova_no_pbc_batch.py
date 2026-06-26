#!/usr/bin/env python3
"""Batch SOVA non-PBC pair-distance histograms over all (material, pressure) runs.

3 materials x 4 pressures = 12 combinations, one worker process per combination
(1 thread each, 12 total). Inside each worker, the four trajectory states -
1) initial, 2) progress, 3) full, 4) after_full - are processed in that order,
single-threaded (workers=1), since the outer pool already uses all 12 cores.
"""

from __future__ import annotations

import argparse
import csv
import itertools
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rdf_sova_no_pbc_simple import TYPE_TO_SYMBOL, load_frame, parallel_atom_pair_hist

MATERIALS = ("albite", "anorthite", "labradorite")
PRESSURES = (17, 25, 35, 50)
STATES = ("initial", "progress", "full", "after_full")  # 1, 2, 3, 4

DUMP_NAME = {
    "albite": "shockz-{pressure}GPa.lammpstrj",
    "anorthite": "shockz-anorthite-{pressure}GPa.lammpstrj",
    "labradorite": "shockz-labradorite-{pressure}GPa.lammpstrj",
}

# Requested complete-compression steps, rounded to the available 100-step dump.
FULL_STEP = {
    ("albite", 17): 1800, ("albite", 25): 1700,
    ("albite", 35): 1500, ("albite", 50): 2600,
    ("anorthite", 17): 2100, ("anorthite", 25): 1800,
    ("anorthite", 35): 1600, ("anorthite", 50): 1300,
    ("labradorite", 17): 1500, ("labradorite", 25): 1600,
    ("labradorite", 35): 1300, ("labradorite", 50): 1300,
}

# timestep [ps]; Albite 50 GPa is 0.0025 ps (2600 steps = 6.50 ps).
DT_PS = {("albite", 50): 0.0025}
DEFAULT_DT_PS = 0.005
DUMP_EVERY = 100
AFTER_FULL_PS = 2.5


def nearest_dump_step(step: int) -> int:
    return int(round(step / DUMP_EVERY) * DUMP_EVERY)


def requested_step(material: str, pressure: int, state: str, progress_step: int | None) -> int | None:
    """Return the dump step for ``state``, or None if it cannot be determined."""
    if state == "initial":
        return 0
    if state == "progress":
        return None if progress_step is None else nearest_dump_step(progress_step)
    if (material, pressure) not in FULL_STEP:
        return None
    full = FULL_STEP[(material, pressure)]
    if state == "full":
        return full
    dt = DT_PS.get((material, pressure), DEFAULT_DT_PS)
    return nearest_dump_step(full + round(AFTER_FULL_PS / dt))


def save_histogram(outdir: Path, stem: str, atoms: object, r: np.ndarray, hist: np.ndarray, dr: float) -> None:
    labels = [f"{a}-{b}" for a, b in atoms.pairs]
    outdir.mkdir(parents=True, exist_ok=True)

    total = np.sum(hist, axis=1)
    with (outdir / f"{stem}_atom_pair_hist.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["r_A", *labels, "all_pairs_total"])
        writer.writerows(zip(r, *hist.T, total, strict=True))

    fig, axes = plt.subplots(1, len(labels), figsize=(4 * len(labels), 3))
    for ax, h, label in zip(np.atleast_1d(axes), hist.T, labels):
        ax.bar(r, h, width=dr * 0.8, label=label)
        ax.set_xlabel("r (Angstrom)")
        ax.set_ylabel("Number of atoms")
        ax.legend()
    fig.tight_layout()
    fig.savefig(outdir / f"{stem}_atom_pair_hist.png")
    plt.close(fig)


def process_combination(material: str, pressure: int, progress_step: int | None, dr: float, outdir: Path) -> None:
    """Run states 1-4 sequentially, single-threaded, for one (material, pressure)."""
    dump = Path(DUMP_NAME[material].format(pressure=pressure))
    for state in STATES:
        step = requested_step(material, pressure, state, progress_step)
        if step is None:
            print(f"[{material} {pressure}GPa] skip state={state}: no step available")
            continue
        stem = f"{material}_{pressure}GPa_{state}_step{step}"
        try:
            atoms = load_frame(dump, step, TYPE_TO_SYMBOL[material])
        except (FileNotFoundError, ValueError) as exc:
            print(f"[{material} {pressure}GPa] skip state={state}: {exc}")
            continue
        r, hist = parallel_atom_pair_hist(atoms, dr, workers=1)
        save_histogram(outdir, stem, atoms, r, hist, dr)
        print(f"[{material} {pressure}GPa] done state={state} (step={step})")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--progress-step", type=int, default=None,
                         help="shock-propagation step before 100-step rounding, shared across all "
                              "combinations; state=progress is skipped for any run if omitted")
    parser.add_argument("--dr", type=float, default=0.05, help="histogram bin width in Angstrom")
    parser.add_argument("--outdir", type=Path, default=Path("rdf_sova_no_pbc"))
    args = parser.parse_args()

    combinations = list(itertools.product(MATERIALS, PRESSURES))
    with ProcessPoolExecutor(max_workers=len(combinations)) as executor:
        futures = [
            executor.submit(process_combination, material, pressure, args.progress_step, args.dr, args.outdir)
            for material, pressure in combinations
        ]
        for future in futures:
            future.result()


if __name__ == "__main__":
    main()
