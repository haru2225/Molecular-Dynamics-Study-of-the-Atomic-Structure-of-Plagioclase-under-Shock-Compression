import argparse
import csv
import datetime
import json
import os
import sys
import warnings
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")
warnings.filterwarnings("ignore", category=FutureWarning, module="MLSI.DG_CNN_tools")

import numpy as np
import torch
from ovito.data import NearestNeighborFinder
from ovito.io import export_file, import_file
from tqdm import tqdm

from MLSI.DG_CNN_tools import Restored_Model


DEFAULT_DATA_FILES = (
    "data-plagio-collapsed.shockNEMD_x2y2z12.data",
    "albite-data101.shockNEMD_x3y2z8.data",
    "data-anorthite.shockNEMD_x2y2z7.data",
)


def find_latest_model(training_dir):
    candidates = []
    for path in Path(training_dir).iterdir():
        if not path.is_dir():
            continue
        if (path / "settings.json").is_file() and (
            path / "torch_checkpoint_best.tar"
        ).is_file():
            candidates.append(path)
    if not candidates:
        raise FileNotFoundError(f"No trained model found under {training_dir}")
    return max(candidates, key=lambda p: (p / "torch_checkpoint_best.tar").stat().st_mtime)


def sample_indices(data, n_samples, rng, uniform_types):
    count = data.particles.count
    n_samples = min(n_samples, count)
    if not uniform_types:
        return rng.choice(np.arange(count), size=n_samples, replace=False)

    particle_types = np.asarray(data.particles["Particle Type"])
    types = np.unique(particle_types)
    chunks = []
    base = n_samples // len(types)
    extra = n_samples % len(types)
    for i, particle_type in enumerate(types):
        type_indices = np.where(particle_types == particle_type)[0]
        size = min(len(type_indices), base + (1 if i < extra else 0))
        chunks.append(rng.choice(type_indices, size=size, replace=False))
    indices = np.concatenate(chunks)
    rng.shuffle(indices)
    return indices


def local_structure(data, finder, center_index, num_pts):
    points = np.zeros((num_pts, 3), dtype=np.float32)
    for i, neigh in enumerate(finder.find(int(center_index))):
        points[i] = neigh.delta
    norm = np.linalg.norm(points[0])
    if norm == 0:
        raise ValueError(f"Zero nearest-neighbor distance at atom index {center_index}")
    points /= norm
    return points


def classify_batch(model, batch, device):
    points = torch.from_numpy(np.asarray(batch, dtype=np.float32)).to(device)
    points = points.permute(0, 2, 1)
    with torch.no_grad():
        pred = model(points).softmax(dim=1)
        score, structure = torch.max(pred, 1)
    return structure.cpu().numpy(), score.cpu().numpy()


def classify_file(model, data_file, args, rng, output_dir):
    pipeline = import_file(data_file)
    data = pipeline.compute()
    num_pts = int(model.settings["num_pts"])
    indices = sample_indices(data, args.samples, rng, args.uniform_types)
    finder = NearestNeighborFinder(num_pts, data)

    device = torch.device("cpu")
    model.settings["device"] = device
    model.model.to(device)
    model.model.eval()

    structures = np.full(data.particles.count, -2, dtype=int)
    scores = np.zeros(data.particles.count, dtype=np.float32)
    sampled_mask = np.zeros(data.particles.count, dtype=bool)
    sampled_structures = []
    sampled_scores = []

    batch = []
    batch_indices = []
    for center_index in tqdm(indices, desc=Path(data_file).name, leave=False):
        batch.append(local_structure(data, finder, center_index, num_pts))
        batch_indices.append(center_index)
        if len(batch) == args.batch_size:
            pred, score = classify_batch(model, batch, device)
            structures[batch_indices] = pred
            scores[batch_indices] = score
            sampled_mask[batch_indices] = True
            sampled_structures.append(pred)
            sampled_scores.append(score)
            batch = []
            batch_indices = []

    if batch:
        pred, score = classify_batch(model, batch, device)
        structures[batch_indices] = pred
        scores[batch_indices] = score
        sampled_mask[batch_indices] = True
        sampled_structures.append(pred)
        sampled_scores.append(score)

    sampled_structures = np.concatenate(sampled_structures)
    sampled_scores = np.concatenate(sampled_scores)
    structures[sampled_mask & (scores < args.cutoff)] = -1
    sampled_structures = np.where(sampled_scores < args.cutoff, -1, sampled_structures)

    data.particles_.create_property("Structure", data=structures)
    data.particles_.create_property("Score", data=scores)

    stem = Path(data_file).name
    if args.export_xyz:
        xyz_path = output_dir / f"{stem}.sampled_cpu_mlsi.xyz"
        export_file(
            data,
            str(xyz_path),
            "xyz",
            columns=[
                "Particle Identifier",
                "Particle Type",
                "Position.X",
                "Position.Y",
                "Position.Z",
                "Structure",
                "Score",
            ],
        )
    else:
        xyz_path = None

    mapping = {int(k): v for k, v in model.settings["classes"].items()}
    mapping[-1] = "Other"
    mapping[-2] = "NotSampled"
    counts = {}
    for value in sampled_structures:
        label = mapping[int(value)]
        counts[label] = counts.get(label, 0) + 1

    rows = []
    sampled_total = len(sampled_structures)
    for label, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
        mask = np.array([mapping[int(v)] == label for v in sampled_structures])
        rows.append(
            {
                "phase": label,
                "count": int(count),
                "fraction": count / sampled_total,
                "percent": 100.0 * count / sampled_total,
                "mean_score": float(sampled_scores[mask].mean()) if mask.any() else 0.0,
            }
        )

    return {
        "file": data_file,
        "atom_count": data.particles.count,
        "sampled_atoms": sampled_total,
        "xyz": str(xyz_path) if xyz_path else "",
        "rows": rows,
    }


def write_summary(results, output_dir, metadata):
    json_path = output_dir / "cpu_mlsi_sampled_phase_fractions.json"
    with json_path.open("w") as f:
        json.dump({"metadata": metadata, "results": results}, f, indent=2)

    csv_path = output_dir / "cpu_mlsi_sampled_phase_fractions.csv"
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "file",
                "atom_count",
                "sampled_atoms",
                "phase",
                "count",
                "fraction",
                "percent",
                "mean_score",
                "xyz",
            ],
        )
        writer.writeheader()
        for result in results:
            for row in result["rows"]:
                writer.writerow(
                    {
                        "file": result["file"],
                        "atom_count": result["atom_count"],
                        "sampled_atoms": result["sampled_atoms"],
                        "xyz": result["xyz"],
                        **row,
                    }
                )
    return json_path, csv_path


def main():
    parser = argparse.ArgumentParser(
        description="CPU-only MLSI-style sampled classification for OVITO-readable files."
    )
    parser.add_argument("data_files", nargs="*", default=DEFAULT_DATA_FILES)
    parser.add_argument("--model-dir", default=None)
    parser.add_argument("--training-dir", default="training")
    parser.add_argument("--samples", type=int, default=2000)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--cutoff", type=float, default=0.5)
    parser.add_argument("--seed", type=int, default=123456)
    parser.add_argument("--uniform-types", action="store_true")
    parser.add_argument("--export-xyz", action="store_true")
    parser.add_argument("--output-dir", default=None)
    args = parser.parse_args()

    torch.set_num_threads(max(1, min(os.cpu_count() or 1, 8)))
    model_dir = Path(args.model_dir) if args.model_dir else find_latest_model(args.training_dir)
    output_dir = Path(args.output_dir) if args.output_dir else Path(
        "sampled_phase_fractions"
    ) / datetime.datetime.now().strftime("cpu_mlsi_%Y%m%d-%H%M%S")
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Model: {model_dir}")
    print(f"Device: CPU")
    print(f"Samples per file: {args.samples}")
    model = Restored_Model(str(model_dir))
    model.settings["device"] = torch.device("cpu")
    model.model.to(model.settings["device"])

    rng = np.random.default_rng(args.seed)
    results = [
        classify_file(model, data_file, args, rng, output_dir)
        for data_file in args.data_files
    ]

    metadata = {
        "model_dir": str(model_dir),
        "device": "cpu",
        "samples_per_file": args.samples,
        "batch_size": args.batch_size,
        "cutoff": args.cutoff,
        "seed": args.seed,
        "uniform_types": args.uniform_types,
        "export_xyz": args.export_xyz,
    }
    json_path, csv_path = write_summary(results, output_dir, metadata)
    print(f"Wrote {json_path}")
    print(f"Wrote {csv_path}")

    for result in results:
        print(result["file"])
        for row in result["rows"]:
            print(
                f"  {row['phase']}: {row['percent']:.2f}% "
                f"({row['count']}/{result['sampled_atoms']}, score {row['mean_score']:.3f})"
            )


if __name__ == "__main__":
    main()
