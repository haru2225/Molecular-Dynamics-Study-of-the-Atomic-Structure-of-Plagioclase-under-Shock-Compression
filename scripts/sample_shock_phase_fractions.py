import argparse
import csv
import datetime
import json
import os
import warnings
from pathlib import Path

warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")

import numpy as np
import torch
from ovito.data import NearestNeighborFinder
from ovito.io import import_file
from tqdm import tqdm

from Model import Restored_Model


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
    if n_samples > count:
        n_samples = count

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


def classify_file(model, data_file, n_samples, batch_size, rng, uniform_types):
    pipeline = import_file(data_file)
    data = pipeline.compute()
    num_pts = int(model.settings["num_pts"])
    indices = sample_indices(data, n_samples, rng, uniform_types)
    finder = NearestNeighborFinder(num_pts, data)

    device = model.device
    counts = {label: 0 for label in model.mapping.values() if isinstance(label, str)}
    confidence_sums = {label: 0.0 for label in counts}
    total = 0

    batch = []
    for center_index in tqdm(indices, desc=Path(data_file).name, leave=False):
        batch.append(local_structure(data, finder, center_index, num_pts))
        if len(batch) == batch_size:
            total += classify_batch(model, batch, device, counts, confidence_sums)
            batch = []
    if batch:
        total += classify_batch(model, batch, device, counts, confidence_sums)

    rows = []
    for label, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
        if count == 0:
            mean_confidence = 0.0
        else:
            mean_confidence = confidence_sums[label] / count
        rows.append(
            {
                "phase": label,
                "count": count,
                "fraction": count / total if total else 0.0,
                "percent": 100.0 * count / total if total else 0.0,
                "mean_confidence": mean_confidence,
            }
        )

    return {
        "file": data_file,
        "atom_count": data.particles.count,
        "sampled_atoms": total,
        "rows": rows,
    }


def classify_batch(model, batch, device, counts, confidence_sums):
    points = torch.from_numpy(np.asarray(batch, dtype=np.float32)).to(device)
    points = points.permute(0, 2, 1)
    with torch.no_grad():
        logits = model(points)
        probs = torch.softmax(logits, dim=1)
        conf, pred = probs.max(dim=1)
    pred = pred.cpu().numpy()
    conf = conf.cpu().numpy()
    for class_index, confidence in zip(pred, conf):
        label = model.mapping[int(class_index)]
        counts[label] += 1
        confidence_sums[label] += float(confidence)
    return len(batch)


def write_outputs(results, output_dir, metadata):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    json_path = output_dir / "sampled_phase_fractions.json"
    with json_path.open("w") as f:
        json.dump({"metadata": metadata, "results": results}, f, indent=2)

    csv_path = output_dir / "sampled_phase_fractions.csv"
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=(
                "file",
                "atom_count",
                "sampled_atoms",
                "phase",
                "count",
                "fraction",
                "percent",
                "mean_confidence",
            ),
        )
        writer.writeheader()
        for result in results:
            for row in result["rows"]:
                writer.writerow(
                    {
                        "file": result["file"],
                        "atom_count": result["atom_count"],
                        "sampled_atoms": result["sampled_atoms"],
                        **row,
                    }
                )
    return json_path, csv_path


def main():
    parser = argparse.ArgumentParser(
        description="Estimate phase fractions by classifying sampled atoms from LAMMPS data files."
    )
    parser.add_argument("data_files", nargs="*", default=DEFAULT_DATA_FILES)
    parser.add_argument("--model-dir", default=None)
    parser.add_argument("--training-dir", default="training")
    parser.add_argument("--samples", type=int, default=2000)
    parser.add_argument("--batch-size", type=int, default=128)
    parser.add_argument("--seed", type=int, default=123456)
    parser.add_argument("--uniform-types", action="store_true")
    parser.add_argument("--output-dir", default=None)
    args = parser.parse_args()

    model_dir = Path(args.model_dir) if args.model_dir else find_latest_model(args.training_dir)
    output_dir = args.output_dir
    if output_dir is None:
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        output_dir = Path("sampled_phase_fractions") / stamp

    print(f"Model: {model_dir}")
    print(f"Samples per file: {args.samples}")
    model = Restored_Model(str(model_dir))
    rng = np.random.default_rng(args.seed)

    results = []
    for data_file in args.data_files:
        if not os.path.isfile(data_file):
            raise FileNotFoundError(data_file)
        results.append(
            classify_file(
                model,
                data_file,
                args.samples,
                args.batch_size,
                rng,
                args.uniform_types,
            )
        )

    metadata = {
        "model_dir": str(model_dir),
        "samples_per_file": args.samples,
        "batch_size": args.batch_size,
        "seed": args.seed,
        "uniform_types": args.uniform_types,
    }
    json_path, csv_path = write_outputs(results, output_dir, metadata)
    print(f"Wrote {json_path}")
    print(f"Wrote {csv_path}")
    for result in results:
        print(result["file"])
        for row in result["rows"]:
            if row["count"]:
                print(
                    f"  {row['phase']}: {row['percent']:.2f}% "
                    f"({row['count']}/{result['sampled_atoms']}, confidence {row['mean_confidence']:.3f})"
                )


if __name__ == "__main__":
    main()
