#!/usr/bin/env python3
"""Compute partial radial distribution functions g(r) from one LAMMPS dump frame using OVITO.

x and y use the real (triclinic) periodic simulation cell read from the dump.
z has no real periodic boundary (the dump's "ITEM: BOX BOUNDS" line marks z as
"mm" -- shrink-wrapped with a stale, never-shrinking bound -- so its box height
does not track the current slab thickness). A virtual periodic cell is built
for z instead, spanning from the lowest to the highest atom in the requested
frame, and periodic boundaries are then enabled in all three directions so
OVITO's RadialDistributionFunctionModifier can compute a density-normalized
g(r) for every unordered element-pair combination.

The dump files in this directory are written every 100 steps. A requested
step is rounded to the nearest stored frame. Do not run this script until the
``progress`` step has been selected for each material/pressure combination.
"""

from __future__ import annotations

import argparse
import csv
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore", message=".*OVITO.*PyPI")
from ovito.io import import_file
from ovito.modifiers import RadialDistributionFunctionModifier


# LAMMPS type IDs, verified from the `mass` lines in each material's .in file.
TYPE_TO_SYMBOL = {
    "albite": {1: "Na", 2: "Al", 3: "Si", 4: "O"},
    "anorthite": {1: "Ca", 2: "Al", 3: "Si", 4: "O"},
    "labradorite": {1: "Si", 2: "O", 3: "Al", 4: "Na", 5: "Ca"},
}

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


def nearest_dump_step(step: int) -> int:
    return int(round(step / DUMP_EVERY) * DUMP_EVERY)


def requested_step(material: str, pressure: int, state: str, progress_step: int | None) -> int:
    if state == "initial":
        return 0
    if state == "progress":
        if progress_step is None:
            raise ValueError("--progress-step is required for state=progress")
        return nearest_dump_step(progress_step)
    full = FULL_STEP[(material, pressure)]
    if state == "full":
        return full
    # +2.5 ps is 500 steps for dt=0.005 ps and 1000 for Albite 50 GPa.
    dt = DT_PS.get((material, pressure), DEFAULT_DT_PS)
    return nearest_dump_step(full + round(2.5 / dt))


def set_type_names(type_to_symbol: dict[int, str]):
    def modify(frame: int, data: object) -> None:
        ptypes = data.particles_.particle_types_
        for type_id, symbol in type_to_symbol.items():
            ptypes.type_by_id_(type_id).name = symbol
    return modify


def virtualize_z_cell(frame: int, data: object) -> None:
    """Build a periodic z cell from the current frame's atom extent."""
    z = data.particles.positions[:, 2]
    zmin, zmax = float(z.min()), float(z.max())
    matrix = np.array(data.cell.matrix)
    matrix[2, :] = [0.0, 0.0, zmax - zmin, zmin]
    data.cell_.matrix = matrix
    data.cell_.pbc = (True, True, True)


def compute_rdf_table(dump_path: Path, target_step: int, type_to_symbol: dict[int, str],
                       dr: float, rmax: float, partial: bool):
    pipeline = import_file(str(dump_path), multiple_frames=True)
    pipeline.modifiers.append(set_type_names(type_to_symbol))
    pipeline.modifiers.append(virtualize_z_cell)
    pipeline.modifiers.append(RadialDistributionFunctionModifier(
        cutoff=rmax, number_of_bins=int(round(rmax / dr)), partial=partial))

    # A dump's drive/hold phase switch can write its boundary step twice,
    # shifting every later frame's index by one relative to step // DUMP_EVERY.
    # Timesteps are non-decreasing across frames, so step toward the target.
    num_frames = pipeline.num_frames
    idx = max(0, min(target_step // DUMP_EVERY, num_frames - 1))
    data = pipeline.compute(idx)
    while data.attributes["Timestep"] != target_step:
        idx += 1 if data.attributes["Timestep"] < target_step else -1
        if idx < 0 or idx >= num_frames:
            raise ValueError(f"Step {target_step} is not present in {dump_path}")
        data = pipeline.compute(idx)

    return data.tables["coordination-rdf"]


def write_csv(csv_path: Path, rdf_table) -> None:
    labels = rdf_table.y.component_names or ["g_total"]
    xy = rdf_table.xy()
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["r_A", *labels])
        writer.writerows(xy)


def write_rdf(dump_path: Path, target_step: int, type_to_symbol: dict[int, str],
              csv_path: Path, dr: float, rmax: float) -> None:
    rdf_table = compute_rdf_table(dump_path, target_step, type_to_symbol, dr, rmax, partial=True)
    write_csv(csv_path, rdf_table)


def write_total_rdf(dump_path: Path, target_step: int, type_to_symbol: dict[int, str],
                     csv_path: Path, dr: float, rmax: float) -> None:
    rdf_table = compute_rdf_table(dump_path, target_step, type_to_symbol, dr, rmax, partial=False)
    write_csv(csv_path, rdf_table)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("material", choices=TYPE_TO_SYMBOL)
    parser.add_argument("pressure", type=int, choices=(17, 25, 35, 50))
    parser.add_argument("state", choices=("initial", "progress", "full", "after_full"))
    parser.add_argument("--progress-step", type=int, help="shock-propagation step before 100-step rounding")
    parser.add_argument("--dr", type=float, default=0.05, help="RDF bin width in Angstrom")
    parser.add_argument("--rmax", type=float, default=10.0, help="RDF cutoff distance in Angstrom")
    parser.add_argument("--outdir", type=Path, default=Path("rdf_ovito"))
    args = parser.parse_args()

    key = (args.material, args.pressure)
    if args.state != "progress" and key not in FULL_STEP and args.state != "initial":
        raise ValueError("Labradorite 50 GPa: complete-compression frames are pending (trajectory ends at step 700)")
    step = requested_step(args.material, args.pressure, args.state, args.progress_step)
    dump = Path(DUMP_NAME[args.material].format(pressure=args.pressure))
    stem = f"{args.material}_{args.pressure}GPa_{args.state}_step{step}"

    write_rdf(dump, step, TYPE_TO_SYMBOL[args.material], args.outdir / f"{stem}_rdf.csv", args.dr, args.rmax)
    write_total_rdf(dump, step, TYPE_TO_SYMBOL[args.material], args.outdir / f"{stem}_total_rdf.csv", args.dr, args.rmax)


if __name__ == "__main__":
    main()
