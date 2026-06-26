#!/usr/bin/env python3
"""Extract one LAMMPS dump frame as a cell-less Atoms object and histogram it with SOVA.

SOVA cannot normalize g(r) without periodic cell information, so a frame
extracted from a dump has none and only atom_pair_hist (a non-PBC,
no-minimum-image distance histogram) can be computed.

The frame is built directly as a sovapy Atoms object rather than written to
an XYZ file and read back: sovapy's ``Volume.fromstring`` cannot actually
construct a non-periodic volume from a comment line (it always falls back to
returning None, even for the literal string "NON"), so going through
``File.open`` on such a file crashes in ``XYZFile.read_atoms``.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from sovapy.core.data import Atoms
from sovapy.core.volumes import NonVolume
from sovapy.computation.structure_factor import atom_pair_hist

WORKERS = 16

# LAMMPS type IDs, verified from the LAMMPS input/data files in this directory.
TYPE_TO_SYMBOL = {
    "albite": {1: "Si", 2: "O", 3: "Al", 4: "Na"},
    "anorthite": {1: "Si", 2: "O", 3: "Al", 4: "Ca"},
    "labradorite": {1: "Si", 2: "O", 3: "Al", 4: "Na", 5: "Ca"},
}

_POSITIONS: np.ndarray | None = None
_TYPE_IDS: np.ndarray | None = None
_DR: float | None = None
_NR: int | None = None
_NPAIRS: int | None = None


def _init_worker(positions: np.ndarray, type_ids: np.ndarray, dr: float, nr: int, npairs: int) -> None:
    global _POSITIONS, _TYPE_IDS, _DR, _NR, _NPAIRS
    _POSITIONS, _TYPE_IDS, _DR, _NR, _NPAIRS = positions, type_ids, dr, nr, npairs


def _histogram_chunk(i_range: tuple[int, int]) -> np.ndarray:
    assert _POSITIONS is not None and _TYPE_IDS is not None
    assert _DR is not None and _NR is not None and _NPAIRS is not None
    flat_hist = np.zeros(_NR * _NPAIRS, dtype=np.int64)
    for i in range(*i_range):
        if i == 0:
            continue
        higher = np.maximum(_TYPE_IDS[:i], _TYPE_IDS[i])
        lower = np.minimum(_TYPE_IDS[:i], _TYPE_IDS[i])
        pair_ids = lower + higher * (higher + 1) // 2
        distances = np.linalg.norm(_POSITIONS[:i] - _POSITIONS[i], axis=1)
        bins = np.rint(distances / _DR).astype(np.intp)
        valid = bins < _NR
        flat_ids = bins[valid] * _NPAIRS + pair_ids[valid]
        flat_hist += np.bincount(flat_ids, minlength=_NR * _NPAIRS)
    return flat_hist


def parallel_atom_pair_hist(atoms: object, dr: float, workers: int = WORKERS) -> tuple[np.ndarray, np.ndarray]:
    """SOVA-compatible non-PBC pair-distance histogram, split across worker processes."""
    if workers == 1:
        return atom_pair_hist(atoms, dr)

    positions = np.asarray(atoms.positions, dtype=float)
    type_index = {symbol: i for i, symbol in enumerate(atoms.symbol_set)}
    type_ids = np.array([type_index[symbol] for symbol in atoms.symbols], dtype=np.intp)
    nr = int(np.min(atoms.maximum - atoms.minimum) / 2 / dr) + 1
    npairs = len(atoms.pairs)
    n_workers = min(workers, len(type_ids))
    boundaries = np.linspace(0, len(type_ids), n_workers + 1, dtype=int)
    ranges = list(zip(boundaries[:-1], boundaries[1:], strict=True))

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker,
                              initargs=(positions, type_ids, dr, nr, npairs)) as executor:
        flat_hist = sum(executor.map(_histogram_chunk, ranges), start=np.zeros(nr * npairs, dtype=np.int64))

    r = np.arange(nr, dtype=float) * dr
    return r, flat_hist.reshape(nr, npairs)


def load_frame(dump_path: Path, target_step: int, type_to_symbol: dict[int, str]) -> Atoms:
    """Read one dump frame directly into a non-periodic sovapy Atoms object."""
    with dump_path.open() as src:
        while True:
            if src.readline() == "":
                break
            step = int(src.readline())
            if src.readline().strip() != "ITEM: NUMBER OF ATOMS":
                raise ValueError(f"Unexpected dump layout in {dump_path}")
            n_atoms = int(src.readline())
            if not src.readline().startswith("ITEM: BOX BOUNDS"):
                raise ValueError(f"Unexpected dump layout in {dump_path}")
            for _ in range(3):
                src.readline()
            columns = src.readline().split()[2:]
            type_i, x_i, y_i, z_i = (columns.index(name) for name in ("type", "x", "y", "z"))

            if step == target_step:
                symbols, positions = [], []
                for _ in range(n_atoms):
                    fields = src.readline().split()
                    symbols.append(type_to_symbol[int(fields[type_i])])
                    positions.append((float(fields[x_i]), float(fields[y_i]), float(fields[z_i])))
                return Atoms(positions, None, symbols, NonVolume())
            for _ in range(n_atoms):
                src.readline()
    raise ValueError(f"Step {target_step} is not present in {dump_path}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("dump", type=Path, help="LAMMPS dump file (.lammpstrj)")
    parser.add_argument("material", choices=TYPE_TO_SYMBOL)
    parser.add_argument("step", type=int, help="exact LAMMPS step present in the dump")
    parser.add_argument("--dr", type=float, default=0.05, help="histogram bin width in Angstrom")
    parser.add_argument("--workers", type=int, default=WORKERS)
    args = parser.parse_args()

    atoms = load_frame(args.dump, args.step, TYPE_TO_SYMBOL[args.material])

    print("Atom symbols:", atoms.symbol_set)
    print("Is the periodicity information of the cell available?:", atoms.volume.periodic)

    r, hist = parallel_atom_pair_hist(atoms, args.dr, args.workers)
    labels = [f"{a}-{b}" for a, b in atoms.pairs]

    fig, axes = plt.subplots(1, len(labels), figsize=(4 * len(labels), 3))
    for ax, h, label in zip(np.atleast_1d(axes), hist.T, labels):
        ax.bar(r, h, width=args.dr * 0.8, label=label)
        ax.set_xlabel("r (Angstrom)")
        ax.set_ylabel("Number of atoms")
        ax.legend()
    plt.subplots_adjust(wspace=0.3)
    plt.show()


if __name__ == "__main__":
    main()
