#!/usr/bin/env python3
"""Generate LAMMPS pair_style table files for the Du rigid-ion potential."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class DuPair:
    keyword: str
    label: str
    a: float
    rho: float
    r0: float
    c: float
    b: float
    d: float
    n: float


PAIRS = (
    DuPair("NaO", "Na-O", 4383.7555, 0.243838, 1.172, 30.700, 48.264, -4.730, 2.893),
    DuPair("CaO", "Ca-O", 7747.1834, 0.252623, 1.318, 93.109, 74.737, -3.991, 3.166),
    DuPair("AlO", "Al-O", 12201.4170, 0.195628, 1.024, 31.997, 51.728, -10.197, 3.179),
    DuPair("SiO", "Si-O", 13702.9050, 0.193817, 1.168, 54.681, 28.950, -3.059, 3.932),
    DuPair("OO", "O-O", 2029.2204, 0.343645, 1.903, 192.58, 45.868, -0.333, 3.402),
)

R_MIN = 0.01
R_MAX = 10.0
NPOINTS = 10000


def energy_and_force(pair: DuPair, r: float) -> tuple[float, float]:
    """Return short-range energy and radial force, F = -dE/dr."""
    if r < pair.r0:
        energy = pair.b / (r**pair.n) + pair.d * r * r
        force = pair.n * pair.b / (r ** (pair.n + 1.0)) - 2.0 * pair.d * r
        return energy, force

    exp_term = pair.a * exp_neg(r / pair.rho)
    energy = exp_term - pair.c / (r**6)
    force = exp_term / pair.rho - 6.0 * pair.c / (r**7)
    return energy, force


def exp_neg(x: float) -> float:
    # Small helper keeps the table formula readable without importing all math names.
    import math

    return math.exp(-x)


def main() -> None:
    out = Path("du_short.table")
    with out.open("w", encoding="ascii") as fh:
        fh.write("# Du rigid-ion short-range potential tables for LAMMPS\n")
        fh.write("# Energies are eV, distances are Angstrom, forces are -dE/dr.\n")
        fh.write("# Long-range Coulomb interactions are handled separately in albite-shock.in.\n\n")

        for pair in PAIRS:
            fh.write(f"{pair.keyword}\n")
            fh.write(f"N {NPOINTS} R {R_MIN:.8f} {R_MAX:.8f}\n\n")
            for i in range(NPOINTS):
                r = R_MIN + (R_MAX - R_MIN) * i / (NPOINTS - 1)
                energy, force = energy_and_force(pair, r)
                fh.write(f"{i + 1:6d} {r:18.10e} {energy:18.10e} {force:18.10e}\n")
            fh.write("\n")


if __name__ == "__main__":
    main()
