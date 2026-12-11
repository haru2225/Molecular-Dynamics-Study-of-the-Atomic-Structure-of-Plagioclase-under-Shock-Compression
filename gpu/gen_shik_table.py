#!/usr/bin/env python3
"""Tabulate the SHIK pair potential exactly as implemented in pair_style shik/wolf (pair_SHIK_wolf.cpp, used for every
SHIK run of the paper) for one composition, so that the GPU package (pair_style table/gpu) evaluates the same potential.

Per type pair (fixed per-type charges, as in all runs):
  E(r) = qqrd2e q_i q_j (1/r - 1/rc + (r - rc)/rc^2) exp(-g_c^2/(r - rc)^2)                 r < rc = 10 A
       + [V(r) - V(rl)] exp(-g^2/(r - rl)^2),  V = A exp(-B r) - C/r^6 + D/r^24              r < rl = 8 A
  F(r) = -dE/dr (analytic, same expressions as the C++ source).
usage: gen_shik_table.py <lammps input with pair_coeff and set-type charges | SHIK_wolf.mod> <out.table> [data file for charges]
"""
import re
import sys

import numpy as np

QQRD2E = 14.399645          # LAMMPS metal units (force->qqrd2e)
RL, RC = 8.0, 10.0          # pair_style shik/wolf 8.0 10.0
RLO, N = 0.5, 50001         # table from 0.5 A to 10 A (file spacing 1.9e-4 A)


def parse(path, datafile=None):
    txt = open(path).read()
    pc = {}
    for m in re.finditer(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)", txt, re.M):
        i, j = sorted((int(m.group(1)), int(m.group(2))))
        pc[(i, j)] = tuple(float(m.group(k)) for k in range(3, 9))
    q = {int(m.group(1)): float(m.group(2)) for m in re.finditer(r"^\s*set\s+type\s+(\d+)\s+charge\s+([-\d.eE+]+)", txt, re.M)}
    if datafile:
        q = {}
        lines = open(datafile).read().split("\n")
        i0 = next(k for k, l in enumerate(lines) if l.startswith("Atoms")) + 2
        for l in lines[i0:]:
            f = l.split()
            if len(f) < 6:
                break
            t, c = int(f[1]), float(f[2])
            if t in q:
                assert abs(q[t] - c) < 1e-9, (t, q[t], c)
            q[t] = c
    return pc, q


def table(A, B, C, D, g, gc, qq):
    r = np.linspace(RLO, RC, N)
    # Coulomb (r < RC); at r = RC the smoothing makes it exactly zero
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        dc = r - RC
        sc = np.where(dc < 0, np.exp(-gc * gc / (dc * dc)), 0.0)
        wolf = 1.0 / r - 1.0 / RC + dc / (RC * RC)
        ec = QQRD2E * qq * wolf * sc
        # -dE/dr: same as forcecoul / r in the source
        fc = np.where(dc < 0, QQRD2E * qq * sc * ((1.0 / r - r / (RC * RC)) - wolf * r * 2.0 * gc * gc / (dc ** 3)) / r, 0.0)
        dl = r - RL
        inl = dl < 0
        sl = np.where(inl, np.exp(-g * g / np.where(inl, dl * dl, 1.0)), 0.0)
        V = A * np.exp(-B * r) - C / r**6 + D / r**24
        Vc = A * np.exp(-B * RL) - C / RL**6 + D / RL**24
        el = np.where(inl, (V - Vc) * sl, 0.0)
        fl = np.where(inl, ((A * B * r * np.exp(-B * r) - 6 * C / r**6 + 24 * D / r**24)
                            - (V - Vc) * r * 2.0 * g * g / np.where(inl, dl**3, 1.0)) * sl / r, 0.0)
    return r, ec + el, fc + fl


def main():
    pc, q = parse(sys.argv[1], sys.argv[3] if len(sys.argv) > 3 else None)
    types = sorted(q)
    out = open(sys.argv[2], "w")
    out.write(f"# SHIK (pair_style shik/wolf 8.0 10.0) tabulated for table/gpu; source {sys.argv[1]}; charges {q}\n\n")
    for i in types:
        for j in types:
            if j < i:
                continue
            A, B, C, D, g, gc = pc[(i, j)]
            r, e, f = table(A, B, C, D, g, gc, q[i] * q[j])
            out.write(f"T_{i}_{j}\nN {N} R {RLO} {RC}\n\n")
            for k in range(N):
                out.write(f"{k + 1} {r[k]:.8f} {e[k]:.12e} {f[k]:.12e}\n")
            out.write("\n")
    out.close()
    print("types", types, "charges", q, "pairs", len(pc))


if __name__ == "__main__":
    main()
