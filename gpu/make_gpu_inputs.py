#!/usr/bin/env python3
"""Make the GPU variants of the SHIK inputs (run from the repository root: python gpu/make_gpu_inputs.py).

The only change to an input is the pair style: 'pair_style shik/wolf 8.0 10.0' and its 'pair_coeff i j A B C D g gc' lines
become 'pair_style table linear 100000' and 'pair_coeff i j <table> T_i_j 10.0', where the table is SHIK tabulated by
gen_shik_table.py from the same coefficients and the per-type charges (written to potentials/gpu/, not version-controlled).
Writes in.*.gpu next to each albite/anorthite input of A, B and C, and potentials/SHIK_table_An60.mod for labradorite
(use it with -var pot SHIK_table_An60). Run a GPU input with: lmp -sf gpu -pk gpu 1 neigh no -in in.X.gpu
"""
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gen_shik_table as G  # noqa: E402

ROOT = HERE.parent
TAB = ROOT / "potentials" / "gpu"
TAB.mkdir(parents=True, exist_ok=True)
PS = re.compile(r"^\s*pair_style\s+shik/wolf\s+8\.0\s+10\.0\s*$", re.M)
PC = re.compile(r"^\s*pair_coeff\s+(\d+)\s+(\d+)\s+[-\d.eE+]+\s+[-\d.eE+]+\s+[-\d.eE+]+\s+[-\d.eE+]+\s+[-\d.eE+]+\s+[-\d.eE+]+.*$", re.M)


def write_table(name, pc, q):
    with open(TAB / f"SHIK_{name}.table", "w") as out:
        out.write(f"# SHIK (pair_style shik/wolf 8.0 10.0) tabulated for table/gpu; charges {q}\n\n")
        for i in sorted(q):
            for j in sorted(q):
                if j < i:
                    continue
                r, e, f = G.table(*pc[(i, j)], q[i] * q[j])
                out.write(f"T_{i}_{j}\nN {G.N} R {G.RLO} {G.RC}\n\n")
                for k in range(G.N):
                    out.write(f"{k + 1} {r[k]:.8f} {e[k]:.12e} {f[k]:.12e}\n")
                out.write("\n")


jobs = [l.split("|") for l in (ROOT / "jobs.txt").read_text().split("\n") if l.strip() and not l.startswith("#")]
for m in ("albite", "anorthite"):
    ref = None
    for name, d, deps, args in jobs:
        name, d = name.strip(), d.strip()
        if not re.match(rf"^[ABC]_{m}_|^A_{m}$", name) or name.endswith("_ambient"):
            continue
        inp = ROOT / os.path.normpath(os.path.join(d, re.search(r"-in\s+(\S+)", args).group(1)))
        txt = inp.read_text()
        pc, q = G.parse(inp)
        if not q:                                   # B hug stages take the charges of the NPT stage
            q = G.parse(ROOT / f"B/{m}/npt/in.npt")[1]
        key = (tuple(sorted(pc.items())), tuple(sorted(q.items())))
        if ref is None:
            ref = key
            write_table(m, pc, q)
        assert key == ref, f"{inp}: coefficients or charges differ"
        tab = os.path.relpath(TAB / f"SHIK_{m}.table", ROOT / d)
        new = PS.sub("pair_style      table linear 100000   # GPU: SHIK tabulated by gpu/gen_shik_table.py", txt)
        new = PC.sub(lambda mm: f"pair_coeff      {mm.group(1)} {mm.group(2)} {tab} "
                                f"T_{min(int(mm.group(1)), int(mm.group(2)))}_{max(int(mm.group(1)), int(mm.group(2)))} 10.0", new)
        inp.with_name(inp.name + ".gpu").write_text(new)
        print("wrote", inp.relative_to(ROOT), ".gpu")

# labradorite: charges from the data file; the .mod is included as ${potdir}/${pot}.mod, so the table path uses ${potdir}
pc, q = G.parse(ROOT / "potentials/SHIK_wolf.mod", ROOT / "structures/An60_ambient_SHIK.data")
write_table("An60", pc, q)
lines = ["# SHIK tabulated from potentials/SHIK_wolf.mod for table/gpu (types 1 Si, 2 O, 3 Al, 4 Na, 5 Ca)",
         "pair_style      table linear 100000"]
for i in sorted(q):
    for j in sorted(q):
        if j >= i:
            lines.append(f"pair_coeff      {i} {j} ${{potdir}}/gpu/SHIK_An60.table T_{i}_{j} 10.0")
lines += ["neighbor        2.0 bin", "neigh_modify    every 1 delay 0 check yes"]
(ROOT / "potentials/SHIK_table_An60.mod").write_text("\n".join(lines) + "\n")
print("wrote potentials/SHIK_table_An60.mod and the tables in potentials/gpu/")
