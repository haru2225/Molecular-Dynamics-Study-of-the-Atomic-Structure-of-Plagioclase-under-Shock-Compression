#!/usr/bin/env bash
set -euo pipefail

cd /home/naoko-takahashi/haruto/NEMD/shock
export OMP_NUM_THREADS=1
LMP_BIN=/home/naoko-takahashi/haruto/NEMD/lammps/build/lmp

inputs=(
  shockz-albite-17GPa.in
  shockz-albite-25GPa.in
  shockz-albite-35GPa.in
  shockz-albite-50GPa.in
)

for input in "${inputs[@]}"; do
  pressure="${input#shockz-albite-}"
  pressure="${pressure%.in}"
  log="log.albite-${pressure}.lammps"

  printf '[%s] START %s\n' "$(date '+%F %T')" "$input"
  mpirun -np 16 "$LMP_BIN" -in "$input" -log "$log"
  printf '[%s] DONE  %s\n' "$(date '+%F %T')" "$input"
done
