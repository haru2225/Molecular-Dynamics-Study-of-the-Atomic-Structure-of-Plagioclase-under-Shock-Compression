#!/usr/bin/env bash
set -euo pipefail

cd /home/naoko-takahashi/haruto/NEMD/shock

LMP_BIN=/home/naoko-takahashi/haruto/NEMD/lammps/build/lmp
NP=4

for pressure in 17 25 35 50; do
  session="albite-shock-${pressure}GPa"
  input="shockz-albite-${pressure}GPa.in"
  log="log.albite-${pressure}GPa.lammps"

  if tmux has-session -t "${session}" 2>/dev/null; then
    echo "Session already exists: ${session}" >&2
    continue
  fi

  tmux new-session -d -s "${session}" \
    "cd /home/naoko-takahashi/haruto/NEMD/shock; export OMP_NUM_THREADS=1; echo \"[\$(date '+%F %T')] START ${input} (-np ${NP})\"; mpirun -np ${NP} \"${LMP_BIN}\" -in \"${input}\" -log \"${log}\"; status=\$?; echo \"[\$(date '+%F %T')] EXIT ${input} status=\${status}\"; exec bash"

  echo "Started ${session}: ${input} (-np ${NP})"
done
