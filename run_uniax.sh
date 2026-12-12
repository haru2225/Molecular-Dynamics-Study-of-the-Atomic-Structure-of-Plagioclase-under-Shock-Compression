#!/bin/bash
# Job queue for the uniaxial-strain rerun (2026-12-11), adapted from An60_hug_SHIK2/run_queue_multi.sh.
# jobs.txt: name | dir | deps (comma separated, may be empty) | lammps args.  Several lanes may run at once:
# a job is claimed with mkdir claim/<name> (atomic); a job runs only when done/<dep> exists for all its deps.
# A failed job keeps its claim and stops that lane.  Stop a lane after its current job: touch STOP (all) or STOP.<label>.
# usage: LMP=.. MPIRUN=.. ./run_uniax.sh <ranks> <label>
cd "$(dirname "$0")"
NP=${1:-5}; ID=${2:-q}
L=${LMP:?set LMP}; MPI=${MPIRUN:-mpirun}
mkdir -p done claim logs
while true; do
  { [ -e STOP ] || [ -e STOP.$ID ]; } && { echo "$(date) [$ID] STOP found, exiting"; break; }
  name=""; line=""; waiting=0
  while IFS= read -r l; do
    case "$l" in "#"*|"") continue;; esac
    n=$(echo "${l%%|*}" | xargs)
    [ -e done/$n ] && continue
    [ -e claim/$n ] && continue
    deps=$(echo "$l" | cut -d"|" -f3 | xargs)
    ok=1
    for d in ${deps//,/ }; do [ -e done/$d ] || ok=0; done
    if [ $ok -eq 0 ]; then waiting=1; continue; fi
    mkdir claim/$n 2>/dev/null && { name=$n; line="$l"; break; }
  done < jobs.txt
  if [ -z "$name" ]; then
    if [ $waiting -eq 1 ]; then sleep 60; continue; fi
    echo "$(date) [$ID] no free job left"; break
  fi
  dir=$(echo "$line" | cut -d"|" -f2 | xargs); args=$(echo "$line" | cut -d"|" -f4-)
  mkdir -p $dir
  echo "$(date) [$ID] start $name (np=$NP) in $dir"
  (cd $dir && OMP_NUM_THREADS=1 nice -n 5 $MPI -np $NP $L $args -log log.$name > screen.$name 2>&1 < /dev/null)
  rc=$?; echo "$(date) [$ID] end $name rc=$rc"
  if [ $rc -eq 0 ] && grep -q "UNIAX_DONE" $dir/log.$name; then touch done/$name; else echo "$(date) [$ID] $name failed; claim kept, this lane stops"; break; fi
done
