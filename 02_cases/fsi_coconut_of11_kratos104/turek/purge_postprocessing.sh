#!/bin/bash
# Background purge of accumulated CoCoNuT surface postProcessing directories.
#
# The OpenFOAM wrapper writes one postProcessing/coconut_<patch>/surface/<time>/
# directory PER timestep and its built-in rmtree is defeated (OpenFOAM re-creates
# the folder when it writes the saved time step). Left alone these grow to tens of
# thousands of dirs and, on a near-full disk, the filesystem metadata thrash makes
# each new surface .xy file take minutes to appear -> the driver stalls for
# hundreds of seconds per step and the run crawls.
#
# The wrapper only ever reads the CURRENT timestep's surface files, so any folder
# that has not been touched for a few minutes is already consumed and safe to delete.
#
# Selection is by MODIFICATION TIME, not by name order. Sorting time-dir NAMES and
# keeping the newest N is only safe in a monotonically advancing run: after a restart
# from an earlier timestep, stale dirs from the aborted run sit numerically ABOVE the
# live one, so a name-sort classifies the CURRENT timestep as old and deletes it out
# from under the wrapper (-> FileNotFoundError in openfoam.py output_solution_step,
# which killed the 2026-07-28 t03d_UP35 restart at t=0.6328). mtime cannot be fooled
# that way: the live folder is by definition the freshest one.
#
# Usage: ./purge_postprocessing.sh <driver_pid>   (exits when that pid dies)
set -uo pipefail
cd "$(dirname "$0")"
DRIVER_PID="${1:-}"
AGE_MIN=5           # delete surface time-dirs untouched for more than this many minutes
INTERVAL=60         # seconds between sweeps
PP=CFD/postProcessing

while true; do
  # stop when the simulation driver is gone
  if [[ -n "$DRIVER_PID" ]] && ! kill -0 "$DRIVER_PID" 2>/dev/null; then
    echo "$(date '+%F %T') driver $DRIVER_PID gone -> purge watcher exiting"
    exit 0
  fi
  for sdir in "$PP"/coconut_*/surface; do
    [[ -d "$sdir" ]] || continue
    # time-dirs untouched for more than AGE_MIN minutes are already consumed
    mapfile -t old < <(find "$sdir" -mindepth 1 -maxdepth 1 -type d -mmin +"$AGE_MIN" 2>/dev/null)
    [[ ${#old[@]} -eq 0 ]] && continue
    for d in "${old[@]}"; do
      rm -rf "$d" 2>/dev/null
    done
    echo "$(date '+%F %T') $sdir: removed ${#old[@]} dirs older than ${AGE_MIN}min"
  done
  sleep "$INTERVAL"
done
