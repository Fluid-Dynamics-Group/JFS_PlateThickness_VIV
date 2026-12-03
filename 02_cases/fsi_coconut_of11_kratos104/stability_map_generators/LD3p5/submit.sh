#!/bin/bash
# ./submit.sh 1      priority-1 cases (bracket the boundary on every row)
# ./submit.sh 2      priority-2 cases
# ./submit.sh all    all cases
# ./submit.sh h0p50_UP35 h0p60_UP40 ...   named cases
# A case that is queued/running (per squeue job name) is skipped; resubmitting a
# case that stopped at the wall-time limit continues it.  (No python needed.)
cd "$(dirname "$0")"
case "${1:-1}" in
  all) sel=$(awk -F, 'NR>1 {print $1}' cases.csv) ;;
  1|2) sel=$(awk -F, -v p="${1:-1}" 'NR>1 && $7==p {print $1}' cases.csv) ;;
  *)   sel="$*" ;;
esac
queued=$(squeue -u "$USER" -h -o "%j" 2>/dev/null)
for c in $sel; do
  [ -d "cases/$c" ] || { echo "no such case: $c"; continue; }
  if grep -qx "$c" <<< "$queued"; then echo "$c: already queued/running"; continue; fi
  (cd "cases/$c" && sbatch job.sl | sed "s/^/$c: /")
done
