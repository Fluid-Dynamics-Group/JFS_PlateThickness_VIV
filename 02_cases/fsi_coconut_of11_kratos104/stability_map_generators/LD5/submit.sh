#!/bin/bash
# ./submit.sh 1      L/D = 2 cases
# ./submit.sh 2      L/D = 5 cases
# ./submit.sh 3      batch 3 (2026-11-01): 7 new L/D = 5 cases bracketing the L/D = 5 boundary
# ./submit.sh 4      batch 4 (2026-11-01): 0.4/40, 0.55/15, 0.6/15 at L/D = 5
# ./submit.sh 5      batch 5 (2026-11-08): unstable side of rows 0.2/0.35/0.45/0.5/0.55/0.6/0.7 at L/D = 5
# ./submit.sh 7      batch 7 (2026-11-19): 0.2/35, 0.5/45 at L/D = 5 (rows 0.2/0.5 still unbracketed)
# ./submit.sh 8      batch 8 (2026-11-24): 0.6/35 at L/D = 5 (row 0.6 unbracketed: 0.6/30 stable)
# ./submit.sh 6      batch 6 (2026-11-10): CONTINGENCY -- submit by NAME only, one per row that batch 5 leaves stable
# ./submit.sh all    all cases
# ./submit.sh h0p50_UP35 h0p60_UP40 ...   named cases
# A case that is queued/running (per squeue job name) is skipped; resubmitting a
# case that stopped at the wall-time limit continues it.  (No python needed.)
cd "$(dirname "$0")"
case "${1:-1}" in
  all) sel=$(awk -F, 'NR>1 {print $1}' cases.csv) ;;
  1|2|3|4|5|6|7|8) sel=$(awk -F, -v p="${1:-1}" 'NR>1 && $7==p {print $1}' cases.csv) ;;
  *)   sel="$*" ;;
esac
queued=$(squeue -u "$USER" -h -o "%j" 2>/dev/null)
for c in $sel; do
  [ -d "cases/$c" ] || { echo "no such case: $c"; continue; }
  if grep -qx "$c" <<< "$queued"; then echo "$c: already queued/running"; continue; fi
  (cd "cases/$c" && sbatch job.sl | sed "s/^/$c: /")
done
