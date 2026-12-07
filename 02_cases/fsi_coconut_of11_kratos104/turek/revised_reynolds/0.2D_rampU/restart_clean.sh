#!/bin/bash
# Clean stale state and restart from the timestep_start in parameters.json.
#
# Usage:
#   ./restart_clean.sh            # dry-run: show what WOULD be removed, do NOT launch
#   ./restart_clean.sh --go       # delete stale state and launch the run in background
#
# Workflow: edit parameters.json (timestep_start, number_of_timesteps, ...),
# run a dry-run to check, then run with --go.
set -euo pipefail
cd "$(dirname "$0")"

PY=${PY:-python3}                     # Python with Kratos 10.4 + CoCoNuT (INSTALL.md)
GO=0
[[ "${1:-}" == "--go" ]] && GO=1

# --- read restart point from parameters.json -------------------------------
TS=$($PY -c "import json;print(json.load(open('parameters.json'))['settings']['timestep_start'])")
DT=$($PY -c "import json;print(json.load(open('parameters.json'))['settings']['delta_t'])")
TIME=$(awk "BEGIN{printf \"%.10g\", $TS*$DT}")
echo ">> restart timestep=$TS  delta_t=$DT  OpenFOAM time=$TIME  (mode: $([[ $GO -eq 1 ]] && echo LAUNCH || echo DRY-RUN))"

if [[ "$TS" -eq 0 ]]; then
  echo ">> timestep_start=0 : fresh run, nothing to clean."
else
  # required restart inputs must exist
  for need in "case_restart_ts${TS}.pickle" "CSM/Structure__restart_files/Structure_${TS}.rest"; do
    [[ -e "$need" ]] || { echo "!! MISSING required restart file: $need"; exit 1; }
  done
  # match by numeric value (dirs are written as e.g. 8.750 while TIME=8.75)
  found=0
  for d in CFD/processor0/[0-9]*; do
    [[ -d "$d" ]] || continue
    [[ "$(awk "BEGIN{print ($(basename "$d")==$TIME)?1:0}")" == "1" ]] && found=1 && break
  done
  [[ $found -eq 1 ]] || { echo "!! MISSING CFD time dir CFD/processor0/ == $TIME"; exit 1; }

  rm_or_show() { if [[ $GO -eq 1 ]]; then rm -rf "$1"; echo "   removed $1"; else echo "   [dry-run] would remove $1"; fi; }

  echo ">> stale CFD time directories (> $TIME):"
  for d in CFD/[0-9]* CFD/processor*/[0-9]*; do
    [[ -d "$d" ]] || continue
    t=$(basename "$d")
    [[ "$(awk "BEGIN{print ($t>$TIME)?1:0}")" == "1" ]] && rm_or_show "$d"
  done

  echo ">> stale Kratos restart files (> $TS):"
  for f in CSM/Structure__restart_files/Structure_*.rest; do
    [[ -e "$f" ]] || continue
    n=$(basename "$f" .rest); n=${n#Structure_}
    [[ "$n" =~ ^[0-9]+$ && "$n" -gt "$TS" ]] && rm_or_show "$f"
  done

  echo ">> stale coconut restart pickles (> $TS):"
  for f in case_restart_ts*.pickle; do
    [[ -e "$f" ]] || continue
    n=$(basename "$f" .pickle); n=${n#case_restart_ts}
    [[ "$n" =~ ^[0-9]+$ && "$n" -gt "$TS" ]] && rm_or_show "$f"
  done

  # coconut auto-truncates case_results.pickle to ts=$TS on load; keep a backup once
  if [[ -e case_results.pickle && ! -e case_results_ts${TS}_backup.pickle ]]; then
    if [[ $GO -eq 1 ]]; then cp case_results.pickle case_results_ts${TS}_backup.pickle; echo "   backed up case_results.pickle -> case_results_ts${TS}_backup.pickle"; \
    else echo "   [dry-run] would back up case_results.pickle -> case_results_ts${TS}_backup.pickle"; fi
  fi
fi

if [[ $GO -eq 0 ]]; then
  echo ">> DRY-RUN complete. Re-run with --go to clean and launch."
  exit 0
fi

LOG="restart_ts${TS}_$(date +%Y%m%d_%H%M%S).log"
echo ">> launching: nohup $PY run_simulation.py > $LOG"
nohup "$PY" run_simulation.py > "$LOG" 2>&1 &
echo ">> PID $! , log: $LOG"
echo ">> follow with:  tail -f $LOG"
