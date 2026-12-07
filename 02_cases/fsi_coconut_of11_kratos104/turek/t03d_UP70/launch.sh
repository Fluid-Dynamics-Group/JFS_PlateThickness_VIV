#!/bin/bash
# Launch this case in the background, with the postProcessing purge watcher.
#
#   ./launch.sh          # start
#   tail -f run_*.log    # follow
cd "$(dirname "$0")"
[ -x ./purge_postprocessing.sh ] || cp ../purge_postprocessing.sh .   # shared copy in turek/

# Source OpenFOAM with no shell strictness: /opt/openfoam11/etc/bashrc reads
# $ZSH_NAME unguarded (trips -u) and runs probes that exit nonzero (trips -e).
source /opt/openfoam11/etc/bashrc
set -euo pipefail
PY=${PY:-python3}                     # Python with Kratos 10.4 + CoCoNuT (INSTALL.md)

LOG="run_t03d_UP70_$(date +%Y%m%d_%H%M%S).log"
nohup "$PY" run_simulation.py > "$LOG" 2>&1 &
PID=$!
echo ">> t03d_UP70  PID $PID  log $LOG"

# CoCoNuT writes one postProcessing surface dir per timestep and never fully
# cleans them; on this near-full disk that metadata thrash stalls the run.
nohup ./purge_postprocessing.sh "$PID" > purge_t03d_UP70.log 2>&1 &
echo ">> purge watcher PID $!  log purge_t03d_UP70.log"
echo ">> follow with:  tail -f $LOG"
