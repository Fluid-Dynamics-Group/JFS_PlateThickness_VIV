#!/bin/bash
# Trace the base-flow eigenvalue of the bare cylinder from the validated neutral
# point up to the Reynolds number of the study. Re = 44 to 50 already sit in
# cylinder_Re<N>; these three fill the gap to Re = 150, so it can be checked
# that St = 0.106 at Re = 150 is the continuation of the St = 0.1176 mode at
# onset rather than a different branch.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

for RE in 75 100 125; do
    CASE="$STUDY/cylinder_Re${RE}"
    echo "=== Re = $RE  $(date '+%F %T')"
    cd "$CASE"
    $PY solveBaseFlow.py > baseflow.log 2>&1 \
        && echo "  base flow done $(date +%T)" \
        || { echo "  BASE FLOW FAILED - see cylinder_Re${RE}/baseflow.log"; continue; }
    cd "$CASE/modal_analysis"
    ln -sf ../splitter_wake.msh .
    ln -sf ../base_flow_for_FELiCS.fel .
    $PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 \
        && echo "  modal done $(date +%T)" \
        || echo "  MODAL FAILED - see cylinder_Re${RE}/modal_analysis/modal.log"
done
echo "=== all done $(date '+%F %T')"
