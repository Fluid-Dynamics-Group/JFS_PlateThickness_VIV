#!/bin/bash
# Three more bare-cylinder Re around onset (between the 44/46/47/48/50 of
# run_critical_reynolds.sh), to tighten the Re_c interpolation. 2026-09-25.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)
for RE in 46.5 45 47.5; do
    CASE="$STUDY/cylinder_Re${RE}"
    echo "=== Re = $RE  $(date +%T)"
    cd "$CASE"
    $PY solveBaseFlow.py > baseflow.log 2>&1 \
        && echo "  base flow done $(date +%T)" \
        || { echo "  BASE FLOW FAILED - see cylinder_Re${RE}/baseflow.log"; continue; }
    cp base_flow_for_FELiCS.fel modal_analysis/
    cd "$CASE/modal_analysis"
    $PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 \
        && echo "  modal done $(date +%T)" \
        || echo "  MODAL FAILED - see cylinder_Re${RE}/modal_analysis/modal.log"
done
echo "=== all done $(date +%T)"
