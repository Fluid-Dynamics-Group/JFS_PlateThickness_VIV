#!/bin/bash
# Bare-cylinder global stability at five Reynolds numbers around the published
# critical value. The wake is known to become globally unstable at Re ~ 46.6
# with St ~ 0.117 at onset, so the zero crossing of the growth rate computed
# here is a direct check of the base-flow branch of the study against a
# benchmark that does not depend on any splitter-plate modelling choice.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

for RE in 44 46 47 48 50; do
    CASE="$STUDY/cylinder_Re${RE}"
    echo "=== Re = $RE  $(date +%T)"
    cd "$CASE"
    $PY solveBaseFlow.py > baseflow.log 2>&1 \
        && echo "  base flow done $(date +%T)" \
        || { echo "  BASE FLOW FAILED - see cylinder_Re${RE}/baseflow.log"; continue; }
    cd "$CASE/modal_analysis"
    $PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 \
        && echo "  modal done $(date +%T)" \
        || echo "  MODAL FAILED - see cylinder_Re${RE}/modal_analysis/modal.log"
done
echo "=== all done $(date +%T)"
