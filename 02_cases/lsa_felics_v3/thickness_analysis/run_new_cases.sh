#!/bin/bash
# Solve the three cases added for the 12-panel mode figure and the mesh
# convergence check. Each is solved on its own, with the shift already written
# into its modal.json, so no continuation ordering is needed.
set -u
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)
cd $(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis/tools
for CASE in thin t0.8D; do
    echo "=== $CASE  $(date +%T)"
    $PY run_continuation.py --only "$CASE"
done
echo "=== t0.2D_r1.5  $(date +%T)"
cd $(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis/t0.2D_r1.5
$PY solveBaseFlow.py > baseflow.log 2>&1 && echo "  base flow done $(date +%T)"
cd modal_analysis
ln -sf ../splitter_wake.msh . && ln -sf ../base_flow_for_FELiCS.fel .
$PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 && echo "  modal done $(date +%T)"
echo "=== all done $(date +%T)"
