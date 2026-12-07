#!/bin/bash
# Apply the wide shift search to every remaining case. The three thick cases
# showed that the continuation shift was too narrow to see the branch that
# actually leads, so no case's stability label can be trusted until it has been
# searched over the same window.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

for CASE in t0.3D t0.4D t0.5D t0.6D t0.7D t0.2D t0.1D thin cylinder; do
    echo "=== $CASE  $(date +%T)"
    cd "$STUDY/$CASE/branch_search"
    $PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 \
        && echo "  done $(date +%T)" \
        || echo "  FAILED $(date +%T) - see $CASE/branch_search/modal.log"
done
echo "=== all done $(date +%T)"
