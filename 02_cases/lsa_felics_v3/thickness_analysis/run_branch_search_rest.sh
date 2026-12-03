#!/bin/bash
# Apply the wide shift search to every remaining case. The three thick cases
# showed that the continuation shift was too narrow to see the branch that
# actually leads, so no case's stability label can be trusted until it has been
# searched over the same window.
set -u
STUDY=/home/iman/FELICS/FELiCS/workDir/thickness_analysis
PY=/home/iman/miniforge3/envs/felics/bin/python

for CASE in t0.3D t0.4D t0.5D t0.6D t0.7D t0.2D t0.1D thin cylinder; do
    echo "=== $CASE  $(date +%T)"
    cd "$STUDY/$CASE/branch_search"
    $PY /home/iman/FELICS/FELiCS/src/main.py -f modal.json > modal.log 2>&1 \
        && echo "  done $(date +%T)" \
        || echo "  FAILED $(date +%T) - see $CASE/branch_search/modal.log"
done
echo "=== all done $(date +%T)"
