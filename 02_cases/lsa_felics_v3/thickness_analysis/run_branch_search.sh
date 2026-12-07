#!/bin/bash
# Search the spectrum of the three thick cases around the frequencies the DNS
# reports, to test whether the branch that re-destabilises for h/D >= 0.775 was
# simply outside the window of the continuation shift. The base flows are
# reused, so only the modal solve runs.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

for CASE in t0.775D t0.8D full_D; do
    echo "=== $CASE  $(date +%T)"
    cd "$STUDY/$CASE/branch_search"
    $PY ${FELICS_SRC:?set FELICS_SRC to <FELiCS clone>/src}/main.py -f modal.json > modal.log 2>&1 \
        && echo "  done $(date +%T)" \
        || echo "  FAILED $(date +%T) - see $CASE/branch_search/modal.log"
done
echo "=== all done $(date +%T)"
