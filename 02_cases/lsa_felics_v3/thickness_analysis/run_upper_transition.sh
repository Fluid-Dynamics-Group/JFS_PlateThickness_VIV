#!/bin/bash
# Solve the nine new thicknesses between 0.7 D and 0.8 D, one after the other.
# The driver does base flow -> wide branch search -> continuation branch for
# each case in turn, so nothing runs in parallel and the machine keeps enough
# cores free for the FSI jobs already running.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

cd "$STUDY"
echo "=== started $(date '+%F %T')"
$PY tools/run_upper_transition.py
echo "=== all done $(date '+%F %T')"
