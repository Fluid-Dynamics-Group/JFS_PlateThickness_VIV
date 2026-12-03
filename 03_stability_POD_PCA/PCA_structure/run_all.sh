#!/bin/bash
# Full flap-PCA pipeline over the U* sweep.
#   ./run_all.sh              extract (skipping what is already cached) -> PCA -> sweep figures
#   ./run_all.sh --force      re-extract every beam_field.npz from the pickles
#
# Extraction is done ONE CASE AT A TIME on purpose: each case_results.pickle is
# 3-7 GB and is fully resident while it is being read.
#
# A case that fails (e.g. a truncated pickle) is reported and skipped rather than
# aborting the run, so one bad source file does not cost the whole sweep.
set -uo pipefail
cd "$(dirname "$0")"

# The results tree is on exFAT: stage every write on local disk (see extract_beam_field.py).
export PCA_STAGE_DIR="${PCA_STAGE_DIR:-$(mktemp -d)}"

FORCE="${1:-}"
TAGS=$(python3 -c "import json;print(' '.join(c['tag'] for c in json.load(open('cases.json'))['cases']))")

FAILED=()
for tag in $TAGS; do
    echo "=================== $tag ==================="
    if python3 -u extract_beam_field.py "$tag" $FORCE && python3 -u pca_analysis.py "$tag"; then
        :
    else
        echo "!!! $tag FAILED - skipping"
        FAILED+=("$tag")
    fi
done

echo "=================== sweep ==================="
python3 -u compare_UP_sweep.py

if [ ${#FAILED[@]} -gt 0 ]; then
    echo
    echo "Cases that failed and are NOT in the results: ${FAILED[*]}"
    exit 1
fi
