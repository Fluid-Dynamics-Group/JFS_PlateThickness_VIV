#!/bin/bash
# Build every figure of the paper and the supplement and compare it with figures/.
#
#   tests/test_figures.sh [--tolerance PERCENT]       # default 1 % of pixels; ~5-10 min
#
# Needs the figure input data from Zenodo in 04_figures/src (./download_data.sh) and the
# Python packages of requirements_figures.txt (or environment.yml).  Builds into a
# temporary folder; nothing in the repository is changed.
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
[ -f "$ROOT/04_figures/src/publication/paper_figures/fields/rigid_0.3D.npz" ] \
    || { echo "figure input data missing: run ./download_data.sh first"; exit 1; }
OUT=$(mktemp -d "${TMPDIR:-/tmp}/jfs_figures_XXXX")
echo "building into $OUT"
pids=()
while read -r script out sub; do
    [[ -z "$script" || "$script" == \#* ]] && continue
    n=$(basename "$script" .py)
    python3 "$ROOT/tests/render_figure.py" "$ROOT/$script" "$OUT/$n" > "$OUT/$n.log" 2>&1 &
    pids+=($!)
done < "$ROOT/tests/figure_list.txt"
fail=0; for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ $fail = 0 ] || { grep -l "Error\|Traceback" "$OUT"/*.log | while read -r f; do echo "== $f"; tail -5 "$f"; done; }
python3 "$ROOT/tests/compare_figures.py" "$OUT" "$@" && rm -rf "$OUT"
