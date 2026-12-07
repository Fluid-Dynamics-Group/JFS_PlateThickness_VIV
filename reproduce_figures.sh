#!/bin/bash
# Rebuild every figure of the paper and the supplement into figures/rebuilt/ and compare
# them with the submitted ones in figures/main and figures/supplementary.
#
#   ./download_data.sh          # once: figure input data from Zenodo
#   ./reproduce_figures.sh      # ~1-5 min
set -e
ROOT=$(cd "$(dirname "$0")" && pwd)
OUT=$ROOT/figures/rebuilt
./download_data.sh --check > /dev/null || { echo "figure input data missing or changed: run ./download_data.sh"; exit 1; }
rm -rf "$OUT"; mkdir -p "$OUT"
pids=()
while read -r script out sub; do
    [[ -z "$script" || "$script" == \#* ]] && continue
    n=$(basename "$script" .py)
    echo "building $out"
    python3 "$ROOT/tests/render_figure.py" "$ROOT/$script" "$OUT/$n" > "$OUT/$n.log" 2>&1 &
    pids+=($!)
done < "$ROOT/tests/figure_list.txt"
fail=0; for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ $fail = 0 ] || { echo "a figure script failed: see $OUT/*.log"; exit 1; }
# the figures themselves, side by side in figures/rebuilt/
while read -r script out sub; do
    [[ -z "$script" || "$script" == \#* ]] && continue
    cp "$OUT/$(basename "$script" .py)/$out" "$OUT/"
done < "$ROOT/tests/figure_list.txt"
python3 "$ROOT/tests/compare_figures.py" "$OUT"
echo "figures in $OUT"
