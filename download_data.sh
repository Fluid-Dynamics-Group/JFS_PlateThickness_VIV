#!/bin/bash
# Fetch the figure input data (Zenodo) into 04_figures/src and verify every file
# against 04_figures/LARGE_INPUT_DATA_MANIFEST.csv (sha256).
#
#   ./download_data.sh                      # download from Zenodo
#   ./download_data.sh --zip <file.zip>     # use an already downloaded JFS_PlateThickness_VIV_figure_data.zip
#   ./download_data.sh --check              # only verify files already in place
set -e
ROOT=$(cd "$(dirname "$0")" && pwd)
ZENODO_RECORD=${ZENODO_RECORD:-24803988}         # record id of the data DOI 10.5281/zenodo.<id>
FILE=JFS_PlateThickness_VIV_figure_data.zip
MANIFEST=$ROOT/04_figures/LARGE_INPUT_DATA_MANIFEST.csv

verify () {
    python3 - "$ROOT" "$MANIFEST" <<'PY'
import csv, hashlib, os, sys
root, manifest = sys.argv[1], sys.argv[2]
rows = list(csv.reader(open(manifest)))[1:]
bad = []
for r in rows:
    p = os.path.join(root, "04_figures", "src", r[0])
    if not os.path.isfile(p):
        bad.append(f"missing  {r[0]}"); continue
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()
    if h != r[2]:
        bad.append(f"checksum {r[0]}")
for b in bad:
    print("  " + b)
print(f"{len(rows) - len(bad)}/{len(rows)} files verified")
sys.exit(1 if bad else 0)
PY
}

if [ "${1:-}" = "--check" ]; then verify; exit; fi
if [ "${1:-}" = "--zip" ]; then
    ZIP=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
else
    [ "$ZENODO_RECORD" != "XXXXXXX" ] || { echo "The data DOI is not set yet: download $FILE from the Zenodo record by hand and run  ./download_data.sh --zip <file>"; exit 1; }
    ZIP=$(mktemp -d)/$FILE
    echo "downloading $FILE from Zenodo record $ZENODO_RECORD"
    curl -fL --retry 3 -A "jfs-download/1.0" -o "$ZIP" "https://zenodo.org/records/$ZENODO_RECORD/files/$FILE?download=1"
fi
TMP=$(mktemp -d)
unzip -q "$ZIP" -d "$TMP"
SRC=$(find "$TMP" -maxdepth 3 -type d -path "*/04_figures/src" | head -1)
[ -n "$SRC" ] || { echo "no 04_figures/src in $ZIP"; exit 1; }
cp -r "$SRC/." "$ROOT/04_figures/src/"
# the submitted figures (not in the Zenodo code archive, which leaves figures/ out to stay small)
SUB=$(dirname "$(dirname "$SRC")")/figures_as_submitted
for d in main supplementary; do
    [ -d "$SUB/$d" ] && mkdir -p "$ROOT/figures/$d" && cp -n "$SUB/$d/"* "$ROOT/figures/$d/" 2>/dev/null || true
done
rm -rf "$TMP"
verify
