#!/bin/bash
# Smoke test of the linear-stability chain: compile stabilityFoam, then a short
# simpleFoam base flow (100 iterations) and 100 stabilityFoam steps of the h/D = 1 case.
#
#   source /usr/lib/openfoam/openfoam2406/etc/bashrc
#   tests/smoke_stabilityFoam.sh [N_RANKS] [--record]     # default 4 ranks; ~2-5 min
#
# Everything happens in a temporary folder (kept if the test fails); the solver is
# compiled there, so ~/OpenFOAM is not touched.  Checks that both solvers finish,
# that the perturbation field is finite, and compares the last-step Courant numbers
# with tests/reference/smoke_stabilityFoam.txt (--record writes that file).
set -e
N=${1:-4}; [ "$N" = "--record" ] && N=4
RECORD=0; for a in "$@"; do [ "$a" = "--record" ] && RECORD=1; done
ROOT=$(cd "$(dirname "$0")/.." && pwd)
[ "${WM_PROJECT_VERSION:-}" = "v2406" ] || { echo "source OpenFOAM v2406 first (WM_PROJECT_VERSION=${WM_PROJECT_VERSION:-unset})"; exit 1; }
WORK=$(mktemp -d "${TMPDIR:-/tmp}/jfs_smoke_stab_XXXX")
echo "work folder: $WORK"

echo "--- compile stabilityFoam"
cp -r "$ROOT/01_solvers/stabilityFoam" "$WORK/src"
export FOAM_USER_APPBIN=$WORK/bin FOAM_USER_LIBBIN=$WORK/lib PATH=$WORK/bin:$PATH
mkdir -p "$WORK/bin" "$WORK/lib"
(cd "$WORK/src" && wclean > /dev/null 2>&1; wmake > "$WORK/log.wmake" 2>&1) || { tail -20 "$WORK/log.wmake"; echo FAIL; exit 1; }
[ -x "$WORK/bin/stabilityFoam" ] || { echo "FAIL: stabilityFoam not built"; exit 1; }

echo "--- base flow + stabilityFoam (h/D = 1, $N ranks)"
cp -r "$ROOT/02_cases/lsa_stabilityFoam_v2406/DMD_full_D" "$WORK/case"
SIMPLE_END=100 STAB_END=0.025 SKIP_DMD=1 "$WORK/case/paper_procedure/run_paper_procedure.sh" "$N"

ST=$WORK/case/paper_procedure/stability
LASTT=$(cd "$ST" && foamListTimes -latestTime | tail -1)
[ "$LASTT" = "0.025" ] || { echo "FAIL: last time $LASTT (expected 0.025)"; exit 1; }
if grep -qiE "nan|inf" <(sed -n '/internalField/,/^)/p' "$ST/$LASTT/U" | head -2000); then echo "FAIL: non-finite U"; exit 1; fi
CO=$(grep "^Courant Number" "$ST/log.stabilityFoam" | tail -1 | awk '{print $4, $6}')
echo "last-step Courant number mean/max: $CO"
REF=$ROOT/tests/reference/smoke_stabilityFoam.txt
if [ $RECORD = 1 ]; then
    mkdir -p "$ROOT/tests/reference"; echo "$CO" > "$REF"; echo "recorded $REF"
elif [ -f "$REF" ]; then
    python3 - "$CO" "$(cat "$REF")" <<'PY' || { echo "FAIL (work folder kept: $WORK)"; exit 1; }
import sys
a = [float(x) for x in sys.argv[1].split()]; b = [float(x) for x in sys.argv[2].split()]
d = max(abs(x - y) / max(abs(y), 1e-12) for x, y in zip(a, b))
print(f"relative difference from reference: {d:.2e} (limit 1e-2)"); sys.exit(0 if d < 1e-2 else 1)
PY
fi
rm -rf "$WORK"
echo PASS
