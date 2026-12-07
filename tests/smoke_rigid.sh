#!/bin/bash
# Smoke test of the complete rigid case (02_cases/full_cases/rigid_h0.3D_pimpleFoam_v2406):
# the first 200 time steps (t = 0-0.1 s), then get_results.py, then C_D(t), C_L(t)
# compared with tests/reference/smoke_rigid.csv.
#
#   source /usr/lib/openfoam/openfoam2406/etc/bashrc
#   tests/smoke_rigid.sh [N_RANKS] [--record]       # default 4 ranks; ~3-10 min
#
# Runs in a temporary copy (kept if the test fails).  --record writes the reference.
set -e
N=${1:-4}; [ "$N" = "--record" ] && N=4
RECORD=0; for a in "$@"; do [ "$a" = "--record" ] && RECORD=1; done
ROOT=$(cd "$(dirname "$0")/.." && pwd)
[ "${WM_PROJECT_VERSION:-}" = "v2406" ] || { echo "source OpenFOAM v2406 first (WM_PROJECT_VERSION=${WM_PROJECT_VERSION:-unset})"; exit 1; }
WORK=$(mktemp -d "${TMPDIR:-/tmp}/jfs_smoke_rigid_XXXX")
echo "work folder: $WORK"
cp -r "$ROOT/02_cases/full_cases/rigid_h0.3D_pimpleFoam_v2406" "$WORK/case"
cd "$WORK/case"
foamDictionary -entry endTime -set 0.1 system/controlDict > /dev/null 2>&1
echo "--- pimpleFoam, 200 steps on $N ranks"
./Allrun "$N"
python3 get_results.py | head -2
python3 - "$ROOT/tests/reference/smoke_rigid.csv" "$RECORD" <<'PY' || { echo "FAIL (work folder kept: $WORK)"; exit 1; }
import sys, numpy as np
ref_file, record = sys.argv[1], sys.argv[2] == "1"
c = np.loadtxt("results/force_coefficients.csv", delimiter=",")
assert len(c) == 200 and abs(c[-1, 0] - 0.1) < 1e-9, f"expected 200 steps to t = 0.1, got {len(c)} to {c[-1, 0]}"
assert np.isfinite(c).all(), "non-finite forces"
if record:
    np.savetxt(ref_file, c, fmt="%.8g", delimiter=",", header="t [s], C_D, C_L (first 200 steps of the rigid full case)")
    print("recorded", ref_file); sys.exit(0)
r = np.loadtxt(ref_file, delimiter=",")
d = np.abs(c[:, 1:] - r[:, 1:])
scale = np.abs(r[:, 1:]).max(axis=0)
print(f"max |dC_D| = {d[:, 0].max():.2e}, max |dC_L| = {d[:, 1].max():.2e} "
      f"(limit 1e-3 of the largest |C|: {1e-3 * scale[0]:.2e}, {1e-3 * scale[1]:.2e})")
sys.exit(0 if (d.max(axis=0) <= 1e-3 * scale + 1e-12).all() else 1)
PY
cd / && rm -rf "$WORK"
echo PASS
