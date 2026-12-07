#!/bin/bash
# Smoke test of the complete flexible case (02_cases/full_cases/flexible_h0.3D_UPs35_coconut_of11_kratos104):
# the first 50 coupled time steps (t = 0-0.005 s) with CoCoNuT + OpenFOAM 11 + Kratos 10.4,
# then get_results.py, then the tip displacement and C_D, C_L compared with the original run
# (reference_results/, every 10th step) and with tests/reference/smoke_fsi.csv.
#
#   source /opt/openfoam11/etc/bashrc
#   source <your Kratos 10.4 + CoCoNuT environment>/bin/activate
#   tests/smoke_fsi.sh [N_RANKS] [--record]        # default 6 ranks (as the original run); ~5-15 min
#
# Runs in a temporary copy (kept if the test fails).  coconut_foamRun is compiled into the
# temporary folder unless COCONUT_FOAM_USER_DIR is set, so ~/OpenFOAM is not touched.
set -e
N=${1:-6}; [ "$N" = "--record" ] && N=6
RECORD=0; for a in "$@"; do [ "$a" = "--record" ] && RECORD=1; done
ROOT=$(cd "$(dirname "$0")/.." && pwd)
[ "${WM_PROJECT_VERSION:-}" = "11" ] || { echo "source OpenFOAM 11 first (WM_PROJECT_VERSION=${WM_PROJECT_VERSION:-unset})"; exit 1; }
python3 -c "import KratosMultiphysics.StructuralMechanicsApplication, scipy" 2>/dev/null \
    || { echo "python3 cannot import Kratos 10.4 + scipy: activate the CoCoNuT environment (INSTALL.md)"; exit 1; }
WORK=$(mktemp -d "${TMPDIR:-/tmp}/jfs_smoke_fsi_XXXX")
echo "work folder: $WORK"
export PYTHONPATH=$ROOT/01_solvers${PYTHONPATH:+:$PYTHONPATH}
export COCONUT_FOAM_USER_DIR=${COCONUT_FOAM_USER_DIR:-$WORK/foam_user}
export TMPDIR=$WORK/tmp OMPI_MCA_orte_tmpdir_base=$WORK/tmp OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
mkdir -p "$TMPDIR" "$COCONUT_FOAM_USER_DIR/bin" "$COCONUT_FOAM_USER_DIR/lib"
cp -r "$ROOT/02_cases/full_cases/flexible_h0.3D_UPs35_coconut_of11_kratos104" "$WORK/case"
cd "$WORK/case"
python3 - "$N" <<'PY'
import json, sys
n = int(sys.argv[1])
p = json.load(open("parameters.json"))
p["settings"]["number_of_timesteps"] = 50
p["coupled_solver"]["settings"]["write_results"] = 50
for w in p["coupled_solver"]["solver_wrappers"]:
    if "openfoam" in w["type"]:
        w["settings"]["parallel"] = n > 1
json.dump(p, open("parameters.json", "w"), indent=2)
d = "CFD/system/decomposeParDict"
import re
s = open(d).read(); s = re.sub(r"numberOfSubdomains\s+\d+;", f"numberOfSubdomains {max(n, 1)};", s); open(d, "w").write(s)
PY
echo "--- 50 coupled steps, fluid on $N rank(s) (coconut_foamRun is compiled first: a few minutes)"
./Allrun || { tail -20 log.coconut; echo "FAIL (work folder kept: $WORK)"; exit 1; }
python3 get_results.py | grep -v "^Reference"
python3 - "$ROOT/tests/reference/smoke_fsi.csv" "$RECORD" <<'PY' || { echo "FAIL (work folder kept: $WORK)"; exit 1; }
import gzip, sys, numpy as np
ref_file, record = sys.argv[1], sys.argv[2] == "1"
m = np.loadtxt("results/tip_and_forces.csv", delimiter=",", ndmin=2)
assert m[-1, 0] >= 0.0049 - 1e-9 and np.isfinite(m).all(), f"run ended at t = {m[-1, 0]}"   # forces are written up to t = 0.0049
ok = True
with gzip.open("reference_results/tip_and_forces_every10steps.csv.gz", "rt") as f:
    orig = np.loadtxt(f, delimiter=",")
for name, r in (("original run", orig), ("tests/reference", None)):
    if r is None:
        if record:
            np.savetxt(ref_file, m, fmt="%.10g", delimiter=",", header="t [s], u_x tip, u_y tip [m], C_D, C_L (first 50 steps)")
            print("recorded", ref_file); continue
        try:
            r = np.loadtxt(ref_file, delimiter=",", ndmin=2)
        except OSError:
            continue
    j = [np.argmin(np.abs(m[:, 0] - t)) for t in r[:, 0] if t <= m[-1, 0] + 1e-9]
    rr = r[: len(j)]
    mm = m[j]
    dtip = np.abs(mm[:, 2] - rr[:, 2]).max() / max(np.abs(rr[:, 2]).max(), 1e-12)
    dcd = np.abs(mm[:, 3] - rr[:, 3]).max() / np.abs(rr[:, 3]).max()
    dcl = np.abs(mm[:, 4] - rr[:, 4]).max() / max(np.abs(rr[:, 4]).max(), 1e-12)
    good = dtip < 1e-2 and dcd < 1e-2 and dcl < 5e-2
    ok &= good
    print(f"vs {name:16s} ({len(j)} times): relative max diff  u_y tip {dtip:.1e}, C_D {dcd:.1e}, C_L {dcl:.1e}  "
          f"{'ok' if good else 'TOO LARGE'} (limits 1e-2, 1e-2, 5e-2)")
sys.exit(0 if ok else 1)
PY
cd / && rm -rf "$WORK"
echo PASS
