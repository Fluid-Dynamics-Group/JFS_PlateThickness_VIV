#!/bin/bash
# Run every test of tests/ and print a summary.  Each test runs in its own shell with
# the software it needs; a test whose software is not found is SKIPPED (with the reason).
#
#   tests/run_all.sh            # ~5-10 min on 8 cores (the solver tests run short)
#
# Where the software is (defaults = the paths of INSTALL.md; override as needed):
#   FOAM2406_BASHRC   OpenFOAM v2406 bashrc       (/usr/lib/openfoam/openfoam2406/etc/bashrc)
#   FOAM11_BASHRC     OpenFOAM 11 bashrc          (/opt/openfoam11/etc/bashrc)
#   KRATOS_ENV        venv with Kratos 10.4 + CoCoNuT dependencies (~/coconut_env)
#   N_RANKS           MPI ranks of the solver smoke tests (rigid 4, FSI 6)
#   SKIP_FAST=1       only the solver smoke tests (make smoke)
ROOT=$(cd "$(dirname "$0")/.." && pwd)
FOAM2406_BASHRC=${FOAM2406_BASHRC:-/usr/lib/openfoam/openfoam2406/etc/bashrc}
FOAM11_BASHRC=${FOAM11_BASHRC:-/opt/openfoam11/etc/bashrc}
KRATOS_ENV=${KRATOS_ENV:-$HOME/coconut_env}
LOG=$(mktemp -d "${TMPDIR:-/tmp}/jfs_tests_XXXX")
declare -a NAMES RESULTS
run () {   # run <name> <skip-reason or empty> <command>
    local name=$1 skip=$2 cmd=$3 t0=$SECONDS
    if [ -n "$skip" ]; then NAMES+=("$name"); RESULTS+=("SKIPPED ($skip)"); echo "=== $name: SKIPPED ($skip)"; return; fi
    echo "=== $name"
    if env -u LD_LIBRARY_PATH bash -c "$cmd" > "$LOG/$name.log" 2>&1; then r=PASS; else r=FAIL; fi
    tail -3 "$LOG/$name.log" | sed 's/^/    /'
    NAMES+=("$name"); RESULTS+=("$r  ($((SECONDS - t0)) s, log: $LOG/$name.log)")
}
have_kratos () { [ -f "$KRATOS_ENV/bin/activate" ] && (source "$KRATOS_ENV/bin/activate" && python3 -c "import KratosMultiphysics.StructuralMechanicsApplication") >/dev/null 2>&1; }
[ -f "$FOAM11_BASHRC" ] && s11="" || s11="no OpenFOAM 11 at $FOAM11_BASHRC"
[ -f "$FOAM2406_BASHRC" ] && s24="" || s24="no OpenFOAM v2406 at $FOAM2406_BASHRC"
have_kratos && sk="" || sk="no Kratos 10.4 venv at $KRATOS_ENV"
[ -f "$ROOT/04_figures/src/publication/paper_figures/fields/rigid_0.3D.npz" ] && sd="" || sd="figure data not downloaded (./download_data.sh)"

[ -n "${SKIP_FAST:-}" ] && { s11f="SKIP_FAST set"; skf="SKIP_FAST set"; sdf="SKIP_FAST set"; }
run generators          "${s11f:-$s11}"            "source '$FOAM11_BASHRC' >/dev/null 2>&1; python3 '$ROOT/tests/test_generators.py'"
run plate_frequency     "${skf:-$sk}"             "source '$KRATOS_ENV/bin/activate'; python3 '$ROOT/tests/test_plate_frequency.py'"
run figures             "${sdf:-$sd}"             "'$ROOT/tests/test_figures.sh'"
run smoke_stabilityFoam "$s24"            "source '$FOAM2406_BASHRC' >/dev/null 2>&1; '$ROOT/tests/smoke_stabilityFoam.sh' ${N_RANKS:-4}"
run smoke_rigid         "$s24"            "source '$FOAM2406_BASHRC' >/dev/null 2>&1; '$ROOT/tests/smoke_rigid.sh' ${N_RANKS:-4}"
run smoke_fsi           "${s11:-$sk}"     "source '$FOAM11_BASHRC' >/dev/null 2>&1; source '$KRATOS_ENV/bin/activate'; '$ROOT/tests/smoke_fsi.sh' ${N_RANKS:-6}"

echo; echo "Summary"
fail=0
for i in "${!NAMES[@]}"; do printf "  %-20s %s\n" "${NAMES[$i]}" "${RESULTS[$i]}"; [[ "${RESULTS[$i]}" == FAIL* ]] && fail=1; done
exit $fail
