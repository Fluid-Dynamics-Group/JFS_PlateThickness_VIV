#!/bin/bash
# Linear stability by time stepping, procedure of Kant et al. (FMFP 2022):
#   simpleFoam (8000 iterations) -> base flow UB;  U = UB + 0.01 e_x;  stabilityFoam 0-20 s;  DMD.
# The same script serves DMD_full_D (h/D = 1) and DMD_cylinder (bare cylinder).
#
#   source /usr/lib/openfoam/openfoam2406/etc/bashrc      # OpenFOAM v2406, with stabilityFoam compiled (INSTALL.md)
#   ./run_paper_procedure.sh [N_RANKS]                     # default 8
#
# Optional (used by tests/smoke_stabilityFoam.sh): SIMPLE_END (iterations), STAB_END (s),
# SKIP_DMD=1.  Outputs: base_flow/<last iteration>, stability/<times>, ../dmd_result.csv.
set -e
N=${1:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=$(dirname "$HERE")
command -v simpleFoam >/dev/null || { echo "source OpenFOAM v2406 first"; exit 1; }
command -v stabilityFoam >/dev/null || { echo "stabilityFoam not found: compile 01_solvers/stabilityFoam (INSTALL.md)"; exit 1; }
# each run gets its own Open MPI session directory (concurrent runs do not collide)
export TMPDIR=$HERE/.mpi_tmp OMPI_MCA_orte_tmpdir_base=$HERE/.mpi_tmp
mkdir -p "$TMPDIR"

solve () {   # solve <application>: in the current case, serial or on N ranks
    if [ "$N" -gt 1 ]; then
        foamDictionary -entry numberOfSubdomains -set "$N" system/decomposeParDict > /dev/null 2>&1
        decomposePar -force > log.decomposePar 2>&1
        mpirun --bind-to none -np "$N" "$1" -parallel > "log.$1" 2>&1
    else
        "$1" > "log.$1" 2>&1
    fi
    grep -q '^End' "log.$1" || { echo "$1 failed: see $PWD/log.$1"; exit 1; }
}

echo "$(date '+%F %T') base flow (simpleFoam)"
cd "$HERE/base_flow"
if [ -n "${SIMPLE_END:-}" ]; then
    foamDictionary -entry endTime -set "$SIMPLE_END" system/controlDict > /dev/null 2>&1
    foamDictionary -entry writeInterval -set "$SIMPLE_END" system/controlDict > /dev/null 2>&1
fi
[ -d constant/polyMesh ] || blockMesh > log.blockMesh 2>&1
solve simpleFoam
if [ "$N" -gt 1 ]; then reconstructPar -latestTime > log.reconstructPar 2>&1; fi
LAST=$(foamListTimes -latestTime | tail -1)
[ -n "$LAST" ] && [ -f "$LAST/U" ] || { echo "no base-flow time written in $PWD"; exit 1; }
echo "$(date '+%F %T') base flow taken from iteration $LAST"

rm -rf "$HERE/stability/constant/polyMesh"
cp -r constant/polyMesh "$HERE/stability/constant/"
python3 "$STUDY/tools/seed_paper_procedure.py" "$LAST"

echo "$(date '+%F %T') stabilityFoam"
cd "$HERE/stability"
if [ -n "${STAB_END:-}" ]; then
    foamDictionary -entry endTime -set "$STAB_END" system/controlDict > /dev/null 2>&1
fi
solve stabilityFoam
if [ "$N" -gt 1 ]; then reconstructPar -fields '(U)' > log.reconstructPar 2>&1; fi
echo "$(date '+%F %T') stabilityFoam finished"

if [ -z "${SKIP_DMD:-}" ]; then
    cd "$STUDY"
    python3 tools/dmd_*.py > dmd.out 2>&1
    echo "$(date '+%F %T') DMD done: $(tail -1 dmd.out)"
fi
