#!/bin/bash
# Rebuild the three fluid meshes of the 0.2D_rampU mesh-convergence study.
set -e
cd "$(dirname "$0")"

unset WM_PROJECT_DIR FOAM_ETC LD_LIBRARY_PATH
# the org-11 bashrc exits nonzero on this machine (harmless ldd probe) -> shield set -e
source /opt/openfoam11/etc/bashrc > /dev/null 2>&1 || true

for lvl in L1_base L2_refined L3_double_refined; do
    (
        cd "setup_files/openfoam2d_$lvl"
        rm -rf constant/polyMesh
        blockMesh > log.blockMesh 2>&1
        checkMesh > log.checkMesh 2>&1
    )
    printf '%-20s %s\n' "$lvl" \
        "$(grep 'nCells:' "setup_files/openfoam2d_$lvl/log.blockMesh")"
done
