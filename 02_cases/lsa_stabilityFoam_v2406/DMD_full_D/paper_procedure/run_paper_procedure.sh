#!/bin/bash
# Paper procedure (Kant et al., FMFP 2022): simpleFoam 8000 its -> UB, U = UB + 0.01 x -> stabilityFoam.
source /usr/lib/openfoam/openfoam2406/etc/bashrc || true
set -e
P=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis/DMD_full_D/paper_procedure
cd $P/base_flow
while pgrep -f "simpleFoam -parallel" -u iman > /dev/null && ! grep -q "^End" log.simpleFoam; do sleep 30; done
sleep 10
reconstructPar -latestTime > log.reconstructPar 2>&1
LAST=$(ls -d [0-9]* | sort -g | tail -1)
echo "base flow taken from iteration $LAST"
rm -rf $P/stability/constant/polyMesh
cp -r constant/polyMesh $P/stability/constant/
/usr/bin/python3 $P/../tools/seed_paper_procedure.py $LAST
cd $P/stability
decomposePar -force > log.decomposePar 2>&1
mpirun --bind-to none -np 8 stabilityFoam -parallel > log.stabilityFoam 2>&1
echo "stabilityFoam finished"
