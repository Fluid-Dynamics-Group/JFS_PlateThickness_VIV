#!/bin/bash
# Bare-cylinder (h/D = 0) DMD point, the full-D paper procedure (Kant et al., FMFP 2022):
# simpleFoam 8000 its -> UB, U = UB + 0.01 x -> stabilityFoam 0-20 s -> DMD.
# Case files: /media/iman/data/stability_analysis/cylinder_paper_procedure
# (linked as thickness_analysis/DMD_cylinder/paper_procedure). Mesh: O-grid, same
# domain/patches as full-D (base_flow/system/blockMeshDict). Progress: run_paper_procedure.out
source /usr/lib/openfoam/openfoam2406/etc/bashrc || true
set -e
P=${JFS_DATA:-$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/data}/data/stability_analysis/cylinder_paper_procedure   # stabilityFoam case (raw-data deposit)
TOOLS=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis/DMD_cylinder/tools
export TMPDIR=$P/.mpi_tmp OMPI_MCA_orte_tmpdir_base=$P/.mpi_tmp
mkdir -p $TMPDIR

cd $P/base_flow
echo "$(date '+%F %T') simpleFoam start"
decomposePar -force > log.decomposePar 2>&1
mpirun --bind-to none -np 4 simpleFoam -parallel > log.simpleFoam 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1
LAST=$(ls -d [0-9]* | sort -g | tail -1)
echo "$(date '+%F %T') base flow taken from iteration $LAST"

rm -rf $P/stability/constant/polyMesh
cp -r constant/polyMesh $P/stability/constant/
/usr/bin/python3 $TOOLS/seed_paper_procedure.py $LAST
cd $P/stability
decomposePar -force > log.decomposePar 2>&1
echo "$(date '+%F %T') stabilityFoam start"
mpirun --bind-to none -np 8 stabilityFoam -parallel > log.stabilityFoam 2>&1
grep -q '^End' log.stabilityFoam
echo "$(date '+%F %T') stabilityFoam finished"

reconstructPar -fields '(U)' > log.reconstructPar_dmd 2>&1
echo "$(date '+%F %T') reconstructed U"
cd $(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis/DMD_cylinder
/usr/bin/python3 $TOOLS/dmd_cylinder.py > dmd_cylinder.out 2>&1
echo "$(date '+%F %T') DMD done: $(tail -1 dmd_cylinder.out)"
