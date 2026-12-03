#!/bin/bash
# Run ONCE on the Pronghorn login node after staging this folder and the .sif.
#  1. compiles coconut_foamRun (OpenFOAM 11) into ~/OpenFOAM/<user>-11/ so the
#     jobs do not all wmake it at the same time on their first launch;
#  2. checks that CoCoNuT, Kratos 10.4 and the solver are importable/found.
set -e
cd "$(dirname "$0")"
source ./cluster_env.sh
[ -f "$SIF" ] || { echo "SIF not found: $SIF"; exit 1; }
SRC=$COCONUT_PARENT/coconut/coupling_components/solver_wrappers/openfoam/v11/coconut_foamRun
singularity exec -B "$PKG" "$SIF" bash -c "
  source /opt/openfoam11/etc/bashrc >/dev/null 2>&1; export FOAM_USER_APPBIN=$COCONUT_FOAM_USER_DIR/bin FOAM_USER_LIBBIN=$COCONUT_FOAM_USER_DIR/lib PATH=$COCONUT_FOAM_USER_DIR/bin:\$PATH LD_LIBRARY_PATH=$COCONUT_FOAM_USER_DIR/lib:\${LD_LIBRARY_PATH:-} COCONUT_FOAM_USER_DIR=$COCONUT_FOAM_USER_DIR; mkdir -p $COCONUT_FOAM_USER_DIR/bin $COCONUT_FOAM_USER_DIR/lib
  export PYTHONPATH=$COCONUT_PARENT COCONUT_MACHINE=container
  set -e
  echo '--- wmake coconut_foamRun'; wmake $SRC > $PKG/log.wmake_coconut_foamRun 2>&1 || { tail -30 $PKG/log.wmake_coconut_foamRun; exit 1; }
  which coconut_foamRun
  python3 -c 'import coconut, KratosMultiphysics, KratosMultiphysics.StructuralMechanicsApplication; print(\"CoCoNuT + Kratos import OK\")'
"
echo "ready: submit with ./submit.sh 1   (priority-1 cases)  or  ./submit.sh all"
