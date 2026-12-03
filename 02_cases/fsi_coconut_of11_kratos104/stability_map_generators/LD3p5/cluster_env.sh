# Paths on Pronghorn -- check once after staging (see README.md).
GROUP_DIR=<CLUSTER_GROUP_DIR>
PKG=$GROUP_DIR/pronghorn_boundary                 # this folder, staged
COCONUT_PARENT=$PKG/coconut_src                   # contains coconut/ (shipped copy)
# the container, built from container/*.def: either next to the package in the
# group folder, or inside container/ of the package
SIF=$GROUP_DIR/coconut_of11_kratos104.sif
[ -f "$SIF" ] || SIF=$PKG/container/coconut_of11_kratos104.sif
# user-compiled OpenFOAM binaries (coconut_foamRun) go here instead of the
# default ~/OpenFOAM/<user>-11 (the home quota on Pronghorn is too small)
export COCONUT_FOAM_USER_DIR=$PKG/foam_user
