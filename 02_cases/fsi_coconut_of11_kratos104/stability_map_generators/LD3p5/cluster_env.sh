# Paths used by the job scripts (cases/<case>/job.sl sources ../../cluster_env.sh).
# Defaults point inside this repository; override any of them by exporting it first.
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../../../.." && pwd)
PKG=${PKG:-$REPO}                                         # folder bound into the container
COCONUT_PARENT=${COCONUT_PARENT:-$REPO/01_solvers}        # contains coconut/
SIF=${SIF:-$REPO/01_solvers/container/coconut_of11_kratos104.sif}   # built from container/*.def
# user-compiled OpenFOAM binaries (coconut_foamRun) go here instead of ~/OpenFOAM/<user>-11
export COCONUT_FOAM_USER_DIR=${COCONUT_FOAM_USER_DIR:-$HERE/foam_user}
