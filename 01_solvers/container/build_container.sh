#!/bin/bash
# Build on a machine where you have root (e.g. this workstation), then copy the
# .sif to $SIF on Pronghorn (see ../cluster_env.sh):
#   sudo ./build_container.sh
#   rsync -av coconut_of11_kratos104.sif <netid>@pronghorn.rc.unr.edu:<CLUSTER_GROUP_DIR>/
set -e
cd "$(dirname "$0")"
singularity build coconut_of11_kratos104.sif coconut_of11_kratos104.def
singularity test coconut_of11_kratos104.sif
