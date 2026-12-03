#!/bin/bash
# usage: run_modal.sh [thin t0.1D ...]   FELiCS modal analysis about each thickness's DNS mean
# The felics env's own libstdc++ must come first: ~/.bashrc puts /usr/lib/x86_64-linux-gnu
# ahead of it, and scipy.spatial then fails (CXXABI_1.3.15 not found).
PY=/home/iman/miniforge3/envs/felics/bin/python
export LD_LIBRARY_PATH=/home/iman/miniforge3/envs/felics/lib:$LD_LIBRARY_PATH
FELICS=/home/iman/FELICS/FELiCS/src/main.py
HERE=/home/iman/FELICS/FELiCS/workDir/mean_flow_thickness
for c in ${@:-thin t0.1D t0.2D t0.775D t1.0D}; do
  cd $HERE/$c || continue
  echo "$(date '+%F %T') $c modal start" >> $HERE/modal.log
  $PY $FELICS -f modal.json > modal_run.log 2>&1 \
    && echo "$(date '+%F %T') $c modal done" >> $HERE/modal.log \
    || echo "$(date '+%F %T') $c modal FAILED" >> $HERE/modal.log
done
echo "$(date '+%F %T') all done" >> $HERE/modal.log
