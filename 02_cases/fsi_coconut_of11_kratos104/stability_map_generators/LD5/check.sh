#!/bin/bash
# Status of the L/D = 5 boundary cases: SLURM state, t / t_end, mean C_D and the
# stability criterion (C_L,rms over the last 5 s, stable < 5e-3); also flags
# stalled / not-queued runs and the last error in the newest log, and writes
# cases/<case>/stability.txt.
#     ./check.sh                        all cases
#     ./check.sh h0p40_UP40_LD5 ...     named cases
#     watch -n 600 ./check.sh           refresh every 10 min
cd "$(dirname "$0")"
source cluster_env.sh 2>/dev/null || source ../pronghorn_boundary/cluster_env.sh
if [ $# -eq 0 ]; then set -- $(ls -d cases/h*/ cases_batch*/h*/ 2>/dev/null)
else set -- $(for c in "$@"; do d=$(ls -d cases*/"$c"/ 2>/dev/null | head -1); echo "${d:-cases/$c}"; done); fi
# name jobid state elapsed, newest job first
export SQUEUE_TABLE=$(squeue -u "$USER" -h -o "%j %i %T %M" --sort=-i 2>/dev/null)
printf "%-16s %-8s %9s %11s\n" case state jobid elapsed
singularity exec -B "$PKG" -B "$PWD" "$SIF" python3 tools/check_LD.py "$@"
