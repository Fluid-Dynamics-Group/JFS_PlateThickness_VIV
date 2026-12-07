#!/bin/bash
#SBATCH --job-name=fsi_CASE
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --time=7-00:00:00
#SBATCH --account=cpu-s2-fluid_dynamics_group-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=<your_email>
#SBATCH --output=slurm.%j.out
#SBATCH --error=slurm.%j.err
#=============================================================================
# One boundary case of the (U_p*, h/D) stability map: CoCoNuT IQN-ILS coupling
# OpenFOAM 11 (coconut_foamRun, 6 MPI ranks) and Kratos 10.4
# (kratos_structure.v104), identical to the local t03d U_p* sweep.
#
# Fresh start or automatic restart: if case_restart_ts*.pickle files exist, the
# job resumes from the newest step that has ALL of its restart inputs (CoCoNuT
# pickle, Kratos .rest file, CFD processor time dir) and runs the remaining
# steps.  So a job that hits the wall-time limit is continued simply by
#     sbatch job.sl
# Paths below are set by ../../cluster_env.sh (edit that file once).
#=============================================================================
set -u
CASE_DIR=${SLURM_SUBMIT_DIR:-$(pwd)}
cd "$CASE_DIR"
source ../../cluster_env.sh            # SIF, COCONUT_PARENT

export OMP_NUM_THREADS=1
run_in_sif () {
    singularity exec -B "$PKG" "$SIF" bash -c \
        "source /opt/openfoam11/etc/bashrc >/dev/null 2>&1; export FOAM_USER_APPBIN=$COCONUT_FOAM_USER_DIR/bin FOAM_USER_LIBBIN=$COCONUT_FOAM_USER_DIR/lib PATH=$COCONUT_FOAM_USER_DIR/bin:\$PATH LD_LIBRARY_PATH=$COCONUT_FOAM_USER_DIR/lib:\${LD_LIBRARY_PATH:-} COCONUT_FOAM_USER_DIR=$COCONUT_FOAM_USER_DIR; mkdir -p $COCONUT_FOAM_USER_DIR/bin $COCONUT_FOAM_USER_DIR/lib; \
         export PYTHONPATH=$COCONUT_PARENT:\${PYTHONPATH:-}; export OMP_NUM_THREADS=1; export COCONUT_MACHINE=container; \
         cd '$CASE_DIR' && $1"
}

echo "=== $(basename "$CASE_DIR") on $(hostname) at $(date) ==="

# Self-healing loop (2026-10-02): on Pronghorn the CFD solver has frozen mid-step
# with no error (h0p60_UP20 at t = 7.808 s, h0p60_UP25); the driver then waits
# 7200 s for the surface file and exits with code 1.  Instead of ending the job,
# kill this case's leftover solver processes, restart from the newest complete
# restart point (<= 0.1 s lost) and continue, up to MAX_TRY times per job.
MAX_TRY=5
kill_leftovers () {   # only processes running inside THIS case directory
    for p in $(pgrep -u "$USER" -f "coconut_foamRun|mpirun|orted|python3|purge_postprocessing" 2>/dev/null); do
        cwd=$(readlink "/proc/$p/cwd" 2>/dev/null) || continue
        [[ "$cwd" == "$CASE_DIR"* ]] && kill -9 "$p" 2>/dev/null && echo "   killed leftover pid $p ($cwd)"
    done
}
for try in $(seq 1 $MAX_TRY); do
    echo "--- attempt $try/$MAX_TRY at $(date)"
    PREP=$(run_in_sif "python3 ../../tools/prepare_restart.py" 2>&1); echo "$PREP"
    grep -q "already complete" <<< "$PREP" && { echo "case complete"; break; }
    rm -f .driver_rc
    LOG="run_$(date +%Y%m%d_%H%M%S)_${SLURM_JOB_ID:-local}_try$try.log"
    # driver + purge watcher in the same container session; the watcher exits
    # when the driver does
    run_in_sif "python3 -u run_simulation.py > $LOG 2>&1 & PID=\$!; \
                ./purge_postprocessing.sh \$PID > purge.log 2>&1 & \
                wait \$PID; echo \$? > .driver_rc"
    rc=$(cat .driver_rc 2>/dev/null || echo 99)
    echo "driver exit code $rc"
    tail -n 30 "$LOG"
    [[ "$rc" == "0" ]] && break
    grep -q "Timed out waiting" "$LOG" && echo ">> CFD froze (surface-file timeout) -> restarting"
    kill_leftovers; sleep 30
done
echo "=== finished at $(date) ==="
