"""
This file contains the module load commands for the solvers, for different machines in form of python-dict. This
is used for setting up the environment variables required by the solvers. During the simulation, the solver wrapper
uses the environment variables in all the spawned processes, used for executing the solver-specific terminal commands
in the various stages of the simulation.
"""

import os

# Machine selection. Defaults to 'container': generic commands that work in the
# Singularity/Apptainer container and on any machine with OpenFOAM 11 in /opt/openfoam11
# (or set FOAM11_BASHRC) and Kratos 10.4 importable from the active Python.
# 'local' holds the authors' workstation paths.
machine_name = os.environ.get('COCONUT_MACHINE', 'container')

solver_load_cmd_dict = {
    # ── Self-contained Singularity container (Ubuntu 24.04, OpenFOAM-11 foundation,
    #    Kratos 10.4 via pip). Used on HPC (e.g. UNR Pronghorn). Kratos is already on
    #    PYTHONPATH from the wheel, so only OpenFOAM needs sourcing here. ──────────
    'container': {
        # '.' = the Kratos working directory (CSM/): the custom processes of the
        # cases (apply_initial_kick_process, tip_monitor_process) are imported from there
        'kratos_structure.v104': 'export PYTHONPATH=.:${PYTHONPATH:-} && export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}',
        # COCONUT_FOAM_USER_DIR (set by the job scripts) moves the user-compiled
        # coconut_foamRun out of ~/OpenFOAM, whose quota is too small on Pronghorn;
        # it has to be re-applied here because sourcing the bashrc resets it
        'openfoam.v11': '. ${FOAM11_BASHRC:-/opt/openfoam11/etc/bashrc} && if [ -n "${COCONUT_FOAM_USER_DIR:-}" ]; then '
                        'export FOAM_USER_APPBIN=$COCONUT_FOAM_USER_DIR/bin '
                        'FOAM_USER_LIBBIN=$COCONUT_FOAM_USER_DIR/lib '
                        'PATH=$COCONUT_FOAM_USER_DIR/bin:$PATH '
                        'LD_LIBRARY_PATH=$COCONUT_FOAM_USER_DIR/lib:$LD_LIBRARY_PATH; fi',
        'openfoam.v10': '. /usr/lib/openfoam/openfoam2406/etc/bashrc',
    },
    # ── Local workstation (Ubuntu, OpenFOAM-v2406, Python-3.14 venv) ──────────
    # Kratos: activate the venv that has KratosMultiphysics 10.4 installed.
    # OpenFOAM: already sourced in ~/.bashrc; 'true' inherits the parent env.
    'local': {
        'kratos_structure.v104': (
            'export PATH=/media/iman/data/coconut_env/bin:$PATH && '
            'export PYTHONPATH=/media/iman/data:$PYTHONPATH && '
            'export OMP_NUM_THREADS=2'   # cap Kratos at 2 cores (OpenFOAM uses 8 MPI ranks -> 10 cores total).
            # NB: i9-13900K has 24 PHYSICAL cores (8 P + 16 E) but 32 threads. Open MPI
            # allocates by physical core, so ranks must stay <= 24 or mpirun aborts with
            # "not enough slots". Do not size this from `nproc` (=32).
            # This box often runs several FSI cases at once -- size to SHARE, not to
            # saturate, and check `pgrep -af run_kratos_structural` before scaling up.
        ),
        # ESI v2406. NB: ~/.bashrc sources OpenFOAM-11 (/opt/openfoam11) *after* ESI,
        # so the inherited shell PATH points at OF11 (writes Ccx/Ccy/Ccz). We must
        # source ESI explicitly here so the solver env uses ESI v2406 (writes Cx/Cy/Cz),
        # which is what the v10 wrapper's read_face_centres expects.
        'openfoam.v10': '. /usr/lib/openfoam/openfoam2406/etc/bashrc',
        # Foundation v11 — only available after: sudo apt-get install openfoam11
        'openfoam.v11': '. /opt/openfoam11/etc/bashrc',
    },
    'ugent_cluster_RHEL8': {
        'fluent.v2023R1': 'ml ANSYS_CFD/2023R1',
        'fluent.v2024R1': 'ml ANSYS_CFD/2024R1',
        'fluent.v2024R2': 'ml ANSYS_CFD/2024R2',
        'fluent.v2025R2': 'ml ANSYS_CFD/2025R2',
        'kratos_structure.v94': 'ml Kratos/9.4.5-Anaconda3-2023.09-Python-3.11',
        'openfoam.v10': 'ml OpenFOAM/10-foss-2023a && source $FOAM_BASH',
        'openfoam.v11': 'ml OpenFOAM/11-foss-2023a && source $FOAM_BASH',
        'abaqus.v2023': 'ml intel/2022b && ml ABAQUS/2023',
        'abaqus.v2024': 'ml intel/2022b && ml ABAQUS/2024',
        'abaqus_cse.v2025': 'ml ABAQUS/2025'
    },
    'ugent_hpc': {
        'fluent.v2023R1': 'ml FLUENT/2023R1 ; ml iimpi/2023a ; unset SLURM_GTIDS '
                          '&& export ANSYSLI_SERVERS=2325@ir03lic1.ugent.be '
                          '&& export ANSYSLMD_LICENSE_FILE=1055@ir03lic1.ugent.be',
        'fluent.v2024R1': 'ml FLUENT/2024R1 ; unset SLURM_GTIDS '
                          '&& export ANSYSLI_SERVERS=2325@ir03lic1.ugent.be '
                          '&& export ANSYSLMD_LICENSE_FILE=1055@ir03lic1.ugent.be',
        'fluent.v2024R2': 'ml FLUENT/2024R2 ; unset SLURM_GTIDS '
                          '&& export ANSYSLI_SERVERS=2325@ir03lic1.ugent.be '
                          '&& export ANSYSLMD_LICENSE_FILE=1055@ir03lic1.ugent.be',
        'abaqus.v2024': 'ml intel/2024a; ml ABAQUS/2024-hotfix-2405; unset SLURM_GTIDS',
        'kratos_structure.v94': 'export OMP_PROC_BIND=TRUE',  # needs to be FALSE in job script, but TRUE for Kratos
        'openfoam.v10': 'ml OpenFOAM/10-foss-2023a; source $FOAM_BASH',
        'openfoam.v11': 'ml OpenFOAM/11-foss-2023a; source $FOAM_BASH'
    },
    'hortense': {
        'fluent.v2023R1': 'ml FLUENT/2023R1 ; ml intel/2021a '
                          '; export ANSYSLI_SERVERS=2325@ir03lic1.ugent.be '
                          '&& export ANSYSLMD_LICENSE_FILE=1055@ir03lic1.ugent.be',
        'kratos_structure.v94': 'export OMP_PROC_BIND=TRUE',  # needs to be FALSE in job script, but TRUE for Kratos
    }
}


def get_solver_cmd(solver_name):
    return solver_load_cmd_dict[machine_name][solver_name]
