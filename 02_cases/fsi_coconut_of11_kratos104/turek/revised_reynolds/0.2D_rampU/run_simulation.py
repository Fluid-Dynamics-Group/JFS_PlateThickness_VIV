#!/usr/bin/env python3
"""
Launch CoCoNuT 2D FSI simulation: Turek flag, revised_reynolds / 0.2D_rigidinit.

This case is initialised from the LAST solution (t = 150 s) of the rigid
force_element/0.2D OpenFOAM run, interpolated onto this (coarser) flexible mesh
with mapFields. The inlet is a uniform 1 m/s inflow (matching the rigid case),
applied from the first step onward. Structure (Kratos v104, Up*=25, E=2.3 MPa)
and all other boundary conditions are unchanged from revised_reynolds/0.2D.

Components:
  CFD  -> OpenFOAM v11 (coconut_foamRun, incompressibleFluid)
          interface patches: plateTop / plateEnd / plateBottom
  CSM  -> Kratos v104, 2D solid (Parts_Structure), sub-model-parts
          FlagTop / FlagEnd / FlagBottom

Before running:
    source /opt/openfoam11/etc/bashrc
    source /media/iman/data/coconut_env/bin/activate

Usage:
    python3 run_simulation.py
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import sys
import os
import glob
import shutil
import signal
import time
import json

sys.path.insert(0, P('/media/iman/data'))

from coconut import analysis

case_dir = os.path.dirname(os.path.abspath(__file__))
os.chdir(case_dir)

# --- OpenMPI session isolation ---------------------------------------------
# Concurrent `mpirun` OpenFOAM jobs by the same user share ONE orte/HNP session
# dir (default /tmp/ompi.<host>.<uid>); launching or terminating one then tears
# down the others. Give each case its own session dir so concurrent mpirun jobs
# are fully isolated. Must be set BEFORE CoCoNuT builds the solver env.
_mpi_session = os.path.join('/tmp', f'ompi_session_{os.path.basename(case_dir)}_{os.getuid()}')
os.makedirs(_mpi_session, exist_ok=True)
os.environ['TMPDIR'] = _mpi_session
os.environ['OMPI_MCA_orte_tmpdir_base'] = _mpi_session
print(f'[run_simulation] OpenMPI session isolated to {_mpi_session}', flush=True)
# ---------------------------------------------------------------------------


def _kill_stale_solvers_for_this_case():
    """SIGKILL orphaned CFD/CSM solver processes belonging to THIS case only."""
    case_prefix = case_dir + os.sep
    names = ('coconut_foamRun', 'run_kratos_structural')
    me = os.getpid()
    killed = []
    for entry in os.listdir('/proc'):
        if not entry.isdigit() or int(entry) == me:
            continue
        try:
            with open(f'/proc/{entry}/cmdline', 'rb') as fh:
                cmd = fh.read().replace(b'\x00', b' ').decode('utf-8', 'ignore')
            if not any(n in cmd for n in names):
                continue
            cwd = os.readlink(f'/proc/{entry}/cwd')
        except OSError:
            continue
        if cwd == case_dir or cwd.startswith(case_prefix) or case_prefix in cmd:
            try:
                os.kill(int(entry), signal.SIGKILL)
                killed.append(entry)
            except OSError:
                pass
    if killed:
        print(f'[run_simulation] killed {len(killed)} stale solver process(es) '
              f'for this case: {sorted(killed)}')
        time.sleep(2)


def _clear_stale_handshakes():
    """Remove leftover .coco handshake files so the new run starts clean."""
    coco = glob.glob(os.path.join(case_dir, '**', '*.coco'), recursive=True)
    for f in coco:
        try:
            os.remove(f)
        except OSError:
            pass
    if coco:
        print(f'[run_simulation] cleared {len(coco)} stale .coco handshake file(s)')


def _clean_stale_cfd_artifacts():
    """Remove zero-valued CFD time dirs that are not exactly '0', plus postProcessing/."""
    cfd_dir = os.path.join(case_dir, 'CFD')
    removed = []
    for path in glob.glob(os.path.join(cfd_dir, '0.*')):
        name = os.path.basename(path)
        try:
            is_zero_time = os.path.isdir(path) and float(name) == 0.0
        except ValueError:
            continue
        if is_zero_time and name != '0':
            shutil.rmtree(path, ignore_errors=True)
            removed.append(name)
    pp = os.path.join(cfd_dir, 'postProcessing')
    if os.path.isdir(pp):
        shutil.rmtree(pp, ignore_errors=True)
        removed.append('postProcessing')
    if removed:
        print(f'[run_simulation] cleaned stale CFD artifacts: {sorted(removed)}')


_kill_stale_solvers_for_this_case()
_clear_stale_handshakes()
_clean_stale_cfd_artifacts()

parameters_file = os.path.join(case_dir, 'parameters.json')
with open(parameters_file) as f:
    parameters = json.load(f)

simulation = analysis.Analysis(parameters)
simulation.run()
