import json
import shutil
import subprocess
from os.path import join

from coconut import tools

cfd_solver = 'openfoam.v11'
csm_solver = 'kratos_structure.v104'
cfd_dir = './CFD'
csm_dir = './CSM'

# copy run_simulation.py script to main directory
shutil.copy('../../run_simulation.py', './')

# clean working directories
shutil.rmtree(cfd_dir, ignore_errors=True)
shutil.rmtree(csm_dir, ignore_errors=True)

# create CFD folder (t/D = 0.3, h = 0.03 m)
# Domain x in [-3, 4], y in [-0.8, 1.2]; inlet ramps 0.01 -> 1 m/s over t=[0.2, 4] s
shutil.copytree('../setup_files/openfoam2d_t03d', cfd_dir)
cfd_env = tools.get_solver_env(cfd_solver, cfd_dir)
subprocess.check_call('./setup_openfoam2d.sh', shell=True, cwd=cfd_dir, env=cfd_env)

# run on 6 subdomains (setup_files ships 2)
with open(join(cfd_dir, 'system/decomposeParDict')) as f:
    dpd = f.read()
dpd = dpd.replace('numberOfSubdomains   2;', 'numberOfSubdomains   6;')
with open(join(cfd_dir, 'system/decomposeParDict'), 'w') as f:
    f.write(dpd)

# writeInterval: at dt=0.0001 a dump every 1000 steps is one per 0.1 s.
# Must stay an exact divisor of save_restart (1000) in parameters.json so
# every restart point has a matching CFD time directory (restart_clean.sh needs it).
with open(join(cfd_dir, 'system/controlDict')) as f:
    cd = f.read()
cd = cd.replace('writeInterval   20;', 'writeInterval   1000;')
cd = cd.replace('endTime         6;', 'endTime         1e15;')
with open(join(cfd_dir, 'system/controlDict'), 'w') as f:
    f.write(cd)

# create CSM folder (t/D = 0.3)
shutil.copytree('../setup_files/kratos_structure2d_t03d', csm_dir)

# E tuned for Up* = 30
# Formula: E = (2pi/lambda1^2)^2 * 12 * rho_s * U^2 * L^4 / (Up*^2 * D^2 * h^2)
# Parameters: lambda1=1.875, rho_s=10000, U=1, L=0.35, D=0.1, Up*=30, h=0.03
# Result: E = 710,106 Pa   ->  KB = 0.4472,  f_n = 0.3333 Hz
# Bracketing case: UP*=25 decays (no response), UP*=35 flaps at A*=0.81,
# so the onset of self-excited flapping lies in between.  Same 0.001 m
# initial kick as the rest of the sweep, so sigma(UP*) is comparable.
materials = {
    "properties": [
        {
            "model_part_name": "Structure.Parts_Structure",
            "properties_id": 1,
            "Material": {
                "constitutive_law": {
                    "name": "LinearElasticPlaneStrain2DLaw"
                },
                "Variables": {
                    "DENSITY": 10000.0,
                    "YOUNG_MODULUS": 710105.8,
                    "POISSON_RATIO": 0.4
                },
                "Tables": {}
            }
        }
    ]
}

with open(join(csm_dir, 'StructuralMaterials.json'), 'w') as f:
    json.dump(materials, f, indent=2)

# thin out the Kratos VTK dump (ships at every 20 steps = 10,000 files over this run)
pp_file = join(csm_dir, 'ProjectParameters.json')
with open(pp_file) as f:
    pp = json.load(f)
pp['output_processes']['vtk_output'][0]['Parameters']['output_interval'] = 1000

# Released-from-rest, a sub-critical and a marginally super-critical flag are
# indistinguishable inside 20 s: t03d_UP25 sat symmetric and DECAYING for 16 s.
# Kick the structure by 0.001 m instead, so each case yields a signed growth
# rate and sigma(UP*) crossing zero pins the onset. Kratos AnalysisStage
# _CreateProcesses iterates every key under "processes", so this custom list is
# picked up; the module imports from cwd=CSM. See apply_initial_kick_process.py.
shutil.copy('../apply_initial_kick_process.py', csm_dir)
pp['processes']['initial_conditions_process_list'] = [
    {
        "python_module": "apply_initial_kick_process",
        "process_name": "ApplyInitialKickProcess",
        "Parameters": {
            "model_part_name": "Structure",
            "amplitude": 0.001,
            "ramp_time": 4.0,
            "direction": [0.0, 1.0, 0.0]
        }
    }
]

with open(pp_file, 'w') as f:
    json.dump(pp, f, indent=2)

print('Setup complete.')
print(f'  CFD: {cfd_dir}  (t/D=0.3, hex blockMesh, 6 subdomains)')
print(f'  CSM: {csm_dir}  (E=710106 Pa, Up*=30, KB=0.4472, f_n=0.3333 Hz)')
