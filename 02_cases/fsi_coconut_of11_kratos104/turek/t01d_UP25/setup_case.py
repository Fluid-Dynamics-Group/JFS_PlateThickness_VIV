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

# create new CFD folder (t/D = 0.1, h = 0.01 m)
# Domain extended to x in [-3, 4], y in [-0.8, 1.2]; inlet U = 1 m/s constant
shutil.copytree('../setup_files/openfoam2d_t01d', cfd_dir)
cfd_env = tools.get_solver_env(cfd_solver, cfd_dir)
subprocess.check_call('./setup_openfoam2d.sh', shell=True, cwd=cfd_dir, env=cfd_env)

# create new CSM folder (t/D = 0.1)
shutil.copytree('../setup_files/kratos_structure2d_t01d', csm_dir)

# E tuned for Up* = 25
# Formula: E = (2pi/lambda1^2)^2 * 12 * rho_s * U^2 * L^4 / (Up*^2 * D^2 * h^2)
# Parameters: lambda1=1.875, rho_s=10000, U=1, L=0.35, D=0.1, Up*=25, h=0.01
# Result: E = 9,200,000 Pa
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
                    "YOUNG_MODULUS": 9200000.0,
                    "POISSON_RATIO": 0.4
                },
                "Tables": {}
            }
        }
    ]
}

with open(join(csm_dir, 'StructuralMaterials.json'), 'w') as f:
    json.dump(materials, f, indent=2)

print('Setup complete.')
print(f'  CFD: {cfd_dir}  (t/D=0.1, domain x[-3,4] y[-0.8,1.2], U_inlet=1 m/s)')
print(f'  CSM: {csm_dir}  (E=9200000 Pa, Up*=25, nu=0.4, rho=10000 kg/m3)')
