#!/usr/bin/env python3
"""Generate every case directory of the splitter-plate thickness study.

Each case gets its own mesh, boundary conditions, base-flow settings and a
``modal_analysis`` sub-directory with the modal settings. Re-running this script
regenerates the scaffolding; it never touches results that already exist in
``out/`` or ``modal_analysis/output_dir/``.

Usage
-----
``python make_cases.py [caseName ...]``  (no arguments regenerates all cases)
"""

# Standard libraries
import json
import os
import shutil
import sys

# Local Libraries and methods
from splitter_mesh import build_mesh

TOOLS_DIRECTORY = os.path.dirname(os.path.abspath(__file__))
STUDY_DIRECTORY = os.path.dirname(TOOLS_DIRECTORY)

REYNOLDS_NUMBER = 150.0
MESH_FILE_NAME = 'splitter_wake.msh'

# name, thickness ratio, plate attached, source of the matching OpenFOAM case
CASES = [
    ('cylinder', 0.000, False, 'Expansion2/thickness_analysis/force_element/cylinder'),
    ('thin',     0.000, True,  'New_anlysis_new_mesh/thin  (t = 0.008 D, meshed as zero thickness)'),
    ('t0.1D',    0.100, True,  'New_anlysis_new_mesh/0.1D'),
    ('t0.2D',    0.200, True,  'New_anlysis_new_mesh/0.2D'),
    ('t0.21D',   0.210, True,  'Expansion3/ubuntu_system/between_02_03/0.21D'),
    ('t0.22D',   0.220, True,  'Expansion3/ubuntu_system/between_02_03/0.22D'),
    ('t0.23D',   0.230, True,  'Expansion3/ubuntu_system/between_02_03/0.23D'),
    ('t0.24D',   0.240, True,  'Expansion3/ubuntu_system/between_02_03/0.24D'),
    ('t0.25D',   0.250, True,  'Expansion3/ubuntu_system/between_02_03/0.25D'),
    ('t0.26D',   0.260, True,  'Expansion3/ubuntu_system/between_02_03/0.26D'),
    ('t0.27D',   0.270, True,  'Expansion3/ubuntu_system/between_02_03/0.27D'),
    ('t0.28D',   0.280, True,  'Expansion3/ubuntu_system/between_02_03/0.28D'),
    ('t0.29D',   0.290, True,  'Expansion3/ubuntu_system/between_02_03/0.29D'),
    ('t0.3D',    0.300, True,  'New_anlysis_new_mesh/0.3D'),
    ('t0.4D',    0.400, True,  'New_anlysis_new_mesh/0.4D'),
    ('t0.5D',    0.500, True,  'New_anlysis_new_mesh/0.5D'),
    ('t0.6D',    0.600, True,  'New_anlysis_new_mesh/0.6D'),
    ('t0.7D',    0.700, True,  'New_anlysis_new_mesh/0.7D'),
    ('t0.71D',   0.710, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.72D',   0.720, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.73D',   0.730, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.74D',   0.740, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.75D',   0.750, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.76D',   0.760, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.77D',   0.770, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.775D',  0.775, True,  'Expansion3/ubuntu_system/0.775D'),
    ('t0.78D',   0.780, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.79D',   0.790, True,  'no OpenFOAM counterpart - FELiCS refinement of the upper transition'),
    ('t0.8D',    0.800, True,  'New_anlysis_new_mesh/0.8D'),
    ('full_D',   1.000, True,  'Expansion3/full_cylinder_head'),
]

# The bare cylinder is the anchor of the continuation: its leading eigenvalue is
# known from workDir/Re150. Every other case is seeded by the driver with the
# eigenvalue of the preceding case; the values written here are only the
# starting point used when a case is solved on its own.
ANCHOR_GUESS = '0.67+0.16j'
FIRST_PLATE_GUESSES = ['0.60+0.05j', '0.40+0.00j', '0.75+0.05j']

# Tag 2 is the lower far field of the full domain. It used to be the symmetry
# plane of the half-domain variant of this study; it now carries exactly the
# conditions of the upper far field, tag 4, so that no symmetry is imposed on
# either the base flow or the perturbation.
BOUNDARY_CONDITIONS_BASE_FLOW = {
    "1": {"name": "custom", "specifics": [
        {"type": "Dirichlet", "value": 0.0, "variable": "ux"},
        {"type": "Dirichlet", "value": 0.0, "variable": "uy"},
        {"type": "Neumann", "value": 0.0, "variable": "p"},
    ]},
    "2": {"name": "custom", "specifics": [
        {"type": "Neumann", "value": 0.0, "variable": "ux"},
        {"type": "Dirichlet", "value": 0.0, "variable": "uy"},
        {"type": "Neumann", "value": 0.0, "variable": "p"},
    ]},
    "3": {"name": "custom", "specifics": [
        {"type": "Neumann", "value": 0.0, "variable": "ux"},
        {"type": "Neumann", "value": 0.0, "variable": "uy"},
        {"type": "Dirichlet", "value": 0.0, "variable": "p"},
    ]},
    "4": {"name": "custom", "specifics": [
        {"type": "Neumann", "value": 0.0, "variable": "ux"},
        {"type": "Dirichlet", "value": 0.0, "variable": "uy"},
        {"type": "Neumann", "value": 0.0, "variable": "p"},
    ]},
    "5": {"name": "wall"},
}

BOUNDARY_CONDITIONS_MODAL = {
    "1": {"name": "zeroDirichlet"},
    "2": {"name": "zeroDirichlet"},
    "3": {"name": "zeroDirichlet"},
    "4": {"name": "zeroDirichlet"},
    "5": {"name": "wall"},
}


def felics_settings(
        analysisMode,
        boundaryConditionFile,
        meshFile,
        meanFlowFile,
        exportFolder,
        eigenValueGuess,
        numberOfSolutions,
):
    """Assemble a FELiCS settings dictionary for one run.

    Parameters
    ----------
    analysisMode : str
        Value of ``Case.AnalysisMode``.
    boundaryConditionFile, meshFile, meanFlowFile, exportFolder : str
        Paths, relative to the directory the run is started from.
    eigenValueGuess : list of str
        Shifts handed to the shift-invert eigenvalue solver.
    numberOfSolutions : int
        Number of eigenvalues requested per shift.

    Returns
    -------
    dict
        The settings, ready to be serialised as JSON.
    """
    return {
        "BoundaryCondition": {"BCsFilePath": boundaryConditionFile},
        "Case": {
            "AnalysisMode": analysisMode,
            "CalculateAdjoint": False,
            "CoordinateSystem": "Cartesian",
            "m": 0.0,
            "MeshFilePath": meshFile,
            "MolVisc": 1.0 / REYNOLDS_NUMBER,
            "MolViscModel": "Constant",
            "nDim": 2,
            "Reaction": False,
            "SetOfEquations": {
                "Momentum": {"Equation": "NSPrimitive", "Variable": "u"},
                "Mass": {"Equation": "Continuity", "Variable": "p"},
                "Energy": {"Equation": "None", "Variable": "None"},
                "Species": {"Equation": "None", "Variable": "None"},
                "EquationOfState": {"Equation": "None", "Variable": "None"},
            },
            "SpeciesFilePath": "",
            "TransVelFluc": False,
            "TurbulenceModel": "None",
        },
        "Export": {"ExportFolder": exportFolder, "Video": False},
        "FlowInput": {
            "AveragingDirection": "None",
            "MeanFlowFilePath": meanFlowFile,
        },
        "IOResolvent": {
            "ForcingBoundaryIndices": [],
            "ForcingMode": "Body",
            "Omegas": [],
            "ResponseCoeff": [],
        },
        "Numerics": {
            "EigenValueGuess": eigenValueGuess,
            "nSolut": numberOfSolutions,
            "PolynomialOrder": {"u": 2, "p": 1},
        },
    }


SOLVE_BASE_FLOW_TEMPLATE = '''#!/usr/bin/env python3
"""Base flow for the %(caseName)s case (t/D = %(thickness).3f, Re = %(reynolds)g).

Run from this directory with the felics conda environment active:

    python solveBaseFlow.py
"""

# Standard libraries
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'tools'))

# Local Libraries and methods
from thickness_study import (
    calculate_base_flow,
    create_fel_file_from_h5,
    create_initial_solution_as_fel_file,
    verify_wall_no_slip,
)

THICKNESS_RATIO = %(thickness)r
HAS_PLATE = %(hasPlate)r

create_initial_solution_as_fel_file(
    'initial_solution.fel',
    THICKNESS_RATIO,
    HAS_PLATE,
)
# The Reynolds number ramp is left at the default of thickness_study, which
# starts at Re = 1 so that the first solve is essentially Stokes flow.
calculate_base_flow(
    'baseflow.json',
)
verify_wall_no_slip(
    'out/baseFlow.h5',
    'out/mesh.h5',
    THICKNESS_RATIO,
    HAS_PLATE,
)
create_fel_file_from_h5(
    'base_flow_for_FELiCS.fel',
    'out/baseFlow.h5',
    'out/mesh.h5',
)
'''

README_TEMPLATE = '''# %(caseName)s - cylinder with a rear splitter plate, t/D = %(thickness).3f

Re = %(reynolds)g based on the cylinder diameter and the free-stream velocity.
Non-dimensionalised with D = 1 and U = 1, so `MolVisc = 1/%(reynolds)g`.
Corresponding OpenFOAM case: `%(source)s`.

Geometry: cylinder of diameter 1 centred at the origin%(bodyDescription)s.
The whole domain is meshed, `x` in [-100, 200] and `y` in [-25, 25]. No
symmetry condition is imposed anywhere, so the base flow is free to become
asymmetric and the spectrum contains the symmetric modes as well as the
antisymmetric ones.

## Run

```bash
conda activate felics
export FELICS_SRC=<FELiCS clone>/src
python ../tools/make_cases.py --mesh-only %(caseName)s   # builds %(meshFile)s (Gmsh)
python solveBaseFlow.py                 # base flow, writes base_flow_for_FELiCS.fel
cd modal_analysis && ln -sf ../%(meshFile)s . && ln -sf ../base_flow_for_FELiCS.fel .
python $FELICS_SRC/main.py -f modal.json   # spectrum + modes
python PlotSpectrumAnnotated.py
```

Or let the driver do it, in continuation order, from the study root (meshes first):

```bash
python tools/make_cases.py --mesh-only
python tools/run_continuation.py            # --only %(caseName)s for this case
```

## Files

| File | Purpose |
| --- | --- |
| `%(meshFile)s` | Mesh, generated by `tools/splitter_mesh.py` |
| `baseflow.json` | FELiCS settings for the base flow |
| `bc.json` | Base-flow boundary conditions |
| `solveBaseFlow.py` | Damped Newton solve with Reynolds continuation from Re = 1 to %(reynolds)g |
| `modal_analysis/modal.json` | FELiCS settings for the modal analysis |
| `modal_analysis/bc_modal.json` | Perturbation boundary conditions |

## Eigenvalue guess

`EigenValueGuess` in `modal_analysis/modal.json` is the shift of the
shift-invert search, and FELiCS returns the `nSolut` eigenvalues *closest to
it*. It is not a physical parameter, but a badly placed shift silently returns
the wrong part of the spectrum, so the driver sets it from the converged
eigenvalue of the previous thickness rather than leaving it fixed.
'''


def write_json(path, data):
    """Write ``data`` to ``path`` as indented JSON."""
    with open(path, 'w') as handle:
        json.dump(data, handle, indent=4)
        handle.write('\n')


def make_case(caseName, thickness, hasPlate, source):
    """Create or refresh one case directory.

    Parameters
    ----------
    caseName : str
        Directory name of the case.
    thickness : float
        Plate thickness divided by the cylinder diameter.
    hasPlate : bool
        Whether a splitter plate is attached.
    source : str
        The OpenFOAM case this one corresponds to, quoted in the README.
    """
    caseDirectory = os.path.join(STUDY_DIRECTORY, caseName)
    modalDirectory = os.path.join(caseDirectory, 'modal_analysis')
    os.makedirs(modalDirectory, exist_ok=True)

    numberNodes = build_mesh(
        thickness,
        os.path.join(caseDirectory, MESH_FILE_NAME),
        hasPlate=hasPlate,
    )

    write_json(os.path.join(caseDirectory, 'bc.json'), BOUNDARY_CONDITIONS_BASE_FLOW)
    write_json(
        os.path.join(modalDirectory, 'bc_modal.json'),
        BOUNDARY_CONDITIONS_MODAL,
    )

    write_json(
        os.path.join(caseDirectory, 'baseflow.json'),
        felics_settings(
            'Modal',
            'bc.json',
            MESH_FILE_NAME,
            'initial_solution.fel',
            'out',
            [ANCHOR_GUESS],
            20,
        ),
    )

    if caseName == 'cylinder':
        guesses = [ANCHOR_GUESS]
    elif caseName == 'thin':
        guesses = list(FIRST_PLATE_GUESSES)
    else:
        guesses = [ANCHOR_GUESS]
    write_json(
        os.path.join(modalDirectory, 'modal.json'),
        felics_settings(
            'Modal',
            'bc_modal.json',
            MESH_FILE_NAME,
            'base_flow_for_FELiCS.fel',
            'output_dir',
            guesses,
            25,
        ),
    )

    substitutions = {
        'caseName': caseName,
        'thickness': thickness,
        'hasPlate': hasPlate,
        'reynolds': REYNOLDS_NUMBER,
        'source': source,
        'meshFile': MESH_FILE_NAME,
        'bodyDescription': (
            '' if not hasPlate else
            ', with a splitter plate of thickness %.3f D reaching from the '
            'cylinder rear to x = 4 D (plate length 3.5 D)' % thickness
        ),
    }
    with open(os.path.join(caseDirectory, 'solveBaseFlow.py'), 'w') as handle:
        handle.write(SOLVE_BASE_FLOW_TEMPLATE % substitutions)
    with open(os.path.join(caseDirectory, 'README.md'), 'w') as handle:
        handle.write(README_TEMPLATE % substitutions)

    shutil.copy(
        os.path.join(TOOLS_DIRECTORY, 'PlotSpectrumAnnotated.py'),
        os.path.join(modalDirectory, 'PlotSpectrumAnnotated.py'),
    )

    print('%-10s t/D = %.3f  plate = %-5s  mesh %6d nodes  -> %s'
          % (caseName, thickness, hasPlate, numberNodes, caseDirectory))


if __name__ == '__main__':
    # python tools/make_cases.py [--mesh-only] [case ...]
    #   --mesh-only: write only splitter_wake.msh (the case settings in the repository are kept)
    meshOnly = '--mesh-only' in sys.argv[1:]
    requested = [a for a in sys.argv[1:] if a != '--mesh-only']
    for name, ratio, plate, src in CASES:
        if requested and name not in requested:
            continue
        if meshOnly:
            numberNodes = build_mesh(ratio, os.path.join(STUDY_DIRECTORY, name, MESH_FILE_NAME), hasPlate=plate)
            print('%-10s mesh %6d nodes' % (name, numberNodes))
        else:
            make_case(name, ratio, plate, src)
