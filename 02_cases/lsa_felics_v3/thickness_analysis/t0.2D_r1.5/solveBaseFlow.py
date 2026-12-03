#!/usr/bin/env python3
"""Base flow for the t0.2D_r1.5 case (t/D = 0.200, Re = 150).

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

THICKNESS_RATIO = 0.2
HAS_PLATE = True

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
