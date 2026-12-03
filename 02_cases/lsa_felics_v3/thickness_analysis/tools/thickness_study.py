#  ___________________________________   _______________________________________________________
# /-----------------------------------\ /-------------------------------------------------------\
# |   (         (                (     |  This source code is part of FELiCS                     |
# |   )\ )     ) )        (      )\ )  |  (F)inite (E)lement (Li)nearized (C)ombustion (S)olver  |
# |  (()/(  (  (()/( (    )\   (()/(   |                                                         |
# |  /(_)) )\  /(_)))\  (((_)  /(_))   |  Licensed under the GNU GPLv3                           |
# |  (_)_)((_) (_)) ((_) )\___ (_))    |                                                         |
# |  | __|| __|| |   (_)((/ __|/ __|   |  (C) 2018-2025: The FELiCS Developers (www.felics.eu)   |
# |  | _| | _| | |__ | | | (__ \__ \   |  Visit          www.felics.eu                           |
# |  |_|  |___||____||_|  \___||___/   |  Contact        info@felics.eu                          |
# \___________________________________/ \_______________________________________________________/
#
"""Shared routines for the splitter-plate thickness study.

Every case directory contains a short ``solveBaseFlow.py`` that imports from
here, so that the workflow lives in one place. The routines mirror the ones of
the validated ``workDir/Re150`` case, generalised to a body that is a cylinder
with an optional rear splitter plate.
"""

# Standard libraries
import math
import time

# Third party libraries
import h5py
import numpy as np

# Local Libraries and methods
from FELiCS.Parameters.Config import Config
from FELiCS.IO.Writer import Writer
from FELiCS.SpaceDisc.FEMSpaces import FEMSpaces
from FELiCS.Fields.MeanFlowClass import MeanFlowClass
from FELiCS.Equation.EquationCollection import EquationCollectionClass
from FELiCS.Solvers.LinearSolver import LinearSolver
from FELiCS.Fields.Field import Field

RADIUS = 0.5
PLATE_TIP_X = 4.0

# Width of the zero-velocity band around the body in the analytical starting
# field. Must exceed a few spacings of the grid that field is defined on.
ZERO_BAND_WIDTH = 1.5


def distance_to_body(
        x,
        y,
        thicknessRatio,
        hasPlate,
):
    """Distance from a point to the body surface, zero inside the body.

    The body is the union of the cylinder disc and, when a plate is present,
    the rectangle occupied by the plate.

    Parameters
    ----------
    x, y : numpy.ndarray
        Coordinates of the points.
    thicknessRatio : float
        Plate thickness divided by the cylinder diameter.
    hasPlate : bool
        Whether a splitter plate is attached to the cylinder.

    Returns
    -------
    numpy.ndarray
        Distance to the body, clipped at zero inside it.
    """
    distance = np.maximum(np.hypot(x, y) - RADIUS, 0.0)
    if hasPlate:
        halfThickness = 0.5 * thicknessRatio
        joinX = math.sqrt(max(RADIUS**2 - halfThickness**2, 0.0))
        deltaX = np.maximum.reduce([joinX - x, np.zeros_like(x), x - PLATE_TIP_X])
        deltaY = np.maximum(np.abs(y) - halfThickness, 0.0)
        distance = np.minimum(distance, np.hypot(deltaX, deltaY))
    return distance


def create_initial_solution_as_fel_file(
        fileName,
        thicknessRatio,
        hasPlate,
):
    """Write a crude analytical starting field for the Newton solver.

    The free stream is unity far from the body and is smoothly blended to zero
    on the body surface, which gives the continuation loop a starting point that
    already satisfies the wall condition.

    Parameters
    ----------
    fileName : str
        Path of the .fel file to write.
    thicknessRatio : float
        Plate thickness divided by the cylinder diameter.
    hasPlate : bool
        Whether a splitter plate is attached to the cylinder.
    """
    xx = np.linspace(-101.0, 201.0, 800)
    yy = np.linspace(-26.0, 26.0, 400)
    X, Y = np.meshgrid(xx, yy, indexing='ij')
    x = X.flatten()
    y = Y.flatten()

    # The wall condition freezes the Newton update, so the wall value of the
    # base flow is the one this field interpolates to. This grid is far coarser
    # than the body, so the field has to be zero over a band around it that is
    # several grid spacings wide - a ramp that vanishes only on the surface
    # itself interpolates to a non-zero wall velocity.
    distance = distance_to_body(x, y, thicknessRatio, hasPlate)
    ux = np.where(
        distance <= ZERO_BAND_WIDTH,
        0.0,
        1.0 - np.exp(-((distance - ZERO_BAND_WIDTH)**2) / 0.1),
    )

    with h5py.File(fileName, 'w') as felFile:
        felFile.create_dataset('/MeanFlow/x', data=x)
        felFile.create_dataset('/MeanFlow/y', data=y)
        felFile.create_dataset('/MeanFlow/ux', data=ux)


def create_fel_file_from_h5(
        felFileName,
        h5FileName,
        meshFileName,
):
    """Repackage an exported base flow as a .fel file usable as FELiCS input.

    Parameters
    ----------
    felFileName : str
        Path of the .fel file to write.
    h5FileName : str
        Path of the exported base flow (ux, uy, p).
    meshFileName : str
        Path of the exported mesh, providing the point coordinates.
    """
    with h5py.File(h5FileName, 'r') as h5File:
        ux = h5File['ux'][()]
        uy = h5File['uy'][()]
        p = h5File['p'][()]
    with h5py.File(meshFileName, 'r') as meshFile:
        x = meshFile['/coordinates/x'][()]
        y = meshFile['/coordinates/y'][()]
    with h5py.File(felFileName, 'w') as felFile:
        felFile.create_dataset('/MeanFlow/x', data=x)
        felFile.create_dataset('/MeanFlow/y', data=y)
        felFile.create_dataset('/MeanFlow/ux', data=ux)
        felFile.create_dataset('/MeanFlow/uy', data=uy)
        felFile.create_dataset('/MeanFlow/p', data=p)


# Reynolds numbers the base flow is continued through before the target
# Reynolds number of the settings file is reached. The first entry is low
# enough that the problem is essentially Stokes flow, which is linear, so
# Newton converges there from any starting field. See the module docstring of
# the study README for why an undamped Newton started directly at Re = 50
# diverges once a splitter plate is attached.
DEFAULT_REYNOLDS_NUMBER_RAMP = [1, 5, 10, 20, 35, 50, 75, 100, 125]

# Smallest fraction of a Newton step that the line search will accept.
MINIMUM_RELAXATION = 1.0 / 64.0

# Fraction of the linear decrease a damped step has to achieve to be accepted.
ARMIJO_FACTOR = 1.0e-4


def calculate_base_flow(
        settingsFileName,
        reynoldsNumberRamp=None,
        targetResiduum=1.0e-11,
        maximumIterations=100,
):
    """Solve the steady base flow by damped Newton with Reynolds continuation.

    Two things are needed to reach the target Reynolds number from the crude
    analytical starting field. The Reynolds number is ramped up, so that every
    Newton solve starts from the converged solution of a nearby problem; and
    every Newton step is damped by a backtracking line search, so that a step
    computed outside the quadratic basin is shortened instead of throwing the
    iteration across the solution.

    Parameters
    ----------
    settingsFileName : str
        Path of the FELiCS settings file describing the case.
    reynoldsNumberRamp : list of float, optional
        Intermediate Reynolds numbers to pass through, defaulting to
        ``DEFAULT_REYNOLDS_NUMBER_RAMP``. The Reynolds number of the settings
        file is always appended as the final step.
    targetResiduum : float, optional
        Residuum below which a continuation step counts as converged.
    maximumIterations : int, optional
        Largest number of Newton iterations spent on one continuation step.

    Raises
    ------
    RuntimeError
        If a continuation step fails to converge.
    """
    param = Config()
    param.import_from_file(settingsFileName)

    mesh = param.get_mesh()
    femSpaces = FEMSpaces(param, mesh)
    writer = Writer(mesh, param.Export.ExportFolder)

    meanFlow = MeanFlowClass(param, femSpaces, mesh)
    meanFlow.import_data_from_file_and_export_to_h5(writer)

    equation = EquationCollectionClass(param, femSpaces, meanFlow, mesh)

    baseFlow = Field(femSpaces.VMixed, mesh, isStateVector=True)
    mapping_ux_b = baseFlow.space.sub(0).sub(0).collapse()[1]
    mapping_ux_m = meanFlow._fieldDict["u"].space.sub(0).collapse()[1]
    baseFlow.function.x.array[mapping_ux_b] = \
        meanFlow._fieldDict["u"].function.x.array[mapping_ux_m]

    def residuum_of(baseFlowArray):
        """Set the state to ``baseFlowArray`` and return its residuum vector."""
        baseFlow.set_coefficient_array(baseFlowArray)
        [velocity, pressure] = baseFlow.get_list_of_sub_fields()
        meanFlow._fieldDict['u'] = velocity
        meanFlow._fieldDict['p'] = pressure
        return equation.get_nonlinear_expression(meanFlow)

    targetReynoldsNumber = 1.0 / param.Case.MolVisc
    if reynoldsNumberRamp is None:
        reynoldsNumberRamp = DEFAULT_REYNOLDS_NUMBER_RAMP
    reynoldsNumberRamp = [
        reynoldsNumber for reynoldsNumber in reynoldsNumberRamp
        if reynoldsNumber < targetReynoldsNumber
    ] + [targetReynoldsNumber]

    start = time.time()
    for reynoldsNumber in reynoldsNumberRamp:
        # The viscosity field is what the equations actually see, so update it
        # in place rather than reloading the configuration.
        meanFlow._fieldDict['mulam'].set_coefficient_array(1.0 / reynoldsNumber)
        print("=============================================================")
        print("== Continuation step at Reynolds number: %4g " % reynoldsNumber)
        print("=============================================================")

        N = equation.get_nonlinear_expression(meanFlow)
        residuum = np.linalg.norm(N.getArray())
        iteration = 0
        while residuum > targetResiduum and iteration < maximumIterations:
            iteration += 1

            L = equation.get_linear_operator(meanFlow)
            newtonSummand_array = LinearSolver.solve_equation_system(L, N)
            L.destroy()
            N.destroy()

            currentBaseFlow_array = baseFlow.get_coefficient_array()
            relaxation = 1.0
            while True:
                N = residuum_of(
                    currentBaseFlow_array - relaxation * newtonSummand_array
                )
                trialResiduum = np.linalg.norm(N.getArray())
                isAcceptable = (
                    trialResiduum
                    < (1.0 - ARMIJO_FACTOR * relaxation) * residuum
                )
                if isAcceptable or relaxation <= MINIMUM_RELAXATION:
                    break
                N.destroy()
                relaxation *= 0.5

            residuum = trialResiduum
            print("-------------------------------------------------------------")
            print("-- Base flow iteration: " + str(iteration)
                  + "; Relaxation: %4g " % relaxation
                  + "; Residuum: %4g " % residuum)
            print("-------------------------------------------------------------")

            if not np.isfinite(residuum):
                raise RuntimeError(
                    "Base flow diverged at Reynolds number %g. Lower the first "
                    "entry of the Reynolds number ramp." % reynoldsNumber
                )

        if residuum > targetResiduum:
            raise RuntimeError(
                "Base flow did not converge at Reynolds number %g in %d "
                "iterations (residuum %g). Refine the Reynolds number ramp."
                % (reynoldsNumber, maximumIterations, residuum)
            )

    print('-- Solving the base flow problem took %4g s' % (time.time() - start))
    print('-- Residuum:  %12g' % residuum)

    baseFlow.export_to_h5(writer, "baseFlow")


def verify_wall_no_slip(
        h5FileName,
        meshFileName,
        thicknessRatio,
        hasPlate,
        tolerance=1.0e-10,
):
    """Check that the converged base flow really satisfies no slip on the body.

    The wall condition freezes the Newton update rather than imposing a value,
    so a starting field that does not vanish on the body leaves a converged but
    physically wrong base flow. This check turns that silent failure into an
    error.

    Parameters
    ----------
    h5FileName : str
        Path of the exported base flow.
    meshFileName : str
        Path of the exported mesh.
    thicknessRatio : float
        Plate thickness divided by the cylinder diameter.
    hasPlate : bool
        Whether a splitter plate is attached.
    tolerance : float, optional
        Largest velocity magnitude accepted on the body.

    Raises
    ------
    RuntimeError
        If the velocity on the body exceeds ``tolerance``.
    """
    with h5py.File(h5FileName, 'r') as h5File:
        ux = h5File['ux'][()]
        uy = h5File['uy'][()]
    with h5py.File(meshFileName, 'r') as meshFile:
        x = meshFile['/coordinates/x'][()]
        y = meshFile['/coordinates/y'][()]

    onBody = distance_to_body(x, y, thicknessRatio, hasPlate) < 1.0e-9
    if not onBody.any():
        raise RuntimeError('No mesh points found on the body surface.')
    largestVelocity = float(np.hypot(ux[onBody], uy[onBody]).max())
    if largestVelocity > tolerance:
        raise RuntimeError(
            'No-slip violated: |u| reaches %.3e on the body over %d points. '
            'The analytical starting field does not vanish there.'
            % (largestVelocity, int(onBody.sum()))
        )
    print('-- No slip verified on %d body points, max |u| = %.2e'
          % (int(onBody.sum()), largestVelocity))
