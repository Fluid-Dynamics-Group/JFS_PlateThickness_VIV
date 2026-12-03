#!/usr/bin/env python3
"""Case table, plotting window and body geometry shared by the figure scripts.

The mode figures are produced in two steps that run under different Python
interpreters - the sampling step needs ``h5py`` from the ``felics`` environment,
the drawing step needs ``pytecplot`` from ``tecplot_env`` - so the constants they
have to agree on live here, in a module that imports nothing outside the
standard library.

Methods
-------
body_outline
    Return the outline of the cylinder and plate of one case.
cache_file
    Return the path of the sampling cache of one mode rank.
panel_offset
    Return the position of one panel of the twelve-panel layout.
"""

# Standard libraries
import math
import os

TOOLS_DIRECTORY = os.path.dirname(os.path.abspath(__file__))
STUDY_DIRECTORY = os.path.dirname(TOOLS_DIRECTORY)
FIGURE_DIRECTORY = os.path.join(STUDY_DIRECTORY, 'figures')
CACHE_FILE = os.path.join(FIGURE_DIRECTORY, 'mode1_grid_cache.npz')

# Panel label, case directory, plate thickness over D, plate attached.
# The twelve cases of the figure, ordered by thickness. ``cylinder`` carries no
# plate at all, ``thin`` a plate of zero meshed thickness.
FIGURE_CASES = [
    ('no plate', 'cylinder', 0.000, False),
    ('thin',     'thin',     0.000, True),
    ('0.1',      't0.1D',    0.100, True),
    ('0.2',      't0.2D',    0.200, True),
    ('0.3',      't0.3D',    0.300, True),
    ('0.4',      't0.4D',    0.400, True),
    ('0.5',      't0.5D',    0.500, True),
    ('0.6',      't0.6D',    0.600, True),
    ('0.7',      't0.7D',    0.700, True),
    ('0.775',    't0.775D',  0.775, True),
    ('0.8',      't0.8D',    0.800, True),
    ('1.0',      'full_D',   1.000, True),
]

# The sampled window, in diameters, and the sampling step. The window frames the
# near and middle wake, as the reference figures of Navrose and Mittal (JFM
# 2016) and of the DNS paper do. It deliberately stops well short of the far
# field: the mode of the damped cases keeps growing downstream, so a window that
# reached to x = 45 would let the far-field tail set the normalisation and leave
# the region next to the body - the part being compared between cases - almost
# blank.
X_LIMITS = (-2.0, 25.0)
Y_LIMITS = (-3.0, 3.0)
GRID_STEP = 0.03

# Geometry of the body, matching splitter_mesh.py.
RADIUS = 0.5
PLATE_TIP_X = 4.0

# Layout of the twelve panels and the gaps between them, in the same units as
# the plotted window, so that every panel is drawn at exactly the same scale.
NUMBER_COLUMNS = 3
NUMBER_ROWS = 4
COLUMN_GAP = 2.0
ROW_GAP = 1.4


def cache_file(modeRank=1):
    """Return the path of the sampling cache of one mode rank.

    Parameters
    ----------
    modeRank : int, optional
        One for the least damped mode of every case, two for the next one, and
        so on.

    Returns
    -------
    str
        Path of the ``.npz`` cache belonging to that rank.
    """
    return os.path.join(FIGURE_DIRECTORY, 'mode%d_grid_cache.npz' % modeRank)


def body_outline(thicknessRatio, hasPlate, pointsOnArc=361):
    """Return the closed outline of the cylinder and its plate.

    The outline is built analytically from the same constants the mesh
    generator uses, rather than traced from the mesh, so that it is identical
    in every panel and independent of the element sizes of the case.

    Parameters
    ----------
    thicknessRatio : float
        Plate thickness over cylinder diameter.
    hasPlate : bool
        Whether a plate is attached at all.
    pointsOnArc : int, optional
        Number of points used to draw the full circle; the arc actually drawn
        uses a proportional share of them.

    Returns
    -------
    tuple of (list of float, list of float)
        The ``x`` and ``y`` coordinates of the closed outline.
    """
    halfThickness = 0.5 * thicknessRatio

    if not hasPlate:
        angles = [
            2.0 * math.pi * index / (pointsOnArc - 1)
            for index in range(pointsOnArc)
        ]
        return (
            [RADIUS * math.cos(angle) for angle in angles],
            [RADIUS * math.sin(angle) for angle in angles],
        )

    joinX = math.sqrt(max(RADIUS**2 - halfThickness**2, 0.0))
    joinAngle = math.atan2(halfThickness, joinX)

    # Along the top of the plate to the tip, down the tip, back along the
    # bottom, then the exposed arc of the cylinder from the lower join round
    # the nose to the upper one.
    outlineX = [joinX, PLATE_TIP_X, PLATE_TIP_X, joinX]
    outlineY = [halfThickness, halfThickness, -halfThickness, -halfThickness]

    sweep = 2.0 * math.pi - 2.0 * joinAngle
    numberArcPoints = max(int(round(pointsOnArc * sweep / (2.0 * math.pi))), 2)
    for index in range(numberArcPoints + 1):
        angle = -joinAngle - sweep * index / numberArcPoints
        outlineX.append(RADIUS * math.cos(angle))
        outlineY.append(RADIUS * math.sin(angle))

    return outlineX, outlineY


def panel_offset(panelIndex):
    """Return the offset that places one panel in the twelve-panel layout.

    The panels are tiled inside a single set of axes by translating the sampled
    grid, which keeps every panel at the same scale by construction - no two
    panels can end up with differently sized bodies.

    The cases are laid out column by column rather than row by row, so that the
    thickness increases down each column - the first column carries the
    cylinder, the thin plate and the two thinnest plates, and so on.

    Parameters
    ----------
    panelIndex : int
        Index of the case in :data:`FIGURE_CASES`.

    Returns
    -------
    tuple of (float, float)
        Offset to add to the ``x`` and ``y`` coordinates of the panel.
    """
    column = panelIndex // NUMBER_ROWS
    row = panelIndex % NUMBER_ROWS

    panelWidth = X_LIMITS[1] - X_LIMITS[0]
    panelHeight = Y_LIMITS[1] - Y_LIMITS[0]

    return (
        column * (panelWidth + COLUMN_GAP),
        -row * (panelHeight + ROW_GAP),
    )
