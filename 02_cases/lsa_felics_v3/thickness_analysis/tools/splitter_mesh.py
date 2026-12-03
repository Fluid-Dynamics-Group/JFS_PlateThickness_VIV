#!/usr/bin/env python3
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
"""Full-domain mesh generator for a cylinder with a rear splitter plate.

The geometry reproduces the OpenFOAM thickness study in non-dimensional form:
the cylinder diameter is the length scale (D = 1, centre at the origin) and a
rigid splitter plate of thickness ``thicknessRatio`` * D is attached to the rear
of the cylinder, reaching to ``PLATE_TIP_X``.

The whole domain is meshed, above and below the wake centreline. No symmetry
condition is used anywhere, so the base flow is free to become asymmetric and
the modal analysis sees the symmetric and the antisymmetric branches of the
spectrum at once, instead of only the antisymmetric one that a half domain can
carry.

The domain is built as three nested rectangles - a coarse outer box, a middle
box and a fine box - each one a hole in the next coarser one, with the body as
the hole in the fine box.

Physical groups written to the mesh file:

===  ==========  ===========================================================
Tag  Name        Location
===  ==========  ===========================================================
1    Inlet       x = MIN_X
2    Bottom      y = MIN_Y
3    Outlet      x = MAX_X
4    Top         y = MAX_Y
5    Wall        cylinder surface, plate surfaces and plate tip face
===  ==========  ===========================================================

Tag 2 used to be the symmetry plane of the half-domain variant; it is now the
lower far-field boundary and carries the same conditions as tag 4, so that the
tag numbering of the study is unchanged.

A plate of zero thickness has no interior to cut out of the mesh. It is built
instead as a line embedded in the fine surface, which forces mesh nodes onto the
plate so that the no-slip condition can be applied to them. Velocity is then
represented exactly, but pressure is continuous across the plate, so a
zero-thickness plate carries no pressure force.

Usage
-----
``python splitter_mesh.py <thicknessRatio> <outputFileName> [--no-plate]``
"""

# Standard libraries
import math
import sys

# Third party libraries
import gmsh

# Geometry of the domain
MIN_X = -100.0
MAX_X = 200.0
MIN_Y = -25.0
MAX_Y = 25.0

# Geometry of the body, in diameters, cylinder centred at the origin
RADIUS = 0.5
PLATE_TIP_X = 4.0

# Nested refinement regions
MID_MIN_X = -10.0
MID_MAX_X = 80.0
MID_MIN_Y = -12.0
MID_MAX_Y = 12.0
FINE_MIN_X = -2.0
FINE_MAX_X = 45.0
FINE_MIN_Y = -4.0
FINE_MAX_Y = 4.0

# Mesh sizes. The finest size resolves the boundary layer, which is of order
# D/sqrt(Re) = 0.082 at Re = 150.
DX_COARSE = 3.0
DX_MID = 1.0
DX_FINE = 0.15
DX_PLATE = 0.05
DX_FINEST = 0.02

# Wake refinement, as (xMin, xMax, halfHeight, elementSize) boxes applied as a
# background mesh-size field. The half-domain variant of this study got a
# refined wake for free, because the wake centreline was a boundary of the fine
# surface and the body prescribed a small size on it. In the full domain the
# body is an interior hole, so the size field relaxes back to DX_FINE a couple
# of diameters behind the plate and the wake has to be refined explicitly.
# The sizes reproduce the element sizes measured on the half-domain meshes.
WAKE_REFINEMENT_BOXES = [
    (FINE_MIN_X, 12.0, 2.0, 0.050),
    (12.0, 22.0, 2.0, 0.075),
    (22.0, FINE_MAX_X, 2.5, 0.115),
]

# Width of the ramp over which a wake box relaxes to the surrounding size.
WAKE_BOX_THICKNESS = 1.0

# Below this half thickness the plate is built as an embedded line rather than
# as a hole in the mesh.
THIN_PLATE_TOLERANCE = 1.0e-12


def _add_rectangle(geo, minX, maxX, minY, maxY, meshSize):
    """Add a rectangle traversed counter-clockwise and return its curve loop.

    Parameters
    ----------
    geo : module
        The gmsh built-in geometry kernel.
    minX, maxX, minY, maxY : float
        Corners of the rectangle.
    meshSize : float
        Target element size prescribed at the four corners.

    Returns
    -------
    tuple of (int, list of int)
        The curve loop tag and the four edge tags, in the order bottom, right,
        top, left.
    """
    pBottomLeft = geo.addPoint(minX, minY, 0.0, meshSize)
    pBottomRight = geo.addPoint(maxX, minY, 0.0, meshSize)
    pTopRight = geo.addPoint(maxX, maxY, 0.0, meshSize)
    pTopLeft = geo.addPoint(minX, maxY, 0.0, meshSize)

    edges = [
        geo.addLine(pBottomLeft, pBottomRight),
        geo.addLine(pBottomRight, pTopRight),
        geo.addLine(pTopRight, pTopLeft),
        geo.addLine(pTopLeft, pBottomLeft),
    ]
    return geo.addCurveLoop(edges), edges


def _add_body(geo, thicknessRatio, hasPlate):
    """Add the body contour and return the curves that make it up.

    The contour is traversed counter-clockwise, starting where the upper plate
    surface meets the cylinder, running over the nose and back along the lower
    plate surface, up the tip face and forward along the upper plate surface.

    Parameters
    ----------
    geo : module
        The gmsh built-in geometry kernel.
    thicknessRatio : float
        Plate thickness divided by the cylinder diameter.
    hasPlate : bool
        Whether a splitter plate is attached to the cylinder.

    Returns
    -------
    tuple of (list of int, list of int)
        The curves forming the closed body contour, and the curves of a
        zero-thickness plate that have to be embedded in the surface instead.
        Exactly one of the two is non-empty for the plate part of the body.
    """
    halfThickness = 0.5 * thicknessRatio
    plateIsThin = halfThickness < THIN_PLATE_TOLERANCE
    # Point where the flat plate surface meets the cylinder.
    joinX = math.sqrt(max(RADIUS**2 - halfThickness**2, 0.0))
    plateIsFlush = joinX < 1.0e-12

    pCentre = geo.addPoint(0.0, 0.0, 0.0, DX_FINEST)
    pNose = geo.addPoint(-RADIUS, 0.0, 0.0, DX_FINEST)
    pApexTop = geo.addPoint(0.0, RADIUS, 0.0, DX_FINEST)
    pApexBottom = geo.addPoint(0.0, -RADIUS, 0.0, DX_FINEST)

    if plateIsFlush:
        pJoinTop = pApexTop
        pJoinBottom = pApexBottom
    elif plateIsThin:
        # Both plate surfaces meet the cylinder at the same point, which has to
        # be a single mesh point for the embedded plate to start on the wall.
        pJoinTop = geo.addPoint(joinX, 0.0, 0.0, DX_FINEST)
        pJoinBottom = pJoinTop
    else:
        pJoinTop = geo.addPoint(joinX, halfThickness, 0.0, DX_FINEST)
        pJoinBottom = geo.addPoint(joinX, -halfThickness, 0.0, DX_FINEST)

    cylinderCurves = []
    if not plateIsFlush:
        cylinderCurves.append(geo.addCircleArc(pJoinTop, pCentre, pApexTop))
    cylinderCurves.append(geo.addCircleArc(pApexTop, pCentre, pNose))
    cylinderCurves.append(geo.addCircleArc(pNose, pCentre, pApexBottom))
    if not plateIsFlush:
        cylinderCurves.append(geo.addCircleArc(pApexBottom, pCentre, pJoinBottom))

    if not hasPlate or plateIsThin:
        # The contour closes on the cylinder itself; a zero-thickness plate is
        # handled separately as an embedded line.
        contourCurves = list(cylinderCurves)
    else:
        plateMidX = 0.5 * (joinX + PLATE_TIP_X)
        pPlateMidBottom = geo.addPoint(plateMidX, -halfThickness, 0.0, DX_PLATE)
        pPlateMidTop = geo.addPoint(plateMidX, halfThickness, 0.0, DX_PLATE)
        pTipBottom = geo.addPoint(PLATE_TIP_X, -halfThickness, 0.0, DX_FINEST)
        pTipTop = geo.addPoint(PLATE_TIP_X, halfThickness, 0.0, DX_FINEST)
        contourCurves = cylinderCurves + [
            geo.addLine(pJoinBottom, pPlateMidBottom),
            geo.addLine(pPlateMidBottom, pTipBottom),
            geo.addLine(pTipBottom, pTipTop),
            geo.addLine(pTipTop, pPlateMidTop),
            geo.addLine(pPlateMidTop, pJoinTop),
        ]

    embeddedCurves = []
    if hasPlate and plateIsThin:
        plateMidX = 0.5 * (joinX + PLATE_TIP_X)
        pPlateMid = geo.addPoint(plateMidX, 0.0, 0.0, DX_PLATE)
        pTip = geo.addPoint(PLATE_TIP_X, 0.0, 0.0, DX_FINEST)
        embeddedCurves = [
            geo.addLine(pJoinTop, pPlateMid),
            geo.addLine(pPlateMid, pTip),
        ]

    return contourCurves, embeddedCurves


def _add_wake_refinement():
    """Set a background mesh-size field that refines the wake.

    The field is the minimum over the boxes of ``WAKE_REFINEMENT_BOXES``. Gmsh
    takes the minimum of the background field and the sizes prescribed at the
    geometry points, so this field can only refine the mesh, never coarsen it.

    Returns
    -------
    int
        Tag of the field that was set as the background field.
    """
    field = gmsh.model.mesh.field
    boxTags = []
    for minX, maxX, halfHeight, elementSize in WAKE_REFINEMENT_BOXES:
        tag = field.add("Box")
        field.setNumber(tag, "VIn", elementSize)
        field.setNumber(tag, "VOut", DX_COARSE)
        field.setNumber(tag, "XMin", minX)
        field.setNumber(tag, "XMax", maxX)
        field.setNumber(tag, "YMin", -halfHeight)
        field.setNumber(tag, "YMax", halfHeight)
        field.setNumber(tag, "Thickness", WAKE_BOX_THICKNESS)
        boxTags.append(tag)

    minimumTag = field.add("Min")
    field.setNumbers(minimumTag, "FieldsList", boxTags)
    field.setAsBackgroundMesh(minimumTag)
    return minimumTag


def build_mesh(
        thicknessRatio,
        outputFileName,
        hasPlate=True,
):
    """Generate the mesh for one plate thickness and write it to a file.

    Parameters
    ----------
    thicknessRatio : float
        Plate thickness divided by the cylinder diameter, in [0, 1]. A value of
        1 makes the plate flush with the cylinder, so that the body becomes a
        semicircular nose followed by a rectangular afterbody. A value of 0
        gives a plate of zero thickness, built as a line embedded in the mesh.
    outputFileName : str
        Path of the Gmsh file to write (format msh2, ASCII).
    hasPlate : bool, optional
        If False, no plate is attached and the body is the bare cylinder.

    Returns
    -------
    int
        Number of nodes in the generated mesh.
    """
    if not 0.0 <= thicknessRatio <= 1.0:
        raise ValueError(
            "thicknessRatio must lie in [0, 1], got %g" % thicknessRatio
        )

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)

    geo = gmsh.model.geo

    outerLoop, outerEdges = _add_rectangle(
        geo,
        MIN_X,
        MAX_X,
        MIN_Y,
        MAX_Y,
        DX_COARSE,
    )
    midLoop, _ = _add_rectangle(
        geo,
        MID_MIN_X,
        MID_MAX_X,
        MID_MIN_Y,
        MID_MAX_Y,
        DX_MID,
    )
    fineLoop, _ = _add_rectangle(
        geo,
        FINE_MIN_X,
        FINE_MAX_X,
        FINE_MIN_Y,
        FINE_MAX_Y,
        DX_FINE,
    )
    bodyCurves, embeddedCurves = _add_body(geo, thicknessRatio, hasPlate)
    bodyLoop = geo.addCurveLoop(bodyCurves)

    outerSurface = geo.addPlaneSurface([outerLoop, midLoop])
    midSurface = geo.addPlaneSurface([midLoop, fineLoop])
    fineSurface = geo.addPlaneSurface([fineLoop, bodyLoop])

    geo.synchronize()

    if embeddedCurves:
        gmsh.model.mesh.embed(1, embeddedCurves, 2, fineSurface)

    _add_wake_refinement()

    bottomEdge, rightEdge, topEdge, leftEdge = outerEdges
    gmsh.model.addPhysicalGroup(1, [leftEdge], 1, "Inlet")
    gmsh.model.addPhysicalGroup(1, [bottomEdge], 2, "Bottom")
    gmsh.model.addPhysicalGroup(1, [rightEdge], 3, "Outlet")
    gmsh.model.addPhysicalGroup(1, [topEdge], 4, "Top")
    gmsh.model.addPhysicalGroup(1, bodyCurves + embeddedCurves, 5, "Wall")
    gmsh.model.addPhysicalGroup(
        2,
        [outerSurface, midSurface, fineSurface],
        6,
        "all",
    )

    gmsh.model.mesh.generate(2)

    gmsh.option.setNumber("Mesh.MshFileVersion", 2.0)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.write(outputFileName)

    numberNodes = len(gmsh.model.mesh.getNodes()[0])
    gmsh.finalize()
    return numberNodes


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        raise SystemExit(
            "usage: python splitter_mesh.py <thicknessRatio> <outputFileName>"
            " [--no-plate]"
        )
    ratio = float(sys.argv[1])
    fileName = sys.argv[2]
    withPlate = "--no-plate" not in sys.argv[3:]
    nodes = build_mesh(ratio, fileName, hasPlate=withPlate)
    print(
        "t/D = %.3f%s -> %s (%d nodes)"
        % (ratio, "" if withPlate else " (no plate)", fileName, nodes)
    )
