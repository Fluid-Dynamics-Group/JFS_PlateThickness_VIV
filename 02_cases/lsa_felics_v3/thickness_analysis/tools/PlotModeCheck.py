#!/usr/bin/env python3
"""Draw a two-case check figure of the first and the second mode.

The twelve-panel figures of ``PlotModeFields.py`` share one colour bar whose
range is derived from the panels themselves, which makes it hard to tell by eye
whether the range is right. This script draws one field for two cases only -
``t0.1D`` and ``t0.4D`` - for both mode ranks at once, in a single image of two
rows by two columns, with a colour range fixed on the command line rather than
derived from the data.

Scaling
-------
The default is the same convention as the ParaView reference figures: the raw
field as it is written by the solver, with no per-case rescaling, under a colour
range hard-set on the command line. The sampling step applies a unit-modulus
phase factor and nothing else, so the cached values are on exactly the scale
ParaView reads out of the mode file, and the panels are directly comparable to
each other and to those figures. Comparing raw amplitudes across cases assumes
the solver hands back its eigenvectors under a consistent normalisation; that
assumption is what makes a weakly responding case read as nearly blank rather
than being rescaled back up to the strength of the others.

``--scaling unit-norm`` restores the older convention, in which each panel is
divided by the L2 norm of its complex velocity over the sampled window. That
answers a different question - it compares mode *shape* at matched energy - and
by construction it cannot show a case as weaker than another.

Usage
-----
The drawing needs ``pytecplot``, which only loads through the Tecplot
environment wrapper, and an X display::

    DISPLAY=:1 /home/iman/360ex_2021r2/bin/tec360-env -- \\
        /home/iman/tecplot_env/bin/python PlotModeCheck.py

Methods
-------
draw_check_figure
    Draw and export the four-panel check figure.
main
    Read the caches of both mode ranks and draw the figure.
"""

# Standard libraries
import argparse
import os

# Third party libraries
import numpy as np
import tecplot
from tecplot.constant import (
    AxisMode,
    Color,
    ColorMapDistribution,
    ContourType,
    CoordSys,
    ExportRegion,
    NumberFormat,
    PlotType,
    SurfacesToPlot,
    TextBox,
)

# Local Libraries and methods
from study_cases import (
    COLUMN_GAP,
    FIGURE_CASES,
    FIGURE_DIRECTORY,
    ROW_GAP,
    X_LIMITS,
    Y_LIMITS,
    body_outline,
    cache_file,
)

# The two cases of the check, in the order they are drawn from left to right.
CHECK_CASES = ('t0.1D', 't0.4D')

# The mode ranks of the check, in the order they are drawn from top to bottom.
CHECK_MODES = (1, 2)

# The fields that can be drawn: the cache key of each, and the header written
# above the colour bar, in Tecplot text markup. ``velocityX`` is the ``ux_real``
# of the ParaView reference figures.
FIELD_LABELS = {
    'velocityX': 'Re(u<sub>x</sub>)',
    'velocityY': 'Re(u<sub>y</sub>)',
    'vorticity': 'Re(<greek>w</greek><sub>z</sub>)',
}

# Number of contour levels across the full range, and the exported width in
# pixels. The height follows from the aspect ratio of the tiled layout.
NUMBER_LEVELS = 41
EXPORT_WIDTH = 3600

# Width of the drawing frame in inches, and the share of its height reserved
# below the panels for the colour bar.
FRAME_WIDTH = 12.0
COLOUR_BAR_FRACTION = 0.16

# Blank margin left around the tiled panels, in the units of the plotted window.
EDGE_MARGIN = 1.0


def _panel_offset(row, column):
    """Return the offset that places one panel of the two-by-two layout.

    Parameters
    ----------
    row, column : int
        Row and column of the panel, counted from the top left.

    Returns
    -------
    tuple of (float, float)
        Offset to add to the ``x`` and ``y`` coordinates of the panel.
    """
    panelWidth = X_LIMITS[1] - X_LIMITS[0]
    panelHeight = Y_LIMITS[1] - Y_LIMITS[0]

    return (
        column * (panelWidth + COLUMN_GAP),
        -row * (panelHeight + ROW_GAP),
    )


def _panels(caches, fieldName, scaling):
    """Return the drawn field of every panel, on the requested scale.

    Parameters
    ----------
    caches : dict
        Sampling cache of each mode rank, keyed by that rank.
    fieldName : str
        Key of the drawn field, one of :data:`FIELD_LABELS`.
    scaling : str
        ``raw`` to draw the field as the solver wrote it, ``unit-norm`` to
        divide each panel by the L2 norm of its complex velocity over the
        sampled window.

    Returns
    -------
    list
        One ``(modeRank, caseName, values, row, column)`` entry per panel.
    """
    panels = []
    for row, modeRank in enumerate(CHECK_MODES):
        cache = caches[modeRank]
        solvedCases = set(str(name) for name in cache['cases'])

        for column, caseName in enumerate(CHECK_CASES):
            if caseName not in solvedCases:
                raise RuntimeError(
                    '%s is not in the cache of mode %d' % (caseName, modeRank)
                )

            field = cache['%s_%s' % (caseName, fieldName)]

            # The body interior is nan; it is flooded with zero, which the
            # diverging colour map renders white anyway, and is covered by the
            # filled body outline drawn on top.
            values = np.where(np.isfinite(field), field.real, 0.0)

            if scaling == 'unit-norm':
                velocityX = cache['%s_velocityX' % caseName]
                velocityY = cache['%s_velocityY' % caseName]
                insideFlow = np.isfinite(velocityX) & np.isfinite(velocityY)
                values = values / np.sqrt(np.sum(
                    np.abs(velocityX[insideFlow])**2
                    + np.abs(velocityY[insideFlow])**2
                ))

            print('mode %d  %-8s %s peak %.4g'
                  % (modeRank, caseName, scaling, np.max(np.abs(values))))
            panels.append((modeRank, caseName, values, row, column))

    return panels


def _build_dataset(frame, panels, gridXAxis, gridYAxis):
    """Load the panels into one dataset, each translated to its own tile.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame that receives the dataset.
    panels : list
        ``(modeRank, caseName, values, row, column)`` entries.
    gridXAxis, gridYAxis : ndarray of float
        Sampling axes of the shared grid.

    Returns
    -------
    tecplot.data.Dataset
        The dataset holding one ordered zone per panel.
    """
    dataset = frame.create_dataset('modes', ['x', 'y', 'field'])
    gridX, gridY = np.meshgrid(gridXAxis, gridYAxis)

    for modeRank, caseName, values, row, column in panels:
        offsetX, offsetY = _panel_offset(row, column)
        zone = dataset.add_ordered_zone(
            'mode%d_%s' % (modeRank, caseName),
            (gridXAxis.size, gridYAxis.size),
        )
        zone.values('x')[:] = (gridX + offsetX).ravel()
        zone.values('y')[:] = (gridY + offsetY).ravel()
        zone.values('field')[:] = values.ravel()

    return dataset


def _draw_decorations(frame, panels):
    """Draw the panel borders, the bodies and the panel labels.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame to draw into.
    panels : list
        ``(modeRank, caseName, values, row, column)`` entries.
    """
    geometryOfCase = {
        caseName: (label, thickness, hasPlate)
        for label, caseName, thickness, hasPlate in FIGURE_CASES
    }

    corners = [
        (X_LIMITS[0], Y_LIMITS[0]),
        (X_LIMITS[1], Y_LIMITS[0]),
        (X_LIMITS[1], Y_LIMITS[1]),
        (X_LIMITS[0], Y_LIMITS[1]),
        (X_LIMITS[0], Y_LIMITS[0]),
    ]

    for modeRank, caseName, values, row, column in panels:
        label, thickness, hasPlate = geometryOfCase[caseName]
        offsetX, offsetY = _panel_offset(row, column)

        border = frame.add_polyline(
            [(x + offsetX, y + offsetY) for x, y in corners],
            coord_sys=CoordSys.Grid,
        )
        border.color = Color.Black
        border.line_thickness = 0.15

        outlineX, outlineY = body_outline(thickness, hasPlate)
        body = frame.add_polyline(
            [
                (x + offsetX, y + offsetY)
                for x, y in zip(outlineX, outlineY)
            ],
            coord_sys=CoordSys.Grid,
        )
        body.color = Color.Black
        body.line_thickness = 0.25
        body.fill_color = Color.White

        text = frame.add_text(
            'mode %d,  t/D = %s' % (modeRank, label),
            position=(X_LIMITS[0] + 0.6 + offsetX, Y_LIMITS[1] - 1.0 + offsetY),
            coord_sys=CoordSys.Grid,
        )
        text.box.type = TextBox.Filled
        text.box.fill_color = Color.White
        text.box.color = Color.White
        text.color = Color.Black
        text.font.size = 3.4


def draw_check_figure(caches, fieldName, scaling, halfRange, outputStem):
    """Draw and export the four-panel check figure.

    Parameters
    ----------
    caches : dict
        Sampling cache of each mode rank, keyed by that rank.
    fieldName : str
        Key of the drawn field, one of :data:`FIELD_LABELS`.
    scaling : str
        ``raw`` or ``unit-norm``, as in :func:`_panels`.
    halfRange : float
        Half-width of the shared colour range, in the units of the drawn field.
    outputStem : str
        Path of the exported files, without an extension.
    """
    panels = _panels(caches, fieldName, scaling)

    tecplot.new_layout()
    frame = tecplot.active_frame()
    _build_dataset(
        frame,
        panels,
        caches[CHECK_MODES[0]]['gridXAxis'],
        caches[CHECK_MODES[0]]['gridYAxis'],
    )

    frame.plot_type = PlotType.Cartesian2D
    plot = frame.plot()
    plot.show_contour = True
    plot.show_edge = False

    for fieldmap in plot.fieldmaps():
        fieldmap.contour.contour_type = ContourType.Flood
        fieldmap.surfaces.surfaces_to_plot = SurfacesToPlot.None_
        fieldmap.show = True

    contour = plot.contour(0)
    contour.variable = frame.dataset.variable('field')
    contour.colormap_name = 'Diverging - Blue/Red'
    contour.colormap_filter.distribution = ColorMapDistribution.Continuous
    contour.colormap_filter.continuous_min = -halfRange
    contour.colormap_filter.continuous_max = halfRange
    contour.levels.reset_levels(
        np.linspace(-halfRange, halfRange, NUMBER_LEVELS)
    )
    contour.labels.step = NUMBER_LEVELS // 4

    legend = contour.legend
    legend.show = True
    legend.vertical = False
    legend.auto_resize = False
    legend.overlay_bar_grid = False
    legend.box.box_type = TextBox.None_
    legend.header.show = True
    legend.header.use_custom_text = True
    legend.header.custom_text = FIELD_LABELS[fieldName]
    legend.header.font.size = 2.6
    legend.number_font.size = 2.2
    legend.label_format.format_type = NumberFormat.FixedFloat
    legend.label_format.precision = 4
    legend.label_step = (NUMBER_LEVELS - 1) // 4
    legend.position = (50.0, 10.5)

    _draw_decorations(frame, panels)

    panelWidth = X_LIMITS[1] - X_LIMITS[0]
    panelHeight = Y_LIMITS[1] - Y_LIMITS[0]
    numberColumns = len(CHECK_CASES)
    numberRows = len(CHECK_MODES)
    totalWidth = numberColumns * panelWidth + (numberColumns - 1) * COLUMN_GAP
    totalHeight = numberRows * panelHeight + (numberRows - 1) * ROW_GAP
    totalWidth += 2.0 * EDGE_MARGIN
    totalHeight += 2.0 * EDGE_MARGIN

    # The panels are kept undistorted by matching the shape of the drawing area
    # to the shape of the tiled data rather than by asking Tecplot to preserve
    # the aspect ratio: the axes then fill the viewport exactly and no margin is
    # left anywhere. The strip below the viewport carries the colour bar.
    frame.background_color = Color.White
    frame.show_border = False
    frame.position = (0.0, 0.0)
    frame.width = FRAME_WIDTH
    frame.height = FRAME_WIDTH * totalHeight \
        / (totalWidth * (1.0 - COLOUR_BAR_FRACTION))

    axes = plot.axes
    axes.axis_mode = AxisMode.Independent
    axes.preserve_scale = False
    axes.viewport.left = 0.0
    axes.viewport.right = 100.0
    axes.viewport.bottom = 100.0 * COLOUR_BAR_FRACTION
    axes.viewport.top = 100.0
    axes.x_axis.show = False
    axes.y_axis.show = False
    axes.x_axis.min = X_LIMITS[0] - EDGE_MARGIN
    axes.x_axis.max = X_LIMITS[0] + totalWidth - EDGE_MARGIN
    axes.y_axis.min = Y_LIMITS[1] - totalHeight + EDGE_MARGIN
    axes.y_axis.max = Y_LIMITS[1] + EDGE_MARGIN

    os.makedirs(os.path.dirname(outputStem), exist_ok=True)
    tecplot.export.save_png(
        outputStem + '.png',
        width=EXPORT_WIDTH,
        region=ExportRegion.CurrentFrame,
        supersample=3,
    )
    tecplot.save_layout(outputStem + '.lpk', include_data=True)
    print('range +/- %.4g  ->  %s.png' % (halfRange, outputStem))


def main():
    """Read the caches of both mode ranks and draw the figure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--variable',
        choices=sorted(FIELD_LABELS),
        default='velocityX',
        help='field to draw, default velocityX - the ux_real of ParaView',
    )
    parser.add_argument(
        '--scaling',
        choices=('raw', 'unit-norm'),
        default='raw',
        help='scale of the drawn field, default raw - no per-case rescaling',
    )
    parser.add_argument(
        '--half-range',
        type=float,
        default=0.002,
        help='half-width of the shared colour range, default 0.002',
    )
    parser.add_argument(
        '--output',
        default=None,
        help='path of the exported files, without an extension',
    )
    arguments = parser.parse_args()

    outputStem = arguments.output
    if outputStem is None:
        outputStem = os.path.join(
            FIGURE_DIRECTORY,
            'mode_check_%s_%s' % (arguments.variable, arguments.scaling),
        )

    caches = {}
    for modeRank in CHECK_MODES:
        with np.load(cache_file(modeRank)) as archive:
            caches[modeRank] = {
                name: archive[name] for name in archive.files
            }

    draw_check_figure(
        caches,
        arguments.variable,
        arguments.scaling,
        arguments.half_range,
        outputStem,
    )


if __name__ == '__main__':
    main()
