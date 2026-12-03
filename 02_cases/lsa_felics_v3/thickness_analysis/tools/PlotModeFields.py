#!/usr/bin/env python3
"""Draw one global mode of every thickness case as a twelve-panel figure.

One figure is produced per field - the real part of the vorticity, of the
streamwise velocity and of the transverse velocity - each holding the twelve
cases of the study in four rows of three columns, ordered by plate thickness
down each column in turn.

Which mode is drawn follows the ``--mode`` rank, counted from the least damped
eigenvalue of each case down, and is read from the cache of that rank written
by ``mode_field_extraction.py``. The exported files are named after it, so the
first and the second mode sit side by side in the figure directory.

The panels are tiled inside a single set of axes by translating the sampled
grid of each case, rather than by giving each case its own frame. The cylinder
and the plate are therefore drawn at exactly the same size and position in
every panel, which is what makes the panels comparable at a glance, and the
whole figure shares one contour level set and one colour bar.

Scaling
-------
The default is the same convention as the ParaView reference figures: the raw
field as the solver wrote it, under a colour range hard-set on the command
line. The sampling step applies a unit-modulus phase factor and nothing else,
so the panels carry the amplitudes the solver produced and are comparable both
to each other and to those figures. A strongly damped case then reads as nearly
blank, which is the point - that is the amplitude it actually carries in the
plotted window.

Two normalised conventions are kept beside it, and both compare mode *shape* at
matched energy rather than amplitude - by construction neither can show one
case as weaker than another. ``--scaling unit-norm`` divides each mode by the
L2 norm of its complex velocity over the plotted window, so that every panel
carries unit velocity norm; the peak of the real part of the vorticity is then
about 0.02 to 0.03, and a range of +/- 0.002 saturates the strong lobes while
resolving the weak ones. ``--scaling rms-norm`` divides instead by the
root-mean-square of the velocity magnitude - the same thing up to the fixed
square root of the number of sampled points - and, unless a range is given,
derives one from a fraction of the median panel peak.

Usage
-----
The drawing needs ``pytecplot``, which only loads through the Tecplot
environment wrapper::

    /home/iman/360ex_2021r2/bin/tec360-env -- \\
        /home/iman/tecplot_env/bin/python PlotModeFields.py

Methods
-------
draw_field
    Draw and export the twelve-panel figure of one field.
main
    Draw every field named on the command line.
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
    Units,
)

# Local Libraries and methods
from study_cases import (
    COLUMN_GAP,
    FIGURE_CASES,
    FIGURE_DIRECTORY,
    NUMBER_COLUMNS,
    NUMBER_ROWS,
    ROW_GAP,
    X_LIMITS,
    Y_LIMITS,
    body_outline,
    cache_file,
    panel_offset,
)

# Field name in the cache, name used in the file, and label for the colour bar.
FIELDS = {
    'vorticity': ('vorticity', 'Re(<greek>w</greek><sub>z</sub>)'),
    'velocityX': ('velocity_x', 'Re(u<sub>x</sub>)'),
    'velocityY': ('velocity_y', 'Re(u<sub>y</sub>)'),
}

# Fraction of the median panel peak at which the shared colour range is
# clipped. The mode amplitude grows by more than an order of magnitude between
# the near wake and the far wake, so a range that resolves the far-field lobes
# leaves nothing visible next to the body. Clipping hard saturates the far
# field - as the reference figures of Navrose and Mittal (JFM 2016) do - and
# brings out the structure at the body, which is the part being compared.
CLIP_FRACTION = 0.25

# Number of contour levels across the full range, and the exported width in
# pixels. The height follows from the aspect ratio of the tiled layout.
NUMBER_LEVELS = 41
EXPORT_WIDTH = 4200

# Every piece of text in the figure - the colour bar header, the colour bar
# numbers and the panel labels - is drawn at this one size, upright and not
# bold, so that no label is emphasised over another. The size counts as a
# percentage of the frame height, which is what the legend fonts use by
# default; panel text defaults to points instead, so its units are set over
# explicitly wherever it is drawn.
FONT_SIZE = 2.6

# Width of the drawing frame in inches, and the share of its height reserved
# below the panels for the colour bar.
FRAME_WIDTH = 12.0
COLOUR_BAR_FRACTION = 0.15

# Blank margin left around the tiled panels, in the units of the plotted window.
EDGE_MARGIN = 1.0


def _panels(cache, fieldName, scaling, halfRange):
    """Return the real part of one field for every solved case.

    Parameters
    ----------
    cache : dict
        Arrays read from the sampling cache.
    fieldName : str
        Name of the field in the cache, one of the keys of :data:`FIELDS`.
    scaling : str
        ``raw`` to draw the field as the solver wrote it, ``unit-norm`` to
        divide each mode by the L2 norm of its complex velocity over the
        plotted window, ``rms-norm`` to divide instead by the root-mean-square
        of that velocity magnitude.
    halfRange : float or None
        Half-width of the shared colour range. Required for every convention
        but ``rms-norm``, under which it may be None and is then derived from
        the median panel peak.

    Returns
    -------
    tuple of (list, float)
        One ``(label, caseName, values, panelIndex)`` entry per solved case,
        where ``panelIndex`` is the tile the case occupies, and the shared
        half-range of the contour levels.
    """
    solvedCases = set(str(name) for name in cache['cases'])

    panels = []
    peaks = []
    for panelIndex, (label, caseName, thickness, hasPlate) \
            in enumerate(FIGURE_CASES):
        if caseName not in solvedCases:
            print('%-10s not in the cache, panel left empty' % caseName)
            continue

        field = cache['%s_%s' % (caseName, fieldName)]

        # The body interior is nan; it is flooded with zero, which the
        # diverging colour map renders white anyway, and is covered by the
        # filled body outline drawn on top.
        values = np.where(np.isfinite(field), field.real, 0.0)

        if scaling in ('unit-norm', 'rms-norm'):
            velocityX = cache['%s_velocityX' % caseName]
            velocityY = cache['%s_velocityY' % caseName]

            # The body interior is nan and is left out of the norm.
            insideFlow = np.isfinite(velocityX) & np.isfinite(velocityY)
            squares = (
                np.abs(velocityX[insideFlow])**2
                + np.abs(velocityY[insideFlow])**2
            )
            reduce = np.sum if scaling == 'unit-norm' else np.mean
            values = values / np.sqrt(reduce(squares))

        panels.append((label, caseName, values, panelIndex))
        peaks.append(np.max(np.abs(values)))
        print('%-10s %s peak %.4g' % (caseName, scaling, peaks[-1]))

    if not panels:
        raise RuntimeError('the cache holds no solved case')

    if halfRange is None:
        if scaling != 'rms-norm':
            raise RuntimeError(
                '%s scaling needs an explicit --half-range' % scaling
            )
        halfRange = CLIP_FRACTION * float(np.median(peaks))

    return panels, halfRange


def _build_dataset(frame, panels, gridXAxis, gridYAxis):
    """Load the panels into one dataset, each translated to its own tile.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame that receives the dataset.
    panels : list
        ``(label, caseName, values, panelIndex)`` entries returned by
        :func:`_panels`.
    gridXAxis, gridYAxis : ndarray of float
        Sampling axes of the shared grid.

    Returns
    -------
    tecplot.data.Dataset
        The dataset holding one ordered zone per panel.
    """
    dataset = frame.create_dataset('modes', ['x', 'y', 'field'])
    gridX, gridY = np.meshgrid(gridXAxis, gridYAxis)

    for label, caseName, values, panelIndex in panels:
        offsetX, offsetY = panel_offset(panelIndex)
        zone = dataset.add_ordered_zone(
            caseName, (gridXAxis.size, gridYAxis.size),
        )
        zone.values('x')[:] = (gridX + offsetX).ravel()
        zone.values('y')[:] = (gridY + offsetY).ravel()
        zone.values('field')[:] = values.ravel()

    return dataset


def _draw_bodies(frame, panels):
    """Draw every body as a white polygon with a black edge, on top of the flood.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame to draw into.
    panels : list
        ``(label, caseName, values, panelIndex)`` entries.
    """
    thicknessOfCase = {
        caseName: (thickness, hasPlate)
        for label, caseName, thickness, hasPlate in FIGURE_CASES
    }

    for label, caseName, values, panelIndex in panels:
        thickness, hasPlate = thicknessOfCase[caseName]
        offsetX, offsetY = panel_offset(panelIndex)
        outlineX, outlineY = body_outline(thickness, hasPlate)

        polyline = frame.add_polyline(
            [
                (x + offsetX, y + offsetY)
                for x, y in zip(outlineX, outlineY)
            ],
            coord_sys=CoordSys.Grid,
        )
        polyline.color = Color.Black
        polyline.line_thickness = 0.25
        polyline.fill_color = Color.White


def _draw_panel_borders(frame, panels):
    """Draw a thin black box around each panel.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame to draw into.
    panels : list
        ``(label, caseName, values, panelIndex)`` entries.
    """
    for label, caseName, values, panelIndex in panels:
        offsetX, offsetY = panel_offset(panelIndex)
        corners = [
            (X_LIMITS[0], Y_LIMITS[0]),
            (X_LIMITS[1], Y_LIMITS[0]),
            (X_LIMITS[1], Y_LIMITS[1]),
            (X_LIMITS[0], Y_LIMITS[1]),
            (X_LIMITS[0], Y_LIMITS[0]),
        ]
        border = frame.add_polyline(
            [(x + offsetX, y + offsetY) for x, y in corners],
            coord_sys=CoordSys.Grid,
        )
        border.color = Color.Black
        border.line_thickness = 0.15


def _draw_labels(frame, panels):
    """Write the plate thickness above each panel.

    Parameters
    ----------
    frame : tecplot.layout.Frame
        Frame to draw into.
    panels : list
        ``(label, caseName, values, panelIndex)`` entries.
    """
    labelOfCase = {
        caseName: label
        for label, caseName, thickness, hasPlate in FIGURE_CASES
    }

    for label, caseName, values, panelIndex in panels:
        offsetX, offsetY = panel_offset(panelIndex)
        text = frame.add_text(
            't/D = %s' % labelOfCase[caseName]
            if labelOfCase[caseName] not in ('no plate', 'thin')
            else labelOfCase[caseName],
            position=(X_LIMITS[0] + 0.6 + offsetX, Y_LIMITS[1] - 1.0 + offsetY),
            coord_sys=CoordSys.Grid,
        )
        text.box.type = TextBox.Filled
        text.box.fill_color = Color.White
        text.box.color = Color.White
        text.color = Color.Black
        text.font.size_units = Units.Frame
        text.font.size = FONT_SIZE
        text.font.bold = False
        text.font.italic = False


def draw_field(cache, fieldName, colourBarLabel, scaling, halfRange,
               outputStem):
    """Draw and export the twelve-panel figure of one field.

    Parameters
    ----------
    cache : dict
        Arrays read from the sampling cache.
    fieldName : str
        Name of the field in the cache, one of the keys of :data:`FIELDS`.
    colourBarLabel : str
        Header written above the colour bar, in Tecplot text markup.
    scaling : str
        ``raw``, ``unit-norm`` or ``rms-norm``, as in :func:`_panels`.
    halfRange : float or None
        Half-width of the shared colour range, or None to derive it, as in
        :func:`_panels`.
    outputStem : str
        Path of the exported files, without an extension.

    Returns
    -------
    float
        The shared half-range used for the contour levels.
    """
    panels, halfRange = _panels(cache, fieldName, scaling, halfRange)

    tecplot.new_layout()
    frame = tecplot.active_frame()
    _build_dataset(frame, panels, cache['gridXAxis'], cache['gridYAxis'])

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
    legend.header.custom_text = colourBarLabel
    legend.header.font.size = FONT_SIZE
    legend.header.font.bold = False
    legend.header.font.italic = False
    legend.number_font.size = FONT_SIZE
    legend.number_font.bold = False
    legend.number_font.italic = False
    legend.label_format.format_type = NumberFormat.FixedFloat

    # A range of a few thousandths needs every digit the fixed format can give;
    # the normalised range is order one and would only gain trailing zeros.
    legend.label_format.precision = 4 if halfRange < 0.01 else 1
    legend.label_step = (NUMBER_LEVELS - 1) // 4
    legend.position = (50.0, 9.5)

    _draw_panel_borders(frame, panels)
    _draw_bodies(frame, panels)
    _draw_labels(frame, panels)

    panelWidth = X_LIMITS[1] - X_LIMITS[0]
    panelHeight = Y_LIMITS[1] - Y_LIMITS[0]
    totalWidth = NUMBER_COLUMNS * panelWidth + (NUMBER_COLUMNS - 1) * COLUMN_GAP
    totalHeight = NUMBER_ROWS * panelHeight + (NUMBER_ROWS - 1) * ROW_GAP
    totalWidth += 2.0 * EDGE_MARGIN
    totalHeight += 2.0 * EDGE_MARGIN

    # The panels are kept undistorted by matching the shape of the drawing
    # area to the shape of the tiled data rather than by asking Tecplot to
    # preserve the aspect ratio: the axes then fill the viewport exactly and no
    # margin is left anywhere. The strip below the viewport carries the colour
    # bar.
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
    print('%-12s half-range %.4g  ->  %s.png'
          % (fieldName, halfRange, os.path.basename(outputStem)))
    return halfRange


def main():
    """Draw every field named on the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--field',
        action='append',
        choices=sorted(FIELDS),
        help='field to draw; repeat to draw several, default is all three',
    )
    parser.add_argument(
        '--mode',
        type=int,
        default=1,
        help='rank of the mode to draw, 1 being the least damped one',
    )
    parser.add_argument(
        '--cache',
        default=None,
        help='sampling cache written by mode_field_extraction.py, default '
             'follows the mode rank',
    )
    parser.add_argument(
        '--scaling',
        choices=('raw', 'unit-norm', 'rms-norm'),
        default='raw',
        help='scale of the drawn field, default raw - no per-case rescaling',
    )
    parser.add_argument(
        '--half-range',
        type=float,
        default=0.002,
        help='half-width of the shared colour range, default 0.002; pass a '
             'negative value under rms-norm to derive it from the panels',
    )
    arguments = parser.parse_args()

    halfRange = arguments.half_range
    if halfRange is not None and halfRange < 0.0:
        halfRange = None

    with np.load(arguments.cache or cache_file(arguments.mode)) as archive:
        cache = {name: archive[name] for name in archive.files}

    for fieldName in arguments.field or sorted(FIELDS):
        fileName, colourBarLabel = FIELDS[fieldName]
        draw_field(
            cache,
            fieldName,
            colourBarLabel,
            arguments.scaling,
            halfRange,
            os.path.join(
                FIGURE_DIRECTORY,
                'mode%d_%s_%s' % (arguments.mode, fileName, arguments.scaling),
            ),
        )


if __name__ == '__main__':
    main()
