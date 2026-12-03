"""Strouhal number against growth rate for the leading mode of selected cases.

A pared-down replacement for ``FELiCS_frequency_vs_growthrate_top4``: only the
leading mode of each case, and only the major thicknesses plus the last
stable case on either side of the neutral crossings (t/D = 0.23 and 0.74),
instead of the full 0.21-0.29 and 0.71-0.79 sub-sweeps.

Growth rate is ``Re(lambda)``, which FELiCS writes as ``omega_i``; it is the
``lambda_r`` column of ``leading_modes_lambda.csv``.
"""

# Standard library
import csv
import os

# Third party
import matplotlib
import matplotlib.pyplot as plt

matplotlib.use('Agg')

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOURCE = os.path.join(BASE, 'leading_modes_lambda.csv')
# Two variants of the same figure: the default one cycles marker shape as a
# second channel, the '_circles' one keeps every plate case a circle.
OUTPUTS = (
    os.path.join(BASE, 'figures', 'mode1_frequency_vs_growthrate.png'),
    os.path.join(BASE, 'figures', 'mode1_frequency_vs_growthrate.pdf'),
)
CIRCLE_OUTPUTS = (
    os.path.join(BASE, 'figures', 'mode1_frequency_vs_growthrate_circles.png'),
    os.path.join(BASE, 'figures', 'mode1_frequency_vs_growthrate_circles.pdf'),
)

# (case directory, legend label). 0.23 and 0.74 are the last stable cases on
# either side of the two neutral crossings, which sit at h/D = 0.226 and 0.744.
REFERENCE_CASE = ('cylinder', 'no plate')
PLATE_CASES = [
    ('thin', 'thin'),
    ('t0.1D', '0.1'),
    ('t0.2D', '0.2'),
    ('t0.23D', '0.23'),
    ('t0.3D', '0.3'),
    ('t0.4D', '0.4'),
    ('t0.5D', '0.5'),
    ('t0.6D', '0.6'),
    ('t0.7D', '0.7'),
    ('t0.74D', '0.74'),
    ('t0.75D', '0.75'),
    ('t0.8D', '0.8'),
    ('full_D', '1.0'),
]

FONT_SIZE = 10
FIGURE_WIDTH_INCHES = 5.5
FIGURE_HEIGHT_INCHES = 4.0
MARKER_SIZE = 78
# The bare cylinder is not a point on the thickness ramp, so it is given a hue
# from outside it rather than a step of it.
REFERENCE_COLOUR = '#d81b60'
REFERENCE_MARKER = '*'

# A rainbow ramp (matplotlib ``turbo``), with its light end pulled down to
# OKLab L = 0.74 so the greens and yellows are not washed out against white.
# Thirteen hues cannot be told apart by colour alone at any usable separation,
# so marker shape cycles underneath as a second channel: neighbouring legend
# entries always differ in shape, and same-shape entries are four steps apart
# on the ramp, which puts them well clear of each other (OKLab dE 19-31).
PLATE_COLOURS = (
    '#38276d', '#455ed3', '#448ffe', '#1ebde3', '#00ca9a', '#00ce4e', '#68c700',
    '#a1b900', '#d1a500', '#f58d1d', '#f15d13', '#d23105', '#a11201',
)
# Marker, and the size scale that makes it read as heavy as a circle.
PLATE_MARKERS = (
    ('o', 1.00),
    ('s', 0.88),
    ('^', 1.18),
    ('D', 0.78),
)
MARKER_EDGE_COLOUR = '0.15'
MARKER_EDGE_WIDTH = 0.6


def read_leading_modes():
    """Return {case: (growth rate, Strouhal number)} for the selected cases."""
    wanted = {REFERENCE_CASE[0]} | {name for name, _ in PLATE_CASES}
    modes = {}
    with open(SOURCE, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['case'] in wanted and row['sweep'] == 'thickness':
                modes[row['case']] = (float(row['lambda_r']), float(row['strouhal']))
    missing = wanted - set(modes)
    if missing:
        raise SystemExit('no leading mode recorded for: %s' % ', '.join(sorted(missing)))
    return modes


def plot(modes, outputs, cycle_markers):
    """Draw the figure and write it to ``outputs``.

    Parameters
    ----------
    modes : dict
        ``{case: (growth rate, Strouhal number)}`` as read from the CSV.
    outputs : sequence of str
        Paths to write the figure to; the extension picks the format.
    cycle_markers : bool
        Whether to cycle marker shape across the plate cases as a second
        channel alongside colour, or draw every plate case as a circle.
    """
    plt.rcParams.update({
        'font.family': 'serif',
        'mathtext.fontset': 'stix',
        'font.size': FONT_SIZE,
        'axes.labelsize': FONT_SIZE,
        'axes.titlesize': FONT_SIZE,
        'xtick.labelsize': FONT_SIZE,
        'ytick.labelsize': FONT_SIZE,
        'legend.fontsize': FONT_SIZE,
        'legend.title_fontsize': FONT_SIZE,
        'axes.linewidth': 1.0,
    })

    figure, axes = plt.subplots(
        figsize=(FIGURE_WIDTH_INCHES, FIGURE_HEIGHT_INCHES),
    )

    axes.axvline(0.0, color='0.35', linestyle='--', linewidth=1.0, zorder=1)

    # Thickness is an ordered variable, so the plate cases step along the ramp
    # by position rather than by value: 0.2 and 0.23 are a full step apart.
    for index, (case, label) in enumerate(PLATE_CASES):
        growth, strouhal = modes[case]
        if cycle_markers:
            marker, size_scale = PLATE_MARKERS[index % len(PLATE_MARKERS)]
        else:
            marker, size_scale = PLATE_MARKERS[0]
        axes.scatter(
            growth, strouhal,
            s=MARKER_SIZE * size_scale, color=PLATE_COLOURS[index],
            marker=marker,
            edgecolor=MARKER_EDGE_COLOUR, linewidth=MARKER_EDGE_WIDTH,
            label=label, zorder=3,
        )

    growth, strouhal = modes[REFERENCE_CASE[0]]
    axes.scatter(
        growth, strouhal,
        s=MARKER_SIZE * (1.9 if cycle_markers else 1.0), color=REFERENCE_COLOUR,
        marker=REFERENCE_MARKER if cycle_markers else PLATE_MARKERS[0][0],
        edgecolor=MARKER_EDGE_COLOUR, linewidth=MARKER_EDGE_WIDTH,
        label=REFERENCE_CASE[1], zorder=4,
    )

    # Keep the markers clear of the frame; the bare cylinder sits at the corner.
    axes.margins(x=0.06, y=0.09)

    axes.set_xlabel(r'$R(\lambda)$')
    axes.set_ylabel(r'$St$')
    axes.grid(True, color='0.88', linestyle=':', linewidth=0.7, zorder=0)
    axes.set_axisbelow(True)
    axes.tick_params(
        which='both', direction='in', top=False, right=False,
        width=1.0, length=4,
    )

    legend = axes.legend(
        title=r'$h/D$',
        loc='upper right',
        ncol=2,
        framealpha=0.95,
        borderpad=0.5,
        handletextpad=0.4,
        columnspacing=1.0,
        labelspacing=0.35,
    )
    legend._legend_box.align = 'left'
    legend.set_zorder(10)

    figure.tight_layout(pad=0.4)
    for path in outputs:
        figure.savefig(path, dpi=400)
        print('wrote', path)
    plt.close(figure)


def main():
    modes = read_leading_modes()
    plot(modes, OUTPUTS, cycle_markers=True)
    plot(modes, CIRCLE_OUTPUTS, cycle_markers=False)


if __name__ == '__main__':
    main()
