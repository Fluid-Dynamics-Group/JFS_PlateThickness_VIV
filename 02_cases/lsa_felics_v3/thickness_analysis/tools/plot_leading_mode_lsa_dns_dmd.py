"""Leading-mode growth rate and frequency against thickness: LSA, DMD and DNS.

The two-panel companion of ``figures/mode1_st_zeroed_and_lsa_vs_dns.png`` with
the snapshot DMD added, written to
``figures/mode1_growth_and_frequency_lsa_dns_dmd.png``:

- (a) the real part of the leading eigenvalue, FELiCS LSA against DMD;
- (b) the frequency, LSA against DMD against the DNS shedding frequency, with the
  frequency of every linearly stable case set to zero as in the LSA/DNS figure.

The DMD is the snapshot DMD of the DNS in
``/media/iman/data/sorting_documentation_stability_analysis/rigid_case/POD_modes/
DMD_analysis`` (nine cases, no 0.8D and no bare cylinder), plus the h/D = 1 case
run and analysed the same way in ``DMD_full_D/`` (``dmd_result.csv``), and the
bare cylinder, drawn filled like its LSA and DNS symbols, from ``DMD_cylinder/``
(same procedure on an O-grid in the full-D domain; skipped until it exists). The nine
eigenvalues are read from ``LSA_vs_DMD_comparison.csv``, columns
``dmdLeastDampedReal/Imaginary``: the least-damped oscillatory mode of the full
spectrum, the one uniform rule of ``DMD_most_unstable_summary.txt``. They are
already non-dimensional in the ``exp(-i*omega*t)`` convention, so the growth rate
is the imaginary part and ``St = Re / (2*pi)``.
"""

# Standard library
import csv
import math
import os

# Third party
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# Local
import plot_leading_mode_vs_thickness as base
from plot_leading_mode_vs_thickness import (
    BASE,
    CYLINDER_SQUARE_SIZE,
    DNS_COLOUR,
    DNS_CYLINDER_STROUHAL,
    DNS_STROUHAL,
    DNS_THICKNESS,
    FIGURE_HEIGHT_INCHES,
    FIGURE_WIDTH_INCHES,
    LABEL_SIZE,
    LSA_COLOUR,
    SQUARE_SIZE,
    TICK_SIZE,
    label_regimes,
    plot_cylinder,
    plot_series,
    read_thickness_sweep,
    save,
    set_style,
    style_axis,
    style_thickness_axis,
)

matplotlib.use('Agg')

# Revision 2026-09-25: type set at the size the CAPTION prints at, as in the
# flexible-plate figures (flexible_final/make_summary_figure.py).  jfm.cls
# \textwidth = 382.6 pt, caption \footnotesize = 8.7 bp.  The old 11.4 in canvas
# at 11 - 13 pt printed at 5 - 6 pt on the page, and the legend and the
# stable/unstable labels below 5 pt.  The canvas is now 7.2 in, and every piece
# of type is drawn at FONT_SIZE so it prints at 8.7 pt.  The shared module's
# sizes are overridden for THIS figure only; its other figures keep theirs.
CANVAS_WIDTH_INCHES = 7.2
CANVAS_HEIGHT_INCHES = 2.75
FONT_SIZE = 8.7 * CANVAS_WIDTH_INCHES / (382.6 / 72.0)     # 11.8 pt drawn
base.LABEL_SIZE = FONT_SIZE
base.TICK_SIZE = FONT_SIZE

DMD_SOURCE = os.path.join(BASE, 'LSA_vs_DMD_comparison.csv')

# The h/D = 1 point: stabilityFoam run and DMD of DMD_full_D/, same DMD method.
DMD_FULL_THICKNESS_SOURCE = os.path.join(BASE, 'DMD_full_D', 'dmd_result.csv')

# The bare cylinder: the same stabilityFoam procedure and DMD, in DMD_cylinder/.
DMD_CYLINDER_SOURCE = os.path.join(BASE, 'DMD_cylinder', 'dmd_result.csv')
OUTPUT = os.path.join(BASE, 'figures', 'mode1_growth_and_frequency_lsa_dns_dmd.png')

DMD_COLOUR = '#008a00'
DMD_MARKER_SIZE = 5.5

# The DMD table stores the thin plate at 0.01; it is the t/D = 0 point of the sweep.
THIN_PLATE_CASE = 'thin'

# Revision 2026-10-31: the published DMD of 0.4 D and 0.7 D ran on snapshot
# series whose spacing changed part-way (0.02 -> 0.1 s and 0.045 -> 0.9 s) with
# one median time step, so their spectra are invalid. 0.4 D is replaced by the
# DMD of its uniform 0.005-3.985 s window (tools/dmd_uniform_windows.py, same
# rule: least damped oscillatory mode, A > 0.1 %); 0.7 D has no robust mode on
# its uniform window and is left out.
DMD_UNIFORM_SOURCE = os.path.join(BASE, 'dmd_uniform_windows', 'dmd_uniform_windows.csv')
DMD_UNIFORM_RULE = 'least damped, A > 0.1 %'
DMD_REPLACED_CASES = {'t0.4D': '0.4D'}
DMD_WITHDRAWN_CASES = set()

# 0.7 D: the whole 0-6.9 s window mixes in the decay of the initial condition;
# from 3 s on one mode leads under every amplitude floor (dmd_07D_window_scan.py).
DMD_07D_SCAN_SOURCE = os.path.join(BASE, 'dmd_uniform_windows', 'dmd_07D_window_scan.csv')
DMD_07D_WINDOW = (3.0, 0.02, 0.01)   # window start in s, snapshot step in s, amplitude floor


def read_dmd():
    """Return (thickness, growth rate, Strouhal number) of every DMD case."""
    replacements = {}
    with open(DMD_UNIFORM_SOURCE, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['rule'] == DMD_UNIFORM_RULE and row['source'].endswith('minus mean'):
                replacements[row['case']] = (float(row['growthRate']), float(row['strouhal']))
    with open(DMD_07D_SCAN_SOURCE, newline='') as handle:
        for row in csv.DictReader(handle):
            key = (float(row['windowStart']), float(row['timeStep']), float(row['amplitudeFloor']))
            if key == DMD_07D_WINDOW:
                replacements['0.7D'] = (float(row['growthRate']), float(row['strouhal']))
    DMD_REPLACED_CASES['t0.7D'] = '0.7D'

    points = []
    with open(DMD_SOURCE, newline='') as handle:
        for row in csv.DictReader(handle):
            thickness = 0.0 if row['caseName'] == THIN_PLATE_CASE else float(row['thickness'])
            if row['caseName'] in DMD_WITHDRAWN_CASES:
                continue
            if row['caseName'] in DMD_REPLACED_CASES:
                growthRate, strouhal = replacements[DMD_REPLACED_CASES[row['caseName']]]
                points.append((thickness, growthRate, strouhal))
                continue
            points.append((
                thickness,
                float(row['dmdLeastDampedImaginary']),
                float(row['dmdLeastDampedReal']) / (2.0 * math.pi),
            ))
    if os.path.isfile(DMD_FULL_THICKNESS_SOURCE):
        with open(DMD_FULL_THICKNESS_SOURCE, newline='') as handle:
            for row in csv.DictReader(handle):
                points.append((
                    float(row['thickness']),
                    float(row['growthRate']),
                    float(row['strouhal']),
                ))
    points.sort()
    return points


def read_dmd_cylinder():
    """Return (growth rate, Strouhal number) of the bare-cylinder DMD, or None."""
    if not os.path.isfile(DMD_CYLINDER_SOURCE):
        return None
    with open(DMD_CYLINDER_SOURCE, newline='') as handle:
        row = next(csv.DictReader(handle))
    return float(row['growthRate']), float(row['strouhal'])


def legend(axis, entries, location='upper right', anchor=(0.99, 0.91)):
    handles = [
        Line2D(
            [], [], color=colour, linewidth=1.2, marker=marker, markersize=size,
            markerfacecolor='white',
        )
        for colour, marker, size, _ in entries
    ]
    axis.legend(
        handles, [label for *_, label in entries],
        loc=location,
        bbox_to_anchor=anchor,
        fontsize=FONT_SIZE,
        frameon=True,
        borderpad=0.35, labelspacing=0.3, handlelength=1.8, handletextpad=0.4,
        fancybox=False,
        edgecolor='black',
        framealpha=1.0,
    )


def draw_growth_rate(axis, plate_cases, reference, dmd_points, dmd_cylinder):
    """Re(lambda) of LSA and DMD; the bare-cylinder symbols are filled."""
    style_thickness_axis(axis, plate_cases)
    axis.axhline(0.0, color='0.35', linestyle='--', linewidth=1.1, zorder=1)
    plot_series(
        axis,
        [point[0] for point in plate_cases],
        [point[1] for point in plate_cases],
        LSA_COLOUR, 's', SQUARE_SIZE, open_markers=True,
    )
    plot_series(
        axis,
        [point[0] for point in dmd_points],
        [point[1] for point in dmd_points],
        DMD_COLOUR, '^', DMD_MARKER_SIZE, open_markers=True,
    )
    if reference is not None:
        plot_cylinder(axis, reference[0], reference[1], LSA_COLOUR, 's', CYLINDER_SQUARE_SIZE)
    if dmd_cylinder is not None:
        plot_cylinder(axis, 0.0, dmd_cylinder[0], DMD_COLOUR, '^', DMD_MARKER_SIZE + 0.5)

    axis.margins(y=0.10)
    style_axis(axis, 'black', r'$R(\lambda)$')
    axis.tick_params(axis='x', which='both', top=True)
    label_regimes(axis, plate_cases, drop_points=8.0)
    legend(axis, [
        (LSA_COLOUR, 's', SQUARE_SIZE, 'LSA'),
        (DMD_COLOUR, '^', DMD_MARKER_SIZE, 'DMD'),
    ])


def draw_frequency(axis, plate_cases, reference, dmd_points, dmd_cylinder):
    """Zeroed LSA and DMD frequency against the DNS shedding frequency."""
    style_thickness_axis(axis, plate_cases)
    for points, colour, marker, size in (
        (plate_cases, LSA_COLOUR, 's', SQUARE_SIZE),
        (dmd_points, DMD_COLOUR, '^', DMD_MARKER_SIZE),
    ):
        unstable = [point[1] > 0.0 for point in points]
        plot_series(
            axis,
            [point[0] for point in points],
            [point[2] if state else 0.0 for point, state in zip(points, unstable)],
            colour, marker, size, states=unstable, open_markers=True,
        )
    plot_series(
        axis, list(DNS_THICKNESS), list(DNS_STROUHAL), DNS_COLOUR, 'o', 5,
        states=[value > 0.0 for value in DNS_STROUHAL], open_markers=True,
    )
    if reference is not None:
        plot_cylinder(axis, reference[0], reference[2], LSA_COLOUR, 's', CYLINDER_SQUARE_SIZE)
    plot_cylinder(axis, 0.0, DNS_CYLINDER_STROUHAL, DNS_COLOUR, 'o', 6)
    if dmd_cylinder is not None:
        growth, strouhal = dmd_cylinder
        plot_cylinder(
            axis, 0.0, strouhal if growth > 0.0 else 0.0, DMD_COLOUR, '^', DMD_MARKER_SIZE + 0.5,
        )

    axis.margins(y=0.10)
    style_axis(axis, 'black', r'$F$')
    label_regimes(axis, plate_cases)
    legend(axis, [
        (LSA_COLOUR, 's', SQUARE_SIZE, 'LSA'),
        (DMD_COLOUR, '^', DMD_MARKER_SIZE, 'DMD'),
        (DNS_COLOUR, 'o', 5, 'DNS'),
    ], location='upper center', anchor=(0.5, 0.88))


def main():
    plate_cases, reference = read_thickness_sweep()
    dmd_points = read_dmd()
    dmd_cylinder = read_dmd_cylinder()
    set_style()
    plt.rcParams['axes.linewidth'] = 1.0

    figure, (left_axis, right_axis) = plt.subplots(
        1, 2, figsize=(CANVAS_WIDTH_INCHES, CANVAS_HEIGHT_INCHES),
    )
    draw_growth_rate(left_axis, plate_cases, reference, dmd_points, dmd_cylinder)
    draw_frequency(right_axis, plate_cases, reference, dmd_points, dmd_cylinder)
    for axis, tag in ((left_axis, '(a)'), (right_axis, '(b)')):
        axis.text(-0.02, 1.02, tag, transform=axis.transAxes,
                  ha='right', va='bottom', fontsize=FONT_SIZE)
        # at caption size the regime names no longer fit above the data: give
        # them a band of their own at the top of the frame, and draw them at
        # full size (the shared helper sets them one size down)
        bottom, top = axis.get_ylim()
        top += 0.14 * (top - bottom)
        axis.set_ylim(bottom, top)
        for text in axis.texts:
            if text.get_text() in ('stable', 'unstable'):
                text.set_fontsize(FONT_SIZE)
                text.xy = (text.xy[0], top)
        axis.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        axis.set_xticklabels(['0', '0.2', '0.4', '0.6', '0.8', '1'])
    save(figure, OUTPUT)

    for thickness, growth, strouhal in dmd_points:
        print(f'DMD  h/D = {thickness:5.3f}  Re(lambda) = {growth:+.4f}  St = {strouhal:.4f}')
    if dmd_cylinder is not None:
        print(f'DMD  cylinder   Re(lambda) = {dmd_cylinder[0]:+.4f}  St = {dmd_cylinder[1]:.4f}')


if __name__ == '__main__':
    main()
