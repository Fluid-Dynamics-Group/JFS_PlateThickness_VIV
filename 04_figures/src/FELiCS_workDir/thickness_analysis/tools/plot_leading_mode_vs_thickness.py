"""Growth rate and Strouhal number of the leading global mode against plate thickness.

Reads the corrected per-case summary ``leading_modes_lambda.csv`` (which merges
``modal_analysis``, ``modal_analysis_scan`` and ``branch_search``) and writes

- ``figures/mode1_eigenvalues.png``: growth rate and Strouhal number;
- ``figures/mode1_eigenvalues_st_zeroed.png``: the same, with the Strouhal number
  of every linearly stable case set to zero -- those wakes carry no self-sustained
  fluctuation, so the frequency of the least-damped mode is not an observable.
  The Strouhal line is broken at each stability boundary, since the unstable and
  the zeroed stable points are not one curve;
- ``figures/mode1_frequency_lsa_vs_dns.png``: the zeroed LSA frequency against
  the DNS shedding frequency;
- ``figures/mode1_st_zeroed_and_lsa_vs_dns.png``: the growth rate alone (a) beside
  the LSA/DNS frequency comparison (b), with open symbols for every point except
  the bare cylinder.

FELiCS writes its eigenvalues in the ``exp(-i*omega*t)`` convention, in which the
growth rate is ``omega_i``. In the usual ``exp(lambda*t)`` convention that same
number is ``Re(lambda)``; it is the ``lambda_r`` column of the source file and is
labelled ``lambda`` on the plots. Strouhal number is ``|Im(lambda)| / (2*pi)``.
With D = U = 1 the frequency F equals the Strouhal number.

In every figure the bare cylinder is drawn with filled symbols and the thin plate
(t/D = 0) with open symbols.
"""

# Standard library
import csv
import os

# Third party
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

matplotlib.use('Agg')

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOURCE = os.path.join(BASE, 'leading_modes_lambda.csv')
OUTPUT = os.path.join(BASE, 'figures', 'mode1_eigenvalues.png')
OUTPUT_ZEROED = os.path.join(BASE, 'figures', 'mode1_eigenvalues_st_zeroed.png')
OUTPUT_COMPARISON = os.path.join(BASE, 'figures', 'mode1_frequency_lsa_vs_dns.png')
OUTPUT_SIDE_BY_SIDE = os.path.join(BASE, 'figures', 'mode1_st_zeroed_and_lsa_vs_dns.png')

# The bare cylinder carries no plate at all, so it is not a point of the
# thickness sweep; t0.2D_r1.5 is the refined-mesh repeat of t0.2D.
REFERENCE_CASE = 'cylinder'
EXCLUDED_CASES = ('t0.2D_r1.5',)

# DNS shedding Strouhal numbers at Re = 150, the data of panel (a) of
# ~/publication/vorticity_final/make_vorticity_grid_final.py. Steady wakes are 0.
DNS_THICKNESS = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.775, 1.0)
DNS_STROUHAL = (0.060, 0.140, 0.140, 0.0, 0.0, 0.0, 0.0, 0.0, 0.145, 0.1201)
DNS_CYLINDER_STROUHAL = 0.189

UNSTABLE_SHADE = '#fdeaea'      # t/D bands where Re(lambda) > 0
GROWTH_COLOUR = '#0000ff'
STROUHAL_COLOUR = '#e00000'
DNS_COLOUR = GROWTH_COLOUR
LSA_COLOUR = STROUHAL_COLOUR
FIGURE_WIDTH_INCHES = 5.5
FIGURE_HEIGHT_INCHES = 3.6
LABEL_SIZE = 13
TICK_SIZE = 11

# Small enough that the squares packed on the St = 0 row stay distinguishable.
SQUARE_SIZE = 3.2
CYLINDER_SQUARE_SIZE = 4.2


def read_thickness_sweep():
    """Return the plate cases sorted by thickness, plus the bare-cylinder row."""
    plate_cases = []
    reference = None
    with open(SOURCE, newline='') as handle:
        for row in csv.DictReader(handle):
            if row['sweep'] != 'thickness' or row['case'] in EXCLUDED_CASES:
                continue
            point = (
                float(row['parameter']),
                float(row['lambda_r']),
                float(row['strouhal']),
            )
            if row['case'] == REFERENCE_CASE:
                reference = point
            else:
                plate_cases.append(point)
    plate_cases.sort()
    return plate_cases, reference


def neutral_thicknesses(plate_cases):
    """Thicknesses where Re(lambda) changes sign, by linear interpolation."""
    crossings = []
    for (t0, g0, _), (t1, g1, _) in zip(plate_cases, plate_cases[1:]):
        if (g0 > 0.0) != (g1 > 0.0):
            crossings.append(t0 + (t1 - t0) * g0 / (g0 - g1))
    return crossings


def unstable_bands(plate_cases):
    """Contiguous t/D intervals over which the leading mode is unstable."""
    edges = [plate_cases[0][0]] + neutral_thicknesses(plate_cases) + [plate_cases[-1][0]]
    bands = []
    for start, end in zip(edges, edges[1:]):
        midpoint = 0.5 * (start + end)
        nearest = min(plate_cases, key=lambda point: abs(point[0] - midpoint))
        if nearest[1] > 0.0:
            bands.append((start, end))
    return bands


def runs_by_state(xs, ys, states):
    """Split a sampled curve into contiguous runs that share one state."""
    runs = []
    for x, y, state in zip(xs, ys, states):
        if runs and runs[-1][0] == state:
            runs[-1][1].append(x)
            runs[-1][2].append(y)
        else:
            runs.append((state, [x], [y]))
    return [(run_x, run_y) for _, run_x, run_y in runs]


def plot_series(axis, xs, ys, colour, marker, markersize, states=None, open_markers=False):
    """Line with markers, broken between runs of ``states``; first point open."""
    if states is None:
        states = [0] * len(xs)
    face_colour = 'white' if open_markers else colour
    for run_x, run_y in runs_by_state(xs, ys, states):
        axis.plot(
            run_x,
            run_y,
            color=colour,
            linewidth=1.2,
            marker=marker,
            markersize=markersize,
            markerfacecolor=face_colour,
            markeredgewidth=1.2 if open_markers else 1.0,
            zorder=3,
        )

    # The thin plate (t/D = 0) is drawn open; with open markers it already is.
    if open_markers:
        return
    axis.plot(
        [xs[0]], [ys[0]],
        color=colour, marker=marker, markersize=markersize + 1,
        markerfacecolor='white', markeredgewidth=1.6, linestyle='none', zorder=4,
    )


def plot_cylinder(axis, x, y, colour, marker, markersize):
    """Bare-cylinder reference symbol, filled and on no line."""
    axis.plot(
        [x], [y],
        color=colour, marker=marker, markersize=markersize,
        markerfacecolor=colour, markeredgewidth=1.6, linestyle='none', zorder=4,
    )


def style_axis(axis, colour, label):
    """Colour the label and both major and minor ticks of one y axis."""
    axis.minorticks_on()
    axis.set_ylabel(label, color=colour, fontsize=LABEL_SIZE)
    for which, width, length in (('major', 1.4, 6), ('minor', 1.0, 3)):
        axis.tick_params(
            axis='y',
            which=which,
            colors=colour,
            labelsize=TICK_SIZE,
            direction='in',
            width=width,
            length=length,
        )


def style_thickness_axis(axis, plate_cases):
    """Shading and t/D axis shared by every panel."""
    for start, end in unstable_bands(plate_cases):
        axis.axvspan(start, end, color=UNSTABLE_SHADE, linewidth=0, zorder=0)

    axis.set_xlabel('$h/D$', fontsize=LABEL_SIZE)
    axis.set_xlim(-0.04, 1.04)
    axis.tick_params(
        axis='x', direction='in', top=False, labelsize=TICK_SIZE, width=1.4, length=6,
    )
    axis.tick_params(axis='x', which='minor', direction='in', top=False,
                     width=1.0, length=3)


def label_regimes(axis, plate_cases, drop_points=0.0):
    """Name each regime at the top of the frame, lowered by ``drop_points``."""
    label_y = axis.get_ylim()[1]
    bands = unstable_bands(plate_cases)
    for start, end in bands + [tuple(neutral_thicknesses(plate_cases))]:
        text = 'unstable' if (start, end) in bands else 'stable'
        axis.annotate(
            text, (0.5 * (start + end), label_y),
            xytext=(0.0, -drop_points), textcoords='offset points',
            ha='center', va='top', fontsize=TICK_SIZE - 1, color='0.35',
        )


def set_style():
    plt.rcParams.update({
        'font.family': 'serif',
        'mathtext.fontset': 'stix',
        'axes.linewidth': 1.6,
    })


def draw_eigenvalues(growth_axis, plate_cases, reference, zero_stable_strouhal=False):
    thickness = [point[0] for point in plate_cases]
    growth = [point[1] for point in plate_cases]
    if zero_stable_strouhal:
        strouhal = [point[2] if point[1] > 0.0 else 0.0 for point in plate_cases]
        strouhal_states = [point[1] > 0.0 for point in plate_cases]
    else:
        strouhal = [point[2] for point in plate_cases]
        strouhal_states = None

    strouhal_axis = growth_axis.twinx()
    style_thickness_axis(growth_axis, plate_cases)
    growth_axis.axhline(0.0, color='0.35', linestyle='--', linewidth=1.1, zorder=1)

    plot_series(growth_axis, thickness, growth, GROWTH_COLOUR, 'o', 5)
    plot_series(
        strouhal_axis, thickness, strouhal, STROUHAL_COLOUR, 's', SQUARE_SIZE,
        states=strouhal_states,
    )
    if reference is not None:
        plot_cylinder(growth_axis, reference[0], reference[1], GROWTH_COLOUR, 'o', 6)
        plot_cylinder(strouhal_axis, reference[0], reference[2], STROUHAL_COLOUR, 's', CYLINDER_SQUARE_SIZE)

    # Headroom so the bare-cylinder symbols do not touch the frame.
    growth_axis.margins(y=0.10)
    strouhal_axis.margins(y=0.10)

    style_axis(growth_axis, GROWTH_COLOUR, r'$\lambda$')
    style_axis(strouhal_axis, STROUHAL_COLOUR, r'$St$')
    label_regimes(growth_axis, plate_cases)


def draw_growth_rate(axis, plate_cases, reference):
    """Growth rate alone, black axes, open symbols except the bare cylinder."""
    thickness = [point[0] for point in plate_cases]
    growth = [point[1] for point in plate_cases]

    style_thickness_axis(axis, plate_cases)
    axis.axhline(0.0, color='0.35', linestyle='--', linewidth=1.1, zorder=1)
    plot_series(axis, thickness, growth, GROWTH_COLOUR, 'o', 5, open_markers=True)
    if reference is not None:
        plot_cylinder(axis, reference[0], reference[1], GROWTH_COLOUR, 'o', 6)

    axis.margins(y=0.10)
    style_axis(axis, 'black', r'$R(\lambda)$')
    axis.tick_params(axis='x', which='both', top=True)

    # Clear of the top-edge ticks.
    label_regimes(axis, plate_cases, drop_points=8.0)


def draw_frequency_comparison(axis, plate_cases, reference, open_markers=False):
    """Zeroed LSA frequency (red) against the DNS shedding frequency (blue)."""
    thickness = [point[0] for point in plate_cases]
    lsa_frequency = [point[2] if point[1] > 0.0 else 0.0 for point in plate_cases]
    lsa_states = [point[1] > 0.0 for point in plate_cases]
    dns_states = [value > 0.0 for value in DNS_STROUHAL]

    style_thickness_axis(axis, plate_cases)
    plot_series(
        axis, thickness, lsa_frequency, LSA_COLOUR, 's', SQUARE_SIZE,
        states=lsa_states, open_markers=open_markers,
    )
    plot_series(
        axis, list(DNS_THICKNESS), list(DNS_STROUHAL), DNS_COLOUR, 'o', 5,
        states=dns_states, open_markers=open_markers,
    )
    if reference is not None:
        plot_cylinder(axis, reference[0], reference[2], LSA_COLOUR, 's', CYLINDER_SQUARE_SIZE)
    plot_cylinder(axis, 0.0, DNS_CYLINDER_STROUHAL, DNS_COLOUR, 'o', 6)

    axis.margins(y=0.10)
    style_axis(axis, 'black', r'$F$')
    label_regimes(axis, plate_cases)

    handles = [
        Line2D(
            [], [], color=LSA_COLOUR, linewidth=1.2, marker='s', markersize=SQUARE_SIZE,
            markerfacecolor='white' if open_markers else LSA_COLOUR,
        ),
        Line2D(
            [], [], color=DNS_COLOUR, linewidth=1.2, marker='o', markersize=5,
            markerfacecolor='white' if open_markers else DNS_COLOUR,
        ),
    ]
    axis.legend(
        handles, ['LSA', 'DNS'],
        loc='upper right',
        bbox_to_anchor=(0.99, 0.91),
        fontsize=TICK_SIZE - 1,
        frameon=True,
        fancybox=False,
        edgecolor='black',
        framealpha=1.0,
    )


def save(figure, output_path):
    figure.tight_layout(pad=0.4)
    figure.savefig(output_path, dpi=400)
    plt.close(figure)
    print('wrote', output_path)


def main():
    plate_cases, reference = read_thickness_sweep()
    set_style()
    size = (FIGURE_WIDTH_INCHES, FIGURE_HEIGHT_INCHES)

    figure, axis = plt.subplots(figsize=size)
    draw_eigenvalues(axis, plate_cases, reference)
    save(figure, OUTPUT)

    figure, axis = plt.subplots(figsize=size)
    draw_eigenvalues(axis, plate_cases, reference, zero_stable_strouhal=True)
    save(figure, OUTPUT_ZEROED)

    figure, axis = plt.subplots(figsize=size)
    draw_frequency_comparison(axis, plate_cases, reference)
    save(figure, OUTPUT_COMPARISON)

    figure, (left_axis, right_axis) = plt.subplots(
        1, 2, figsize=(2 * FIGURE_WIDTH_INCHES + 0.4, FIGURE_HEIGHT_INCHES),
    )
    draw_growth_rate(left_axis, plate_cases, reference)
    draw_frequency_comparison(right_axis, plate_cases, reference, open_markers=True)
    for axis, tag in ((left_axis, '(a)'), (right_axis, '(b)')):
        axis.text(-0.02, 1.02, tag, transform=axis.transAxes,
                  ha='right', va='bottom', fontsize=LABEL_SIZE)
    save(figure, OUTPUT_SIDE_BY_SIDE)

    print(len(plate_cases), 'plate cases')


if __name__ == '__main__':
    main()
