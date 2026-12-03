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
"""Growth rate versus Strouhal number for every thickness of the study.

Companion figure to the OpenFOAM DMD spectrum, drawn in the same plane and with
the same styling so that the two can be compared directly. Two figures are
written: the ``LEADING_MODE_COUNT`` least damped modes of every case, and the
leading mode of every case on its own.

FELiCS ranks global modes by growth rate, not by energy: a linear analysis about
a steady base flow carries no amplitude information, so the counterpart of the
DMD "highest-energy mode" is the leading, i.e. least damped, eigenvalue.

Conventions: FELiCS returns omega = omega_r + i * omega_i with the growth rate in
the imaginary part, which is the transpose of the convention used by the DMD
script. Everything is already non-dimensional (D = 1, U = 1), hence

    sigma* = omega_i
    St     = omega_r / (2 * pi)

Note that ``spectrum.csv`` holds only the omega_r > 0 half of each complex
conjugate pair, so every row is one physical mode and no pair has to be
collapsed before plotting.

Where a case also carries a ``modal_analysis_scan`` or a ``branch_search``
directory, those wider spectra are merged with the single-shift one before the
leading mode is picked.
This matters: shift-invert returns only the eigenvalues nearest its shift, and
for full_D the unstable mode lies outside the window the original single shift
covered, so the single-shift spectrum alone reports that case as stable when it
is not.
"""

# Standard libraries
import csv
import math
import os

# Third party libraries
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

STUDY_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPECTRUM_RELATIVE_PATHS = [
    os.path.join('modal_analysis', 'output_dir', 'spectrum.csv'),
    os.path.join('modal_analysis_scan', 'output_dir', 'spectrum.csv'),
    os.path.join('branch_search', 'output_dir', 'spectrum.csv'),
]
FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_frequency_vs_growthrate_allcases.pdf',
)
LEADING_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_frequency_vs_growthrate_leading.pdf',
)
TOP_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_frequency_vs_growthrate_top4.pdf',
)
STROUHAL_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_strouhal_vs_thickness.pdf',
)
STROUHAL_TOP_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_strouhal_vs_thickness_top4.pdf',
)
GROWTH_TOP_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_growthrate_vs_thickness_top4.pdf',
)
GROWTH_FIGURE_FILE_PATH = os.path.join(
    STUDY_ROOT,
    'FELiCS_growthrate_vs_thickness.pdf',
)

PLATE_COLOR = '#1f77b4'
CYLINDER_COLOR = '#d62728'
FULL_BODY_COLOR = '#000000'

# one colour and marker per mode rank for the multi-mode thickness trends
MODE_SERIES_COLORS = ['#1f77b4', '#d62728', '#2ca02c', '#9467bd']
MODE_SERIES_MARKERS = ['o', 's', '^', 'D']

LEADING_MODE_COUNT = 5
TOP_MODE_COUNT = 4
FONT_SIZE = 10
DUPLICATE_TOLERANCE = 1.0e-6

# Only full_D has been swept over the whole frequency axis; every other case
# holds the 25 eigenvalues of a single shift, which span St in [0.093, 0.138].
# The per-case modes are therefore picked inside a common window, so that the
# figure compares the same band for every case instead of rewarding full_D for
# having been looked at more widely. The leading mode is picked without it.
MODE_WINDOW_ST = (0.08, 0.15)

# (case directory, legend label, thickness ratio); ordered by thickness. The
# cylinder carries no plate and full_D is a single body rather than a cylinder
# with a plate, so both are drawn but left off the continuation line.
CASES = [
    ('cylinder', '0', 0.0),
    ('t0.1D', '0.1', 0.1),
    ('t0.2D', '0.2', 0.2),
    ('t0.21D', '0.21', 0.21),
    ('t0.22D', '0.22', 0.22),
    ('t0.23D', '0.23', 0.23),
    ('t0.24D', '0.24', 0.24),
    ('t0.25D', '0.25', 0.25),
    ('t0.26D', '0.26', 0.26),
    ('t0.27D', '0.27', 0.27),
    ('t0.28D', '0.28', 0.28),
    ('t0.29D', '0.29', 0.29),
    ('t0.3D', '0.3', 0.3),
    ('t0.4D', '0.4', 0.4),
    ('t0.5D', '0.5', 0.5),
    ('t0.6D', '0.6', 0.6),
    ('t0.7D', '0.7', 0.7),
    ('t0.71D', '0.71', 0.71),
    ('t0.72D', '0.72', 0.72),
    ('t0.73D', '0.73', 0.73),
    ('t0.74D', '0.74', 0.74),
    ('t0.75D', '0.75', 0.75),
    ('t0.76D', '0.76', 0.76),
    ('t0.77D', '0.77', 0.77),
    ('t0.775D', '0.775', 0.775),
    ('t0.78D', '0.78', 0.78),
    ('t0.79D', '0.79', 0.79),
    ('t0.8D', '0.8', 0.8),
    ('full_D', '1.0', 1.0),
]
PLATE_FAMILY = (0.0, 1.0)      # thickness range joined by the continuation line
COLORS = plt.cm.rainbow(np.linspace(0, 1, len(CASES)))

# Nineteen cases sampled from one sequential ramp come out nearly identical
# where the thicknesses are closely spaced (0.21 to 0.29), so the top-modes
# figure uses a qualitative palette instead: neighbouring entries differ in
# hue and in lightness, which is what makes overlapping markers separable.
# tab20 minus its grey pair, which reads as washed out next to the rest, then
# tab20b, because tab20 alone runs out once the 0.71 to 0.79 refinement is
# added; black is appended last and so falls on full_D, the one case off the
# plate family.
CONTRAST_COLORS = ([colour for index, colour
                    in enumerate(plt.get_cmap('tab20').colors)
                    if index not in (14, 15)]
                   + list(plt.get_cmap('tab20b').colors)
                   )[:len(CASES) - 1] + ['#000000']
MARKER_SIZE = 45
LEADING_MARKER_SIZE = 150


def read_spectrum(filePath):
    """Read the eigenvalues of a FELiCS spectrum file.

    Parameters
    ----------
    filePath : str
        Path to the CSV file written by ``ModeCollection.export_spectrum_to_csv``.

    Returns
    -------
    list of complex
        The eigenvalues omega contained in the file.
    """
    eigenvalues = []
    with open(filePath, 'r', newline='') as spectrumFile:
        reader = csv.reader(spectrumFile)
        next(reader)
        for row in reader:
            if len(row) >= 2:
                eigenvalues.append(complex(float(row[0]), float(row[1])))
    return eigenvalues


def read_all_spectra(caseName):
    """Merge every spectrum a case has, dropping eigenvalues found twice.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    list of complex
        The distinct eigenvalues of the case, least damped first.
    """
    eigenvalues = []
    for relativePath in SPECTRUM_RELATIVE_PATHS:
        filePath = os.path.join(STUDY_ROOT, caseName, relativePath)
        if not os.path.isfile(filePath):
            continue
        for omega in read_spectrum(filePath):
            if all(abs(omega - other) > DUPLICATE_TOLERANCE
                   for other in eigenvalues):
                eigenvalues.append(omega)
    return sorted(eigenvalues, key=lambda omega: -omega.imag)


def load_cases():
    """Collect the leading modes of every case that has been solved.

    Returns
    -------
    list of dict
        One entry per case, with the growth rates and Strouhal numbers of its
        ``LEADING_MODE_COUNT`` least damped modes, sorted by growth rate.
    """
    data = []
    for caseName, label, thickness in CASES:
        ordered = read_all_spectra(caseName)
        if not ordered:
            print('skipping %s: no spectrum written yet' % caseName)
            continue

        inWindow = [omega for omega in ordered
                    if MODE_WINDOW_ST[0] <= omega.real / (2.0 * math.pi)
                    <= MODE_WINDOW_ST[1]]
        leading = inWindow[:LEADING_MODE_COUNT]

        # the leading mode is the one of the whole merged spectrum; it falling
        # outside the common window would mean the window is set too narrow
        overall = ordered[0]
        if abs(overall - leading[0]) > DUPLICATE_TOLERANCE:
            print('warning: leading mode of %s at St = %.4f lies outside the '
                  'common window' % (caseName, overall.real / (2.0 * math.pi)))

        data.append(dict(
            case=caseName,
            label=label,
            thickness=thickness,
            growthRate=np.array([omega.imag for omega in leading]),
            strouhal=np.array([omega.real / (2.0 * math.pi) for omega in leading]),
            nTotal=len(ordered),
        ))
    return data


def style_axes(axes, growthRates, strouhalNumbers, topMargin):
    """Apply the shared window, ticks and guide lines to an axes.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to style.
    growthRates, strouhalNumbers : numpy.ndarray
        All plotted values, used to size the window.
    topMargin : float
        Headroom above the highest Strouhal number, to clear the legend.
    """
    axes.axvline(0, ls='--', color='k', lw=1.2)
    axes.set_xlim(growthRates.min() - 0.02, growthRates.max() + 0.02)
    axes.set_ylim(strouhalNumbers.min() - 0.004, strouhalNumbers.max() + topMargin)

    axes.xaxis.set_major_locator(MultipleLocator(0.05))
    axes.yaxis.set_major_locator(MultipleLocator(0.01))
    axes.xaxis.set_minor_locator(AutoMinorLocator(5))
    axes.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes.tick_params(which='both', direction='in', top=True, right=True)
    axes.tick_params(which='major', length=5, width=0.8)
    axes.tick_params(which='minor', length=2.8, width=0.6)

    axes.set_xlabel(r'$\sigma^{*}$')
    axes.set_ylabel(r'$St$')
    axes.grid(True, ls=':', alpha=0.5)


def draw_continuation_line(axes, data):
    """Join the leading modes of the plate family in order of thickness.

    The cylinder and full_D are left out: neither is a cylinder carrying a
    plate of the swept thickness, so a segment reaching them would suggest
    intermediate geometries that were never computed.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to draw on.
    data : list of dict
        Case data as returned by ``load_cases``.
    """
    family = [case for case in data
              if PLATE_FAMILY[0] < case['thickness'] < PLATE_FAMILY[1]]
    family.sort(key=lambda case: case['thickness'])
    axes.plot(
        [case['growthRate'][0] for case in family],
        [case['strouhal'][0] for case in family],
        '-',
        color='0.35',
        lw=1.1,
        alpha=0.9,
        zorder=4,
        label='_nolegend_',
    )


def add_legend(axes, columns):
    """Attach the thickness legend above the data.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to attach the legend to.
    columns : int
        Number of legend columns.
    """
    legend = axes.legend(
        loc='upper left',
        framealpha=0.9,
        ncol=columns,
        columnspacing=1.0,
        handletextpad=0.4,
        borderpad=0.5,
        title='Flap thickness to cylinder diameter ratio  $t_p/D$',
    )
    legend._legend_box.align = 'left'
    legend.set_zorder(10)
    for handle in legend.legend_handles:
        handle.set_sizes([40])


def plot_all_modes(data):
    """Draw the ``LEADING_MODE_COUNT`` least damped modes of every case."""
    figure, axes = plt.subplots(figsize=(7.5, 6.0))
    for index, case in enumerate(data):
        axes.scatter(
            case['growthRate'],
            case['strouhal'],
            s=MARKER_SIZE,
            marker='o',
            facecolors=COLORS[index],
            edgecolors='none',
            linewidths=0,
            alpha=0.85,
            label=case['label'],
        )
    draw_continuation_line(axes, data)
    for index, case in enumerate(data):
        axes.scatter(
            [case['growthRate'][0]],
            [case['strouhal'][0]],
            s=LEADING_MARKER_SIZE,
            marker='o',
            facecolors=COLORS[index],
            edgecolors='none',
            linewidths=0,
            zorder=6,
        )

    growthRates = np.concatenate([case['growthRate'] for case in data])
    strouhalNumbers = np.concatenate([case['strouhal'] for case in data])
    style_axes(axes, growthRates, strouhalNumbers, 0.022)
    axes.set_title(
        'FELiCS global spectrum — %d least-damped modes per case\n'
        'large marker = leading mode, line = continuation over $t_p/D$'
        % LEADING_MODE_COUNT
    )
    add_legend(axes, 5)
    figure.tight_layout()
    figure.savefig(FIGURE_FILE_PATH)
    figure.savefig(FIGURE_FILE_PATH.replace('.pdf', '.png'), dpi=220)
    plt.close(figure)
    print('saved', FIGURE_FILE_PATH)


def plot_leading_modes(data):
    """Draw only the leading mode of every case."""
    figure, axes = plt.subplots(figsize=(7.5, 6.0))
    draw_continuation_line(axes, data)
    for index, case in enumerate(data):
        axes.scatter(
            [case['growthRate'][0]],
            [case['strouhal'][0]],
            s=LEADING_MARKER_SIZE,
            marker='o',
            facecolors=COLORS[index],
            edgecolors='none',
            linewidths=0,
            zorder=6,
            label=case['label'],
        )

    growthRates = np.array([case['growthRate'][0] for case in data])
    strouhalNumbers = np.array([case['strouhal'][0] for case in data])
    style_axes(axes, growthRates, strouhalNumbers, 0.020)
    axes.set_title(
        'FELiCS global spectrum — leading mode of each case\n'
        'line = continuation over $t_p/D$, dashed = neutral $\\sigma^{*}=0$'
    )
    for case in data:
        if case['thickness'] in PLATE_FAMILY:
            axes.annotate(
                'cylinder' if case['thickness'] == 0.0 else 'full_D',
                (case['growthRate'][0], case['strouhal'][0]),
                textcoords='offset points',
                xytext=(0, -16),
                ha='center',
                fontsize=FONT_SIZE - 1,
                color='0.25',
            )
    add_legend(axes, 5)
    figure.tight_layout()
    figure.savefig(LEADING_FIGURE_FILE_PATH)
    figure.savefig(LEADING_FIGURE_FILE_PATH.replace('.pdf', '.png'), dpi=220)
    plt.close(figure)
    print('saved', LEADING_FIGURE_FILE_PATH)


def plot_top_modes(data):
    """Draw the ``TOP_MODE_COUNT`` least damped modes of every case.

    Uses the qualitative palette and carries no continuation line, so that the
    individual cases stay separable where they crowd together.
    """
    figure, axes = plt.subplots(figsize=(7.5, 6.0))
    for index, case in enumerate(data):
        axes.scatter(
            case['growthRate'][:TOP_MODE_COUNT],
            case['strouhal'][:TOP_MODE_COUNT],
            s=MARKER_SIZE,
            marker='o',
            facecolors=CONTRAST_COLORS[index],
            edgecolors='none',
            linewidths=0,
            label=case['label'],
        )
    for index, case in enumerate(data):
        axes.scatter(
            [case['growthRate'][0]],
            [case['strouhal'][0]],
            s=LEADING_MARKER_SIZE,
            marker='o',
            facecolors=CONTRAST_COLORS[index],
            edgecolors='none',
            linewidths=0,
            zorder=6,
        )

    growthRates = np.concatenate(
        [case['growthRate'][:TOP_MODE_COUNT] for case in data])
    strouhalNumbers = np.concatenate(
        [case['strouhal'][:TOP_MODE_COUNT] for case in data])
    style_axes(axes, growthRates, strouhalNumbers, 0.022)
    axes.set_title(
        'FELiCS global spectrum — %d least-damped modes per case\n'
        'large marker = leading mode of each case' % TOP_MODE_COUNT
    )
    legend = axes.legend(
        loc='upper left',
        framealpha=0.9,
        ncol=5,
        columnspacing=1.0,
        handletextpad=0.4,
        borderpad=0.5,
        title='Flap thickness to cylinder diameter ratio  $t_p/D$',
    )
    legend._legend_box.align = 'left'
    legend.set_zorder(10)
    for handle in legend.legend_handles:
        handle.set_sizes([40])
    figure.tight_layout()
    figure.savefig(TOP_FIGURE_FILE_PATH)
    figure.savefig(TOP_FIGURE_FILE_PATH.replace('.pdf', '.png'), dpi=220)
    plt.close(figure)
    print('saved', TOP_FIGURE_FILE_PATH)


def neutral_thickness(data):
    """Interpolate the thickness at which the leading growth rate changes sign.

    Parameters
    ----------
    data : list of dict
        Case data as returned by ``load_cases``.

    Returns
    -------
    float or None
        The critical thickness ratio, or None if no sign change is bracketed
        within the plate family.
    """
    family = [case for case in data
              if PLATE_FAMILY[0] < case['thickness'] < PLATE_FAMILY[1]]
    family.sort(key=lambda case: case['thickness'])
    for lower, upper in zip(family, family[1:]):
        if lower['growthRate'][0] > 0.0 >= upper['growthRate'][0]:
            span = lower['growthRate'][0] - upper['growthRate'][0]
            weight = lower['growthRate'][0] / span
            return (lower['thickness']
                    + weight * (upper['thickness'] - lower['thickness']))
    return None


def plot_modes_against_thickness(data, quantity, label, filePath, title):
    """Draw the ``TOP_MODE_COUNT`` least damped modes against plate thickness.

    One series per mode rank. As in the leading-mode figures the cylinder and
    full_D are drawn but not joined, since neither is a cylinder carrying a
    plate of the swept thickness.

    Parameters
    ----------
    data : list of dict
        Case data as returned by ``load_cases``.
    quantity : str
        Key of the value to plot, 'growthRate' or 'strouhal'.
    label : str
        Axis label for that quantity.
    filePath : str
        Path of the PDF to write; the PNG is written alongside it.
    title : str
        Figure title.
    """
    family = sorted((case for case in data
                     if PLATE_FAMILY[0] < case['thickness'] < PLATE_FAMILY[1]),
                    key=lambda case: case['thickness'])
    ends = [case for case in data if case['thickness'] in PLATE_FAMILY]

    figure, axes = plt.subplots(figsize=(7.5, 5.2))
    for rank in range(TOP_MODE_COUNT):
        joined = [case for case in family if len(case[quantity]) > rank]
        axes.plot(
            [case['thickness'] for case in joined],
            [case[quantity][rank] for case in joined],
            '-',
            marker=MODE_SERIES_MARKERS[rank],
            color=MODE_SERIES_COLORS[rank],
            markersize=5,
            lw=1.1,
            alpha=0.9,
            label='mode %d%s' % (rank + 1, ' (leading)' if rank == 0 else ''),
        )
        loose = [case for case in ends if len(case[quantity]) > rank]
        axes.plot(
            [case['thickness'] for case in loose],
            [case[quantity][rank] for case in loose],
            linestyle='none',
            marker=MODE_SERIES_MARKERS[rank],
            markerfacecolor='none',
            markeredgecolor=MODE_SERIES_COLORS[rank],
            markeredgewidth=1.4,
            markersize=8,
            label='_nolegend_',
        )

    if quantity == 'growthRate':
        axes.axhline(0.0, ls='--', color='k', lw=1.2)

    axes.set_xlabel(r'$t_p/D$')
    axes.set_ylabel(label)
    axes.set_title(title)
    axes.set_xlim(-0.04, 1.04)
    axes.xaxis.set_major_locator(MultipleLocator(0.1))
    axes.xaxis.set_minor_locator(AutoMinorLocator(5))
    axes.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes.tick_params(which='both', direction='in', top=True, right=True)
    axes.tick_params(which='major', length=5, width=0.8)
    axes.tick_params(which='minor', length=2.8, width=0.6)
    axes.grid(True, ls=':', alpha=0.5)
    axes.legend(
        loc='best',
        framealpha=0.95,
        title='open markers: cylinder ($t_p/D=0$) and full_D ($t_p/D=1$)',
    )
    figure.tight_layout()
    figure.savefig(filePath)
    figure.savefig(filePath.replace('.pdf', '.png'), dpi=220)
    plt.close(figure)
    print('saved', filePath)


def bracketing_cases(data):
    """Return the thickest unstable and the thinnest stable case around neutral.

    Parameters
    ----------
    data : list of dict
        Case data as returned by ``load_cases``.

    Returns
    -------
    tuple of dict or None
        (last unstable, first stable) within the plate family, or None if the
        leading growth rate never changes sign.
    """
    family = [case for case in data
              if PLATE_FAMILY[0] < case['thickness'] < PLATE_FAMILY[1]]
    family.sort(key=lambda case: case['thickness'])
    for lower, upper in zip(family, family[1:]):
        if lower['growthRate'][0] > 0.0 >= upper['growthRate'][0]:
            return lower, upper
    return None


def mark_transition(axes, data, critical):
    """Mark the stable/unstable transition and zoom into it with an inset.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes carrying the growth-rate curve.
    data : list of dict
        Case data as returned by ``load_cases``.
    critical : float or None
        Interpolated neutral thickness, only used to draw it inside the inset.
    """
    bracket = bracketing_cases(data)
    if bracket is None:
        return
    unstable, stable = bracket

    # the transition spans a few thousandths of sigma*, invisible next to the
    # bare cylinder at +0.16, so the marked points are repeated in an inset
    inset = axes.inset_axes([0.40, 0.20, 0.52, 0.40])
    family = sorted((case for case in data
                     if 0.15 < case['thickness'] < 0.35),
                    key=lambda case: case['thickness'])
    inset.axhspan(0.0, 1.0, color='#d62728', alpha=0.07, zorder=0)
    inset.axhline(0.0, ls='--', color='k', lw=1.0)
    inset.plot(
        [case['thickness'] for case in family],
        [case['growthRate'][0] for case in family],
        '-o',
        color=PLATE_COLOR,
        markersize=5,
        lw=1.2,
    )
    if critical is not None:
        inset.axvline(critical, ls=':', color='0.4', lw=1.0)

    for case, colour, state in ((unstable, '#d62728', 'unstable'),
                                (stable, '#2ca02c', 'stable')):
        for target in (axes, inset):
            target.plot(
                [case['thickness']],
                [case['growthRate'][0]],
                'o',
                markersize=11 if target is inset else 9,
                markerfacecolor='none',
                markeredgecolor=colour,
                markeredgewidth=2.0,
                zorder=8,
            )
        inset.annotate(
            '$t_p/D=%s$\n%s  $\\sigma^{*}=%+.4f$'
            % (case['label'], state, case['growthRate'][0]),
            (case['thickness'], case['growthRate'][0]),
            textcoords='offset points',
            xytext=(6, 14) if state == 'unstable' else (6, -26),
            fontsize=FONT_SIZE - 2,
            color=colour,
        )

    inset.set_ylim(-0.035, 0.020)
    inset.tick_params(which='both', direction='in', labelsize=FONT_SIZE - 2)
    inset.grid(True, ls=':', alpha=0.5)
    inset.set_title('transition, zoomed', fontsize=FONT_SIZE - 2)
    axes.indicate_inset_zoom(inset, edgecolor='0.5')


def plot_against_thickness(data, quantity, label, filePath, title):
    """Draw one leading-mode quantity against the plate thickness ratio.

    Parameters
    ----------
    data : list of dict
        Case data as returned by ``load_cases``.
    quantity : str
        Key of the value to plot, 'growthRate' or 'strouhal'.
    label : str
        Axis label for that quantity.
    filePath : str
        Path of the PDF to write; the PNG is written alongside it.
    title : str
        Figure title.
    """
    family = sorted((case for case in data
                     if PLATE_FAMILY[0] < case['thickness'] < PLATE_FAMILY[1]),
                    key=lambda case: case['thickness'])
    ends = [case for case in data if case['thickness'] in PLATE_FAMILY]

    figure, axes = plt.subplots(figsize=(7.0, 5.0))
    axes.plot(
        [case['thickness'] for case in family],
        [case[quantity][0] for case in family],
        '-o',
        color=PLATE_COLOR,
        markersize=6,
        lw=1.4,
        label='cylinder + splitter plate',
    )
    for case in ends:
        isCylinder = case['thickness'] == PLATE_FAMILY[0]
        axes.plot(
            [case['thickness']],
            [case[quantity][0]],
            's' if isCylinder else 'D',
            color=CYLINDER_COLOR if isCylinder else FULL_BODY_COLOR,
            markersize=8,
            label='cylinder, no plate' if isCylinder else 'full_D, single body',
        )

    values = [case[quantity][0] for case in data]
    lowerLimit = min(values) - 0.06 * (max(values) - min(values))
    upperLimit = max(values) + 0.10 * (max(values) - min(values))

    if quantity == 'growthRate':
        # shade the unstable half-plane without letting the span set the limits
        axes.axhspan(0.0, upperLimit, color='#d62728', alpha=0.07, zorder=0)
        axes.set_ylim(lowerLimit, upperLimit)
        axes.axhline(0.0, ls='--', color='k', lw=1.2)
        axes.annotate(
            'unstable', (0.0, 0.0), xycoords=('axes fraction', 'data'),
            textcoords='offset points', xytext=(6, 5), ha='left',
            fontsize=FONT_SIZE - 1, color='#d62728',
        )
        axes.annotate(
            'stable', (0.0, 0.0), xycoords=('axes fraction', 'data'),
            textcoords='offset points', xytext=(6, -14), ha='left',
            fontsize=FONT_SIZE - 1, color='#2ca02c',
        )
        critical = neutral_thickness(data)
        if critical is not None:
            axes.axvline(critical, ls=':', color='0.4', lw=1.1)
            axes.annotate(
                r'neutral at $t_p/D \approx %.3f$' % critical,
                (critical, 0.0),
                textcoords='offset points',
                xytext=(-8, -20),
                ha='right',
                fontsize=FONT_SIZE - 1,
                color='0.25',
            )
        mark_transition(axes, data, critical)

    axes.set_xlabel(r'$t_p/D$')
    axes.set_ylabel(label)
    axes.set_title(title)
    axes.set_xlim(-0.04, 1.04)
    axes.xaxis.set_major_locator(MultipleLocator(0.1))
    axes.xaxis.set_minor_locator(AutoMinorLocator(5))
    axes.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes.tick_params(which='both', direction='in', top=True, right=True)
    axes.tick_params(which='major', length=5, width=0.8)
    axes.tick_params(which='minor', length=2.8, width=0.6)
    axes.grid(True, ls=':', alpha=0.5)
    axes.legend(loc='upper right', framealpha=0.95)
    figure.tight_layout()
    figure.savefig(filePath)
    figure.savefig(filePath.replace('.pdf', '.png'), dpi=220)
    plt.close(figure)
    print('saved', filePath)


def main():
    """Draw the figures and report the leading mode of every case."""
    plt.rcParams.update({
        'font.size': FONT_SIZE,
        'axes.titlesize': FONT_SIZE,
        'axes.labelsize': FONT_SIZE,
        'xtick.labelsize': FONT_SIZE,
        'ytick.labelsize': FONT_SIZE,
        'legend.fontsize': FONT_SIZE,
        'legend.title_fontsize': FONT_SIZE,
    })

    data = load_cases()
    if not data:
        raise SystemExit('no spectrum.csv found under %s' % STUDY_ROOT)

    plot_all_modes(data)
    plot_leading_modes(data)
    plot_top_modes(data)
    plot_against_thickness(
        data,
        'strouhal',
        r'$St$',
        STROUHAL_FIGURE_FILE_PATH,
        'Leading-mode Strouhal number versus plate thickness',
    )
    plot_against_thickness(
        data,
        'growthRate',
        r'$\sigma^{*}$',
        GROWTH_FIGURE_FILE_PATH,
        'Leading-mode growth rate versus plate thickness',
    )
    plot_modes_against_thickness(
        data,
        'strouhal',
        r'$St$',
        STROUHAL_TOP_FIGURE_FILE_PATH,
        'Strouhal number of the %d least-damped modes versus plate thickness'
        % TOP_MODE_COUNT,
    )
    plot_modes_against_thickness(
        data,
        'growthRate',
        r'$\sigma^{*}$',
        GROWTH_TOP_FIGURE_FILE_PATH,
        'Growth rate of the %d least-damped modes versus plate thickness'
        % TOP_MODE_COUNT,
    )

    print('\n%10s  %8s  %10s  %8s  %7s  %s'
          % ('case', 'tp/D', 'sigma*', 'St', 'n modes', 'state'))
    for case in data:
        print('%10s  %8.3f  %+10.5f  %8.5f  %7d  %s'
              % (case['case'], case['thickness'], case['growthRate'][0],
                 case['strouhal'][0], case['nTotal'],
                 'UNSTABLE' if case['growthRate'][0] > 0 else 'stable'))


if __name__ == '__main__':
    main()
