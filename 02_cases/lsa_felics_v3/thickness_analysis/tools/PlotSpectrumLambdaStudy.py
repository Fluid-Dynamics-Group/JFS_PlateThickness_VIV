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
"""Study-wide figures of the spectra in the lambda (growth-rate) convention.

Draws what the omega-convention figures of ``PlotSpectrumAllCases`` cannot show
directly: the complex lambda plane itself, in which stability is decided by the
horizontal axis. Four figures are written at the top of the study, plus one
per-case scatter under every case directory.

The eigenvalues come from ``convert_spectra_to_lambda``, i.e. from the spectra
already on disk rotated by lambda = -j*omega; no case is solved again.

    python tools/PlotSpectrumLambdaStudy.py
"""

# Standard libraries
import math
import os

# Third party libraries
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

# Local Libraries and methods
from convert_spectra_to_lambda import (
    DUPLICATE_TOLERANCE,
    STUDY_ROOT,
    case_parameter,
    read_spectrum,
    rotate_to_lambda,
)
from PlotSpectrumAllCases import CASES, CONTRAST_COLORS

REYNOLDS_CASES = [
    ('cylinder_Re44', 44.0),
    ('cylinder_Re46', 46.0),
    ('cylinder_Re47', 47.0),
    ('cylinder_Re48', 48.0),
    ('cylinder_Re50', 50.0),
    ('cylinder_Re75', 75.0),
    ('cylinder_Re100', 100.0),
    ('cylinder_Re125', 125.0),
]

SURFACE_COLOR = '#fcfcfb'
TEXT_PRIMARY_COLOR = '#0b0b0b'
TEXT_SECONDARY_COLOR = '#52514e'
DAMPED_COLOR = '#2a78d6'
UNSTABLE_COLOR = '#eb6834'

FONT_SIZE = 10

# Only the band the single-shift cases actually cover is comparable between
# cases, the same window PlotSpectrumAllCases uses for its per-case modes.
MODE_WINDOW_ST = (0.08, 0.15)
MODES_PER_CASE = 5


def read_case_spectrum(caseName):
    """Return the distinct eigenvalues of a case in the lambda convention.

    Every analysis directory of the case is merged, because shift-invert only
    returns the eigenvalues nearest its shift and several cases were run with a
    second, wider shift.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    list of complex
        The eigenvalues, largest growth rate first.
    """
    caseDirectory = os.path.join(STUDY_ROOT, caseName)
    eigenvalues = []
    for root, directories, files in os.walk(caseDirectory):
        if 'spectrum.csv' not in files:
            continue
        header, rows = read_spectrum(os.path.join(root, 'spectrum.csv'))
        if not header:
            continue
        isLambdaFile = header[0].startswith('lambda')
        for row in rows:
            eigenvalue = complex(row[0], row[1])
            if not isLambdaFile:
                eigenvalue = rotate_to_lambda(eigenvalue)
            if all(abs(eigenvalue - other) > DUPLICATE_TOLERANCE
                   for other in eigenvalues):
                eigenvalues.append(eigenvalue)
    return sorted(eigenvalues, key=lambda value: -value.real)


def style_lambda_axes(axes, title, xLabel=None):
    """Apply the shared styling of the lambda-plane figures to an axes.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to style.
    title : str
        Title drawn above the axes, left aligned.
    xLabel : str, optional
        Label of the growth-rate axis. A default naming the stability rule is
        used when omitted.
    """
    axes.set_facecolor(SURFACE_COLOR)
    axes.grid(True, ls=':', alpha=0.5)
    axes.set_axisbelow(True)
    axes.tick_params(which='both', direction='in', top=True, right=True)
    axes.xaxis.set_minor_locator(AutoMinorLocator(5))
    axes.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes.set_xlabel(
        xLabel if xLabel is not None
        else r'$\lambda_r$  (growth rate)  -  right of the dashed line the mode grows',
        fontsize=FONT_SIZE + 1,
    )
    axes.set_ylabel(r'$\lambda_i$  (frequency)', fontsize=FONT_SIZE + 1)
    axes.set_title(title, fontsize=FONT_SIZE + 3, loc='left', pad=12)


def shade_growing_half_plane(axes):
    """Tint the half-plane in which modes grow, once the limits are fixed.

    ``axvspan`` takes data coordinates, so it has to be drawn after the data
    have set the limits or it stretches the axis.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to draw on.
    """
    # A fully damped case would otherwise be framed entirely left of the
    # boundary, hiding the very thing the lambda plane is drawn to show: how far
    # the spectrum sits from neutral stability.
    xLimits = axes.get_xlim()
    span = xLimits[1] - xLimits[0]
    xLimits = (
        min(xLimits[0], -0.03 * span),
        max(xLimits[1], 0.03 * span),
    )
    axes.set_xlim(xLimits)
    axes.axvline(0.0, ls='--', color=TEXT_SECONDARY_COLOR, lw=1.2, zorder=1)
    axes.axvspan(
        0.0,
        xLimits[1],
        facecolor=UNSTABLE_COLOR,
        alpha=0.05,
        zorder=0,
    )
    axes.set_xlim(xLimits)


def plot_case_spectrum(caseName, label, parameterText):
    """Write the lambda-plane scatter of one case.

    Parameters
    ----------
    caseName : str
        Directory name of the case.
    label : str
        Short label of the case, used in the title.
    parameterText : str
        Description of the swept parameter, e.g. 'h/D = 0.25'.

    Returns
    -------
    str or None
        Path of the figure written, or None if the case holds no spectrum.
    """
    eigenvalues = read_case_spectrum(caseName)
    if not eigenvalues:
        return None

    damped = [value for value in eigenvalues if value.real <= 0.0]
    growing = [value for value in eigenvalues if value.real > 0.0]
    leading = eigenvalues[0]

    figure, axes = plt.subplots(figsize=(8.0, 5.6))
    figure.patch.set_facecolor(SURFACE_COLOR)

    axes.scatter(
        [value.real for value in damped],
        [value.imag for value in damped],
        s=34,
        facecolor=DAMPED_COLOR,
        edgecolor=SURFACE_COLOR,
        linewidth=0.8,
        label='damped (%d)' % len(damped),
        zorder=2,
    )
    if growing:
        axes.scatter(
            [value.real for value in growing],
            [value.imag for value in growing],
            s=58,
            facecolor=UNSTABLE_COLOR,
            edgecolor=SURFACE_COLOR,
            linewidth=1.0,
            label='growing (%d)' % len(growing),
            zorder=3,
        )
    axes.scatter(
        [leading.real],
        [leading.imag],
        s=210,
        facecolor='none',
        edgecolor=UNSTABLE_COLOR if leading.real > 0.0 else DAMPED_COLOR,
        linewidth=1.6,
        label='leading mode',
        zorder=4,
    )

    style_lambda_axes(
        axes,
        '%s  -  %s  -  global spectrum (lambda convention)'
        % (caseName, parameterText),
    )
    shade_growing_half_plane(axes)

    axes.annotate(
        r'$\lambda = %.4f %+.4f\,\mathrm{i}$' % (leading.real, leading.imag)
        + '\n'
        + r'growth $%+.4f$,  St $= %.4f$'
        % (leading.real, abs(leading.imag) / (2.0 * math.pi)),
        xy=(0.985, 0.03),
        xycoords='axes fraction',
        ha='right',
        va='bottom',
        fontsize=FONT_SIZE,
        color=TEXT_PRIMARY_COLOR,
        bbox=dict(
            boxstyle='round,pad=0.45',
            facecolor=SURFACE_COLOR,
            edgecolor='#d5d4cf',
        ),
        zorder=6,
    )
    axes.legend(loc='upper left', fontsize=FONT_SIZE, framealpha=0.95)

    figure.tight_layout()
    figurePath = os.path.join(STUDY_ROOT, caseName, 'spectrum_lambda.png')
    figure.savefig(figurePath, dpi=160, facecolor=SURFACE_COLOR)
    plt.close(figure)
    return figurePath


def plot_lambda_plane_all_cases():
    """Write the lambda plane holding the leading modes of every thickness.

    Returns
    -------
    str
        Path of the figure written, without extension.
    """
    figure, axes = plt.subplots(figsize=(9.0, 6.4))
    figure.patch.set_facecolor(SURFACE_COLOR)

    for index, (caseName, label, thickness) in enumerate(CASES):
        eigenvalues = read_case_spectrum(caseName)
        if not eigenvalues:
            continue
        inWindow = [
            value for value in eigenvalues
            if MODE_WINDOW_ST[0] <= abs(value.imag) / (2.0 * math.pi)
            <= MODE_WINDOW_ST[1]
        ][:MODES_PER_CASE]
        if not inWindow:
            continue

        colour = CONTRAST_COLORS[index % len(CONTRAST_COLORS)]
        axes.scatter(
            [value.real for value in inWindow[1:]],
            [value.imag for value in inWindow[1:]],
            s=26,
            color=colour,
            alpha=0.55,
            edgecolor='none',
            zorder=2,
        )
        axes.scatter(
            [inWindow[0].real],
            [inWindow[0].imag],
            s=110,
            color=colour,
            edgecolor='k',
            linewidth=0.6,
            label=label,
            zorder=3,
        )

    style_lambda_axes(
        axes,
        'Splitter-plate thickness sweep at Re = 150  -  lambda plane',
    )
    shade_growing_half_plane(axes)
    axes.legend(
        title=r'$h/D$',
        loc='center left',
        bbox_to_anchor=(1.01, 0.5),
        fontsize=FONT_SIZE - 1,
        title_fontsize=FONT_SIZE,
        ncol=2,
        frameon=False,
    )

    basePath = os.path.join(STUDY_ROOT, 'FELiCS_lambda_plane_allcases')
    figure.savefig(
        basePath + '.png',
        dpi=170,
        facecolor=SURFACE_COLOR,
        bbox_inches='tight',
    )
    figure.savefig(basePath + '.pdf', facecolor=SURFACE_COLOR, bbox_inches='tight')
    plt.close(figure)
    return basePath


def plot_lambda_plane_reynolds():
    """Write the lambda plane of the Reynolds sweep of the bare cylinder.

    Returns
    -------
    str
        Path of the figure written, without extension.
    """
    figure, axes = plt.subplots(figsize=(8.4, 5.8))
    figure.patch.set_facecolor(SURFACE_COLOR)

    colours = plt.cm.viridis(np.linspace(0.05, 0.9, len(REYNOLDS_CASES)))
    leadingModes = []
    for index, (caseName, reynolds) in enumerate(REYNOLDS_CASES):
        eigenvalues = read_case_spectrum(caseName)
        if not eigenvalues:
            continue
        leading = eigenvalues[0]
        leadingModes.append((reynolds, leading))
        axes.scatter(
            [leading.real],
            [leading.imag],
            s=120,
            color=colours[index],
            edgecolor='k',
            linewidth=0.6,
            label='%g' % reynolds,
            zorder=3,
        )

    if leadingModes:
        axes.plot(
            [value.real for reynolds, value in leadingModes],
            [value.imag for reynolds, value in leadingModes],
            color=TEXT_SECONDARY_COLOR,
            lw=1.0,
            alpha=0.6,
            zorder=2,
        )

    style_lambda_axes(
        axes,
        'Bare cylinder Reynolds sweep  -  leading mode in the lambda plane',
    )
    shade_growing_half_plane(axes)
    axes.legend(
        title=r'$Re$',
        loc='center left',
        bbox_to_anchor=(1.01, 0.5),
        fontsize=FONT_SIZE,
        title_fontsize=FONT_SIZE,
        frameon=False,
    )

    basePath = os.path.join(STUDY_ROOT, 'FELiCS_lambda_plane_reynolds')
    figure.savefig(
        basePath + '.png',
        dpi=170,
        facecolor=SURFACE_COLOR,
        bbox_inches='tight',
    )
    figure.savefig(basePath + '.pdf', facecolor=SURFACE_COLOR, bbox_inches='tight')
    plt.close(figure)
    return basePath


def plot_growth_rate_against_thickness():
    """Write the growth rate of the leading mode against plate thickness.

    Returns
    -------
    str
        Path of the figure written, without extension.
    """
    points = []
    for caseName, label, thickness in CASES:
        eigenvalues = read_case_spectrum(caseName)
        if not eigenvalues:
            continue
        points.append((thickness, eigenvalues[0], caseName))

    points.sort(key=lambda entry: entry[0])
    thicknesses = np.array([entry[0] for entry in points])
    growthRates = np.array([entry[1].real for entry in points])
    strouhalNumbers = np.array(
        [abs(entry[1].imag) / (2.0 * math.pi) for entry in points]
    )

    figure, axes = plt.subplots(
        2,
        1,
        figsize=(8.6, 7.6),
        sharex=True,
        gridspec_kw=dict(height_ratios=[1.25, 1.0], hspace=0.12),
    )
    figure.patch.set_facecolor(SURFACE_COLOR)

    for axis in axes:
        axis.set_facecolor(SURFACE_COLOR)
        axis.grid(True, ls=':', alpha=0.5)
        axis.set_axisbelow(True)
        axis.tick_params(which='both', direction='in', top=True, right=True)
        axis.xaxis.set_minor_locator(AutoMinorLocator(5))
        axis.yaxis.set_minor_locator(AutoMinorLocator(5))

    # the neutral line separates growing from decaying leading modes, which in
    # this convention is the zero of the plotted quantity itself
    axes[0].axhline(0.0, ls='--', color=TEXT_SECONDARY_COLOR, lw=1.2, zorder=1)
    axes[0].fill_between(
        [thicknesses.min() - 0.05, thicknesses.max() + 0.05],
        0.0,
        growthRates.max() + 0.03,
        facecolor=UNSTABLE_COLOR,
        alpha=0.05,
        zorder=0,
    )
    axes[0].plot(
        thicknesses,
        growthRates,
        color=TEXT_SECONDARY_COLOR,
        lw=1.0,
        alpha=0.7,
        zorder=2,
    )
    axes[0].scatter(
        thicknesses,
        growthRates,
        s=58,
        c=[UNSTABLE_COLOR if value > 0.0 else DAMPED_COLOR
           for value in growthRates],
        edgecolor='k',
        linewidth=0.5,
        zorder=3,
    )
    axes[0].set_xlim(thicknesses.min() - 0.05, thicknesses.max() + 0.05)
    axes[0].set_ylim(growthRates.min() - 0.02, growthRates.max() + 0.03)
    axes[0].set_ylabel(r'$\lambda_r$  (growth rate)', fontsize=FONT_SIZE + 1)
    axes[0].set_title(
        'Leading mode against plate thickness at Re = 150  (lambda convention)',
        fontsize=FONT_SIZE + 3,
        loc='left',
        pad=12,
    )

    axes[1].plot(
        thicknesses,
        strouhalNumbers,
        color=TEXT_SECONDARY_COLOR,
        lw=1.0,
        alpha=0.7,
        zorder=2,
    )
    axes[1].scatter(
        thicknesses,
        strouhalNumbers,
        s=58,
        c=[UNSTABLE_COLOR if value > 0.0 else DAMPED_COLOR
           for value in growthRates],
        edgecolor='k',
        linewidth=0.5,
        zorder=3,
    )
    axes[1].set_ylabel(r'$St = |\lambda_i| / 2\pi$', fontsize=FONT_SIZE + 1)
    axes[1].set_xlabel(r'$h/D$', fontsize=FONT_SIZE + 1)
    axes[1].xaxis.set_major_locator(MultipleLocator(0.1))

    figure.tight_layout()
    basePath = os.path.join(STUDY_ROOT, 'FELiCS_lambda_growthrate_vs_thickness')
    figure.savefig(basePath + '.png', dpi=170, facecolor=SURFACE_COLOR)
    figure.savefig(basePath + '.pdf', facecolor=SURFACE_COLOR)
    plt.close(figure)
    return basePath


def main():
    """Write every lambda-convention figure of the study."""

    written = []
    for caseName, label, thickness in CASES:
        figurePath = plot_case_spectrum(
            caseName,
            label,
            'h/D = %g' % thickness,
        )
        if figurePath is not None:
            written.append(figurePath)

    for caseName, reynolds in REYNOLDS_CASES:
        figurePath = plot_case_spectrum(
            caseName,
            '%g' % reynolds,
            'Re = %g' % reynolds,
        )
        if figurePath is not None:
            written.append(figurePath)

    # Two cases that carry a spectrum but are left out of the sweep table of
    # PlotSpectrumAllCases: the plate of zero meshed thickness, which would sit
    # on top of the bare cylinder at h/D = 0, and the mesh-convergence twin of
    # t0.2D. Both still deserve their own spectrum figure.
    for caseName, label, parameterText in [
        ('thin', 'thin', 'thin plate, h/D = 0'),
        ('t0.2D_r1.5', '0.2 refined', 'h/D = 0.2, mesh x1.5'),
    ]:
        figurePath = plot_case_spectrum(caseName, label, parameterText)
        if figurePath is not None:
            written.append(figurePath)

    print('Wrote %d per-case spectra.' % len(written))
    print('Wrote %s.{png,pdf}' % plot_lambda_plane_all_cases())
    print('Wrote %s.{png,pdf}' % plot_lambda_plane_reynolds())
    print('Wrote %s.{png,pdf}' % plot_growth_rate_against_thickness())


if __name__ == '__main__':
    main()
