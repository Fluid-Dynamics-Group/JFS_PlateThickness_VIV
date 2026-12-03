#!/usr/bin/env python3
"""Draw the DMD spectrum of the DNS in the style of the FELiCS spectrum figure.

The figure shows the four highest-energy modes of every case as filled circles
in the plane of growth rate against Strouhal number, with the mode the
comparison uses drawn larger. Only the half plane ``St >= 0`` is drawn: a DMD
mode and its complex conjugate are one physical mode, so the negative-frequency
half would only mirror the figure.

Everything is non-dimensional, with the same conversion the comparison uses:
``sigma* = sigma D / U`` and ``St = f D / U``, so the axes can be read directly
against ``FELiCS_frequency_vs_growthrate_top4.png``.

Usage
-----
``python PlotDmdSpectrum.py``  (writes the PNG and the PDF into the study root)
"""

# Standard libraries
import os

# Third-party libraries
import matplotlib
import numpy as np

matplotlib.use('Agg')

# Third-party libraries
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

# Local Libraries and methods
from compare_dmd_vs_lsa import (
    FREQUENCY_FLOOR,
    PAIRED_CASES,
    TIME_SCALE,
    read_dmd_spectrum,
    select_dmd_mode,
)
from make_cases import STUDY_DIRECTORY

OUTPUT_STEM = os.path.join(STUDY_DIRECTORY, 'DMD_frequency_vs_growthrate_top4')

# Number of modes drawn per case, ranked by energy.
MODE_COUNT = 4

MARKER_SIZE = 55
LEADING_MARKER_SIZE = 190

# The full window holds the highest-energy mode of every case, including the
# strongly damped one of the 0.4 D case at sigma* = -0.76. A few of the weaker
# retained modes sit at St > 0.45 and are clipped, as in the earlier version of
# this figure.
X_LIMITS = (-0.82, 0.12)
Y_LIMITS = (-0.012, 0.46)

# The shedding band, where every mode that the comparison actually uses sits
# except the strongly damped one of the 0.4 D case. Drawn as a second panel,
# because in the full window this cluster is a quarter of the axis wide.
ZOOM_X_LIMITS = (-0.19, 0.08)
ZOOM_Y_LIMITS = (-0.006, 0.175)

# tab20 without its grey pair, which washes out next to the other hues; the
# same palette the FELiCS top-modes figure uses, so the two can be read side by
# side.
CONTRAST_COLORS = [colour for index, colour
                   in enumerate(plt.get_cmap('tab20').colors)
                   if index not in (14, 15)]


def load_cases():
    """Collect the modes of every paired case that are drawn.

    Returns
    -------
    list of dict
        One entry per case, with the growth rates and Strouhal numbers of its
        highest-energy oscillatory modes and of the mode the comparison selects.
    """
    data = []
    for label, _, caseTag, thickness in PAIRED_CASES:
        growthRates, frequencies, amplitudes = read_dmd_spectrum(caseTag)

        # One half of every complex-conjugate pair, ranked by energy.
        oscillatory = [
            (growth, frequency, amplitude)
            for growth, frequency, amplitude
            in zip(growthRates, frequencies, amplitudes)
            if frequency > FREQUENCY_FLOOR
        ]
        oscillatory.sort(key=lambda mode: -mode[2])
        kept = oscillatory[:MODE_COUNT]

        selectedGrowth, selectedFrequency, rule = select_dmd_mode(
            growthRates, frequencies, amplitudes
        )
        data.append(dict(
            label=label,
            thickness=thickness,
            rule=rule,
            growthRate=np.array([mode[0] * TIME_SCALE for mode in kept]),
            strouhal=np.array([mode[1] * TIME_SCALE for mode in kept]),
            selectedGrowthRate=selectedGrowth * TIME_SCALE,
            selectedStrouhal=selectedFrequency * TIME_SCALE,
        ))
    return data


def style_axes(axes, xLimits, yLimits, xStep, yStep):
    """Apply the window, the inward ticks and the guide lines.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to style.
    xLimits, yLimits : tuple of float
        Window of the axes.
    xStep, yStep : float
        Spacing of the major ticks; each interval is split into five.
    """
    axes.axvline(0.0, ls='--', color='k', lw=1.2)
    axes.axhline(0.0, color='0.6', lw=0.8)
    axes.set_xlim(*xLimits)
    axes.set_ylim(*yLimits)

    axes.xaxis.set_major_locator(MultipleLocator(xStep))
    axes.yaxis.set_major_locator(MultipleLocator(yStep))
    axes.xaxis.set_minor_locator(AutoMinorLocator(5))
    axes.yaxis.set_minor_locator(AutoMinorLocator(5))
    axes.tick_params(which='both', direction='in', top=True, right=True,
                     labelsize=11)
    axes.tick_params(which='major', length=5, width=0.8)
    axes.tick_params(which='minor', length=2.8, width=0.6)
    axes.grid(True, which='major', ls=':', lw=0.6, color='0.8')

    axes.set_xlabel(r'$\sigma^{*}$', fontsize=13)
    axes.set_ylabel(r'$St$', fontsize=13)


def main():
    """Draw the figure and write it as PNG and PDF."""
    data = load_cases()

    figure, axesGrid = plt.subplots(1, 2, figsize=(13.5, 6.4))
    for axes in axesGrid:
        for index, record in enumerate(data):
            colour = CONTRAST_COLORS[index % len(CONTRAST_COLORS)]
            axes.scatter(
                record['growthRate'], record['strouhal'],
                s=MARKER_SIZE, marker='o', color=colour,
                edgecolors='none', zorder=3,
            )
            axes.scatter(
                [record['selectedGrowthRate']], [record['selectedStrouhal']],
                s=LEADING_MARKER_SIZE, marker='o', color=colour,
                edgecolors='none', zorder=4, label=record['label'],
            )

    style_axes(axesGrid[0], X_LIMITS, Y_LIMITS, 0.1, 0.05)
    style_axes(axesGrid[1], ZOOM_X_LIMITS, ZOOM_Y_LIMITS, 0.05, 0.025)
    axesGrid[0].set_title('(a) full spectrum', fontsize=12)
    axesGrid[1].set_title('(b) shedding band', fontsize=12)

    # Frame in the full panel the window the second panel enlarges.
    axesGrid[0].add_patch(Rectangle(
        (ZOOM_X_LIMITS[0], ZOOM_Y_LIMITS[0]),
        ZOOM_X_LIMITS[1] - ZOOM_X_LIMITS[0],
        ZOOM_Y_LIMITS[1] - ZOOM_Y_LIMITS[0],
        fill=False, edgecolor='0.35', lw=1.0, ls='-', zorder=5,
    ))

    handles, labels = axesGrid[0].get_legend_handles_labels()
    figure.legend(
        handles, labels,
        title=r'Flap thickness to cylinder diameter ratio  $t_p/D$',
        ncol=9, loc='lower center', fontsize=11, title_fontsize=11,
        handletextpad=0.4, columnspacing=1.0, framealpha=0.95,
    )
    figure.suptitle(
        'DMD spectrum of the DNS - %d highest-energy modes per case; '
        'large marker = mode compared with the linear stability analysis'
        % MODE_COUNT,
        fontsize=13,
    )
    figure.tight_layout(rect=[0, 0.10, 1, 0.95])

    figure.savefig(OUTPUT_STEM + '.png', dpi=200)
    figure.savefig(OUTPUT_STEM + '.pdf')
    plt.close(figure)
    print('Written %s.png and %s.pdf' % (OUTPUT_STEM, OUTPUT_STEM))


if __name__ == '__main__':
    main()
