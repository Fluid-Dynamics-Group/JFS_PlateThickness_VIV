#!/usr/bin/env python3
"""Compare FELiCS with the DMD of the DNS without converting between them.

``compare_dmd_vs_lsa.py`` maps the DNS onto the FELiCS convention with
``omega_i = sigma D / U`` and ``omega_r = 2 pi f D / U``. That conversion is
exact only if the two studies share the length and velocity scale, which they
do not: the DNS runs in metres with ``D = 0.1 m`` at ``Re = 151.5`` in a domain
confined to ten diameters, while FELiCS solves a non-dimensional problem with
``D = 1`` at ``Re = 150`` in a domain a hundred diameters wide. Every
disagreement in the converted table therefore mixes a physical difference with
a difference of scaling.

This report avoids the conversion altogether. Each study is reported in the
units it was computed in, and the two are compared only through quantities that
no rescaling of length or time can change:

* the ratio ``omega_i / omega_r = sigma / (2 pi f)``, the growth per radian of
  the oscillation, which is invariant under any choice of ``D`` and ``U``;
* the growth over one shedding period, ``sigma / f``, which is that ratio times
  ``2 pi``, i.e. how many e-foldings a shedding cycle produces;
* the sign of the growth rate, that is whether the two agree on stability;
* the trend with thickness of the frequency and of the growth rate, each
  normalised by its own value at the thinnest case, so that only the shape of
  the curve is compared and not its scale.

Usage
-----
``python compare_dmd_vs_lsa_scale_free.py``  (writes the PDF into the study root)

Methods
-------
main
    Build the report from the records of ``compare_dmd_vs_lsa``.
"""

# Standard libraries
import os

# Third-party libraries
import matplotlib
import numpy as np

matplotlib.use('Agg')

# Third-party libraries
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Local Libraries and methods
from compare_dmd_vs_lsa import (
    DIAMETER,
    FREE_STREAM_VELOCITY,
    TWO_PI,
    collect,
)
from study_cases import STUDY_DIRECTORY

OUTPUT_PDF = os.path.join(
    STUDY_DIRECTORY, 'LSA_vs_DMD_scale_free_comparison.pdf')

FELICS_COLOUR = '#1f4e79'
DMD_COLOUR = '#c0392b'


def _native(records):
    """Return each study in its own units, plus the scale-free ratios.

    The DMD growth rate and frequency are recovered from the converted values
    of :func:`compare_dmd_vs_lsa.collect` by undoing the conversion, so that
    this report and the converted one can never disagree about which mode was
    selected.

    Parameters
    ----------
    records : list of dict
        The records assembled by :func:`compare_dmd_vs_lsa.collect`.

    Returns
    -------
    dict of ndarray
        Thickness, the FELiCS eigenvalue parts, the DNS frequency in hertz and
        growth rate in 1/s, and the two scale-free ratios of each study.
    """
    timeScale = DIAMETER / FREE_STREAM_VELOCITY

    thickness = np.array([record['thickness'] for record in records])
    felicsReal = np.array([record['felicsReal'] for record in records])
    felicsImaginary = np.array(
        [record['felicsImaginary'] for record in records])
    dmdFrequency = np.array(
        [record['dmdReal'] / (TWO_PI * timeScale) for record in records])
    dmdGrowth = np.array(
        [record['dmdImaginary'] / timeScale for record in records])

    return {
        'thickness': thickness,
        'felicsReal': felicsReal,
        'felicsImaginary': felicsImaginary,
        'dmdFrequency': dmdFrequency,
        'dmdGrowth': dmdGrowth,
        'felicsRatio': felicsImaginary / felicsReal,
        'dmdRatio': dmdGrowth / (TWO_PI * dmdFrequency),
    }


def _draw_table(pdf, records, native):
    """Draw the side-by-side table, each study in its own units.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    records : list of dict
        The records assembled by :func:`compare_dmd_vs_lsa.collect`.
    native : dict of ndarray
        The arrays returned by :func:`_native`.
    """
    header = [
        't/D', 'DMD mode',
        r'$\omega_r$', r'$\omega_i$',
        r'$f$ [Hz]', r'$\sigma$ [1/s]',
        r'$\omega_i/\omega_r$', r'$\sigma/2\pi f$',
        r'$\Delta$ ratio', r'$\Delta$ ratio [%]',
        'stability',
    ]

    rows = []
    for index, record in enumerate(records):
        felicsRatio = native['felicsRatio'][index]
        dmdRatio = native['dmdRatio'][index]
        felicsUnstable = native['felicsImaginary'][index] > 0.0
        dmdUnstable = native['dmdGrowth'][index] > 0.0
        rows.append([
            '%.3f' % record['thickness'],
            record['rule'],
            '%.4f' % native['felicsReal'][index],
            '%+.4f' % native['felicsImaginary'][index],
            '%.4f' % native['dmdFrequency'][index],
            '%+.4f' % native['dmdGrowth'][index],
            '%+.4f' % felicsRatio,
            '%+.4f' % dmdRatio,
            '%+.4f' % (felicsRatio - dmdRatio),
            '%+.1f' % (100.0 * (felicsRatio - dmdRatio) / abs(dmdRatio)),
            'agree' if felicsUnstable == dmdUnstable else 'DISAGREE',
        ])

    figure = plt.figure(figsize=(11.69, 8.27))
    figure.suptitle(
        'FELiCS against the DMD of the DNS, each in its own units\n'
        'compared only through quantities no rescaling can change',
        fontsize=13, y=0.95,
    )

    axes = figure.add_axes([0.03, 0.32, 0.94, 0.53])
    axes.axis('off')
    table = axes.table(
        cellText=rows, colLabels=header, cellLoc='center', loc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.0, 1.7)
    for column in range(len(header)):
        table[0, column].set_facecolor('#dfe6ee')
        table[0, column].set_text_props(weight='bold')
    for rowIndex, row in enumerate(rows, start=1):
        if row[-1] == 'DISAGREE':
            for column in range(len(header)):
                table[rowIndex, column].set_facecolor('#f6d7d2')

    notes = '\n'.join([
        r'FELiCS solves $D = 1$, $U_\infty = 1$, $Re = 150$: $\omega_r$ and '
        r'$\omega_i$ are already non-dimensional and are printed unchanged.',
        r'The DNS runs in metres and seconds at $Re = 151.5$: $f$ and $\sigma$ '
        r'are printed as the DMD returned them, with no conversion applied.',
        r'$\omega_i/\omega_r = \sigma/2\pi f$ is the growth per radian of the '
        r'oscillation. It is a ratio of two quantities carrying the same power',
        r'of time, so no choice of $D$ and $U_\infty$ can change it - it is the '
        r'same number in either system of units, and the only column here that',
        r'may be differenced directly. Multiplying it by $2\pi$ gives the '
        r'growth over one shedding period, i.e. the e-foldings per cycle.',
        r'"stability" compares only the sign of the growth rate, which is also '
        r'scale-free. Red rows are thicknesses where the two disagree about',
        r'whether the wake is unstable.',
        '',
        r'The "DMD mode" column carries the health warning. "most unstable" '
        r'rows are limit cycles, where the DMD window holds a saturated',
        r'oscillation and the leading mode is the shedding mode. '
        r'"highest energy" rows have no unstable DMD mode at all: the window is',
        r'a decaying transient, the selected mode is only the most energetic '
        r'oscillation in it, and its growth rate mixes the initial adjustment',
        r'with the asymptotic decay. Those rows are not a like-for-like '
        r'counterpart of a stability eigenvalue - see the 0.5 D study in',
        r'DMD_0.5D_window_and_baseline.pdf for what changes when the window '
        r'and the baseline are chosen to match the linearisation.',
    ])
    figure.text(0.03, 0.25, notes, fontsize=9, va='top')
    pdf.savefig(figure)
    plt.close(figure)


def _plot_pair(axes, thickness, felicsValues, dmdValues, isReliable,
               felicsLabel, dmdLabel):
    """Plot one FELiCS curve against one DMD curve, keeping the scale readable.

    The thicknesses whose DMD window is a decaying transient rather than a
    limit cycle carry growth rates an order of magnitude larger than anything
    else on the page. They are drawn as open markers, and the axis is scaled to
    the trustworthy points alone; whatever falls outside is pinned to the
    border and labelled with its true value, so nothing is hidden but nothing
    flattens the rest of the curve either.

    Parameters
    ----------
    axes : matplotlib.axes.Axes
        Axes to draw into.
    thickness : ndarray
        Plate thickness over diameter.
    felicsValues, dmdValues : ndarray
        The quantity for each study.
    isReliable : ndarray of bool
        True where the DMD window held an unstable, saturated mode.
    felicsLabel, dmdLabel : str
        Legend entries.
    """
    axes.plot(thickness, felicsValues, 'o-', color=FELICS_COLOUR,
              label=felicsLabel)
    axes.plot(thickness, dmdValues, '-', color=DMD_COLOUR, alpha=0.5,
              label=dmdLabel)
    axes.plot(thickness[isReliable], dmdValues[isReliable], 's',
              color=DMD_COLOUR, label='DMD, saturated window')
    axes.plot(thickness[~isReliable], dmdValues[~isReliable], 's',
              markerfacecolor='none', color=DMD_COLOUR,
              label='DMD, transient window')

    trusted = np.concatenate([felicsValues, dmdValues[isReliable]])
    lower, upper = float(np.min(trusted)), float(np.max(trusted))
    margin = max(0.35 * (upper - lower), 0.05 * max(abs(lower), abs(upper)))
    lower, upper = lower - margin, upper + margin
    axes.set_ylim(lower, upper)

    for position, value in zip(thickness, dmdValues):
        if value < lower or value > upper:
            axes.annotate(
                '%.2f' % value,
                xy=(position, lower if value < lower else upper),
                xytext=(0, 9 if value < lower else -13),
                textcoords='offset points', ha='center', fontsize=7,
                color=DMD_COLOUR,
                arrowprops=dict(arrowstyle='-|>', color=DMD_COLOUR, lw=0.8,
                                shrinkA=0.0, shrinkB=0.0),
            )


def _draw_plots(pdf, native, isReliable):
    """Draw the scale-free comparison over thickness.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    native : dict of ndarray
        The arrays returned by :func:`_native`.
    isReliable : ndarray of bool
        True where the DMD window held an unstable, saturated mode.
    """
    thickness = native['thickness']

    figure, axesGrid = plt.subplots(2, 2, figsize=(11.69, 8.27))
    figure.suptitle(
        'Scale-free comparison of FELiCS and the DMD of the DNS, '
        'per plate thickness',
        fontsize=13,
    )

    _plot_pair(
        axesGrid[0, 0], thickness, native['felicsRatio'], native['dmdRatio'],
        isReliable, 'FELiCS', 'DMD of the DNS',
    )
    axesGrid[0, 0].set_ylabel(r'$\omega_i/\omega_r = \sigma / 2\pi f$')
    axesGrid[0, 0].set_title(
        '(a) growth per radian, invariant under any rescaling')

    _plot_pair(
        axesGrid[0, 1], thickness, TWO_PI * native['felicsRatio'],
        TWO_PI * native['dmdRatio'], isReliable, 'FELiCS', 'DMD of the DNS',
    )
    axesGrid[0, 1].set_ylabel(r'$\sigma / f$   (e-foldings per shedding cycle)')
    axesGrid[0, 1].set_title('(b) growth over one shedding period')

    # Each curve is divided by its own value at the thinnest case, so that only
    # the shape of the trend is compared. A rescaling of D or U multiplies a
    # whole curve by a constant and cancels here exactly.
    _plot_pair(
        axesGrid[1, 0], thickness,
        native['felicsReal'] / native['felicsReal'][0],
        native['dmdFrequency'] / native['dmdFrequency'][0],
        isReliable, r'FELiCS  $\omega_r$', r'DNS  $f$',
    )
    axesGrid[1, 0].set_ylabel('frequency, relative to the thinnest case')
    axesGrid[1, 0].set_title('(c) trend of the frequency with thickness')

    _plot_pair(
        axesGrid[1, 1], thickness,
        native['felicsImaginary'] / abs(native['felicsImaginary'][0]),
        native['dmdGrowth'] / abs(native['dmdGrowth'][0]),
        isReliable, r'FELiCS  $\omega_i$', r'DNS  $\sigma$',
    )
    axesGrid[1, 1].set_ylabel('growth rate, relative to the thinnest case')
    axesGrid[1, 1].set_title('(d) trend of the growth rate with thickness')

    for axes in axesGrid.ravel():
        axes.axhline(0.0, color='0.4', linewidth=0.8, zorder=0)
        axes.set_xlabel('plate thickness  $t/D$')
        axes.grid(True, alpha=0.3)
        axes.set_xlim(-0.02, 0.82)
        axes.legend(fontsize=7.5, loc='best')

    figure.text(
        0.5, 0.022,
        'No conversion between the two studies is used anywhere on this page. '
        'Panels (a) and (b) are ratios of like quantities; panels (c) and (d) '
        'divide each curve by its own first point,',
        ha='center', fontsize=8.5,
    )
    figure.text(
        0.5, 0.005,
        'so a change of length or velocity scale cancels. Open squares are '
        'thicknesses whose DMD window is a decaying transient; values pinned '
        'to a border with an arrow lie off the scale.',
        ha='center', fontsize=8.5,
    )
    figure.tight_layout(rect=[0, 0.05, 1, 0.95])
    pdf.savefig(figure)
    plt.close(figure)


def main():
    """Build the scale-free report."""
    records = collect()
    native = _native(records)
    isReliable = np.array(
        [record['rule'] == 'most unstable' for record in records])

    with PdfPages(OUTPUT_PDF) as pdf:
        _draw_table(pdf, records, native)
        _draw_plots(pdf, native, isReliable)

    print('%-8s %10s %10s %12s %12s %12s %12s'
          % ('t/D', 'wr FELiCS', 'wi FELiCS', 'f [Hz] DNS', 'sigma DNS',
             'ratio FELiCS', 'ratio DNS'))
    for index, record in enumerate(records):
        print('%-8.3f %10.4f %+10.4f %12.4f %+12.4f %12.4f %12.4f'
              % (record['thickness'],
                 native['felicsReal'][index], native['felicsImaginary'][index],
                 native['dmdFrequency'][index], native['dmdGrowth'][index],
                 native['felicsRatio'][index], native['dmdRatio'][index]))
    print('\nWritten %s' % OUTPUT_PDF)


if __name__ == '__main__':
    main()
