#!/usr/bin/env python3
"""Compare the leading FELiCS eigenvalue with the leading DMD mode of the DNS.

For every thickness that both studies cover, the script pairs

* the least damped eigenvalue of the FELiCS global stability analysis, taken
  over the narrow continuation search *and* the wide branch search together,
  because for the thick plates the true leading eigenvalue only shows up in the
  wide one, and
* the leading mode of the DMD of the DNS: the most unstable oscillatory mode
  where the DMD spectrum has one, and otherwise the oscillatory mode carrying
  the most energy.

Purely real DMD modes are never selected. They are mean-shift and transient
modes with no frequency, so they cannot be compared with a shedding eigenvalue.

Non-dimensionalisation
----------------------
The DNS runs in physical units with ``D = 0.1 m`` and ``U = 1 m/s``
(``nu = 6.6e-4``, so ``Re = 151``), while FELiCS uses ``D = 1``, ``U = 1``. The
DMD growth rate and frequency are therefore converted with

``omega_i = sigma * D / U``  and  ``omega_r = 2 * pi * f * D / U``,

which is the convention of the FELiCS ansatz ``u' = u_hat * exp(-i*omega*t)``,
so that ``St = omega_r / (2*pi)``.

Usage
-----
``python compare_dmd_vs_lsa.py``  (writes the PDF and the CSV into the study root)
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

# Standard libraries
import csv
import os
import re

# Third-party libraries
import matplotlib
import numpy as np

matplotlib.use('Agg')

# Third-party libraries
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Local Libraries and methods
from make_cases import STUDY_DIRECTORY

DMD_ROOT = (P('/media/iman/data/sorting_documentation_stability_analysis/'
            'rigid_case/POD_modes'))
DMD_SPECTRA_DIRECTORY = os.path.join(DMD_ROOT, 'POD_each_case')
DMD_SUMMARY_FILE = os.path.join(
    DMD_ROOT, 'DMD_analysis', 'codes', 'DMD_all_cases_summary.txt'
)

OUTPUT_PDF = os.path.join(STUDY_DIRECTORY, 'LSA_vs_DMD_comparison.pdf')
OUTPUT_CSV = os.path.join(STUDY_DIRECTORY, 'LSA_vs_DMD_comparison.csv')

# Diameter and free-stream velocity of the DNS, in metres and metres per second.
DIAMETER = 0.1
FREE_STREAM_VELOCITY = 1.0
TIME_SCALE = DIAMETER / FREE_STREAM_VELOCITY

# Label, FELiCS case directory, DMD case tag, thickness over D. Only the
# thicknesses both studies cover are listed.
PAIRED_CASES = [
    ('thin',  'thin',    'thin_stability',   0.010),
    ('0.1',   't0.1D',   '0.1D_base_flow',   0.100),
    ('0.2',   't0.2D',   '0.2D_simplefoam',  0.200),
    ('0.3',   't0.3D',   '0.3D_simpleFoam',  0.300),
    ('0.4',   't0.4D',   '0.4D_simplefoam',  0.400),
    ('0.5',   't0.5D',   '0.5D_simplefoam',  0.500),
    ('0.6',   't0.6D',   '0.6D_simpleFoam',  0.600),
    ('0.7',   't0.7D',   '0.7D',             0.700),
    ('0.775', 't0.775D', '0.775D_stability', 0.775),
]

# The FELiCS searches that are pooled before the least damped eigenvalue is
# taken. See the module docstring for why both are needed.
FELICS_SEARCHES = ['modal_analysis', 'branch_search']

# A DMD frequency below this, in hertz, counts as a non-oscillatory mode.
FREQUENCY_FLOOR = 1.0e-9

# Modes below this relative amplitude are not considered when the most unstable
# mode is picked. Without such a floor the ``thin`` case is represented by a
# 3.9 Hz mode carrying 0.00002 % of the energy - numerical noise that happens to
# have a marginally larger growth rate than the shedding mode.
AMPLITUDE_FLOOR = 1.0e-3

TWO_PI = 2.0 * np.pi


def read_felics_eigenvalues(caseName):
    """Return every FELiCS eigenvalue of one case, over all its searches.

    Parameters
    ----------
    caseName : str
        Directory name of the case inside the study.

    Returns
    -------
    list of complex
        The eigenvalues, in the order they were read.
    """
    eigenvalues = []
    for searchName in FELICS_SEARCHES:
        spectrumFile = os.path.join(
            STUDY_DIRECTORY, caseName, searchName, 'output_dir', 'spectrum.csv'
        )
        if not os.path.exists(spectrumFile):
            continue
        with open(spectrumFile, 'r', newline='') as handle:
            reader = csv.reader(handle)
            next(reader, None)
            for row in reader:
                if len(row) >= 2:
                    eigenvalues.append(complex(float(row[0]), float(row[1])))
    return eigenvalues


def read_dmd_spectrum(caseTag):
    """Return the DMD spectrum of one case as growth rate, frequency, amplitude.

    The spectra written by ``dmd.py`` are preferred; where they were not saved,
    the amplitude-ranked table of ``DMD_all_cases_summary.txt`` is parsed
    instead, which holds the full spectrum whenever the DMD rank is at most the
    fifteen modes that table lists.

    Parameters
    ----------
    caseTag : str
        Name of the case in the DMD study.

    Returns
    -------
    tuple of numpy.ndarray
        Growth rates in 1/s, frequencies in Hz, relative amplitudes.
    """
    dataDirectory = os.path.join(DMD_SPECTRA_DIRECTORY, caseTag, 'data')
    growthFile = os.path.join(dataDirectory, 'DMD_growth.npy')
    if os.path.exists(growthFile):
        return (
            np.load(growthFile),
            np.load(os.path.join(dataDirectory, 'DMD_freq.npy')),
            np.load(os.path.join(dataDirectory, 'DMD_amp.npy')),
        )

    with open(DMD_SUMMARY_FILE) as handle:
        summary = handle.read()
    block = re.search(
        r'^### %s\s.*?$(.*?)(?=^###|\Z)' % re.escape(caseTag),
        summary,
        re.MULTILINE | re.DOTALL,
    )
    if block is None:
        raise RuntimeError('no DMD spectrum found for %s' % caseTag)

    growthRates, frequencies, amplitudes = [], [], []
    for line in block.group(1).splitlines():
        columns = line.split()
        if len(columns) != 6 or not columns[0].isdigit():
            continue
        amplitudes.append(float(columns[1]))
        growthRates.append(float(columns[3]))
        frequencies.append(float(columns[4]))
    return (
        np.array(growthRates),
        np.array(frequencies),
        np.array(amplitudes),
    )


def select_dmd_mode(growthRates, frequencies, amplitudes):
    """Pick the mode of a DMD spectrum that the comparison uses.

    The most unstable oscillatory mode is taken where the spectrum has one;
    otherwise the oscillatory mode with the largest amplitude. Only the half of
    each complex-conjugate pair with a positive frequency is considered, so that
    one physical mode is counted once.

    Parameters
    ----------
    growthRates : numpy.ndarray
        Growth rates in 1/s.
    frequencies : numpy.ndarray
        Frequencies in Hz.
    amplitudes : numpy.ndarray
        Relative amplitudes.

    Returns
    -------
    tuple of (float, float, str)
        Growth rate, frequency and the rule that selected them.
    """
    peakAmplitude = max(amplitudes)
    oscillatory = [
        (growth, frequency, amplitude)
        for growth, frequency, amplitude
        in zip(growthRates, frequencies, amplitudes)
        if frequency > FREQUENCY_FLOOR
    ]
    if not oscillatory:
        raise RuntimeError('the DMD spectrum holds no oscillatory mode')

    resolved = [
        mode for mode in oscillatory
        if mode[2] >= AMPLITUDE_FLOOR * peakAmplitude
    ]
    unstable = [mode for mode in resolved if mode[0] > 0.0]
    if unstable:
        growth, frequency, _ = max(unstable, key=lambda mode: mode[0])
        return growth, frequency, 'most unstable'

    growth, frequency, _ = max(oscillatory, key=lambda mode: mode[2])
    return growth, frequency, 'highest energy'


def least_damped_dmd_mode(growthRates, frequencies, amplitudes):
    """Return the least damped oscillatory mode of a DMD spectrum.

    This mode is reported next to the selected one because for a stable case the
    highest-energy mode and the least damped one can be far apart, and only the
    second is the DMD counterpart of what a stability analysis returns.

    Parameters
    ----------
    growthRates : numpy.ndarray
        Growth rates in 1/s.
    frequencies : numpy.ndarray
        Frequencies in Hz.
    amplitudes : numpy.ndarray
        Relative amplitudes, used for the same noise floor as the selection.

    Returns
    -------
    tuple of (float, float)
        Growth rate and frequency of that mode.
    """
    peakAmplitude = max(amplitudes)
    oscillatory = [
        (growth, frequency)
        for growth, frequency, amplitude
        in zip(growthRates, frequencies, amplitudes)
        if frequency > FREQUENCY_FLOOR
        and amplitude >= AMPLITUDE_FLOOR * peakAmplitude
    ]
    return max(oscillatory, key=lambda mode: mode[0])


def collect():
    """Assemble the comparison of every paired case.

    Returns
    -------
    list of dict
        One record per case, holding both eigenvalues, their difference and the
        rule that selected the DMD mode.
    """
    records = []
    for label, caseName, caseTag, thickness in PAIRED_CASES:
        eigenvalues = read_felics_eigenvalues(caseName)
        if not eigenvalues:
            print('%-8s no FELiCS spectrum yet, skipped' % label)
            continue
        felics = max(eigenvalues, key=lambda omega: omega.imag)

        growthRates, frequencies, amplitudes = read_dmd_spectrum(caseTag)
        growth, frequency, rule = select_dmd_mode(
            growthRates, frequencies, amplitudes
        )
        leastDampedGrowth, leastDampedFrequency = least_damped_dmd_mode(
            growthRates, frequencies, amplitudes
        )

        records.append({
            'label': label,
            'caseName': caseName,
            'caseTag': caseTag,
            'thickness': thickness,
            'rule': rule,
            'felicsReal': felics.real,
            'felicsImaginary': felics.imag,
            'dmdReal': TWO_PI * frequency * TIME_SCALE,
            'dmdImaginary': growth * TIME_SCALE,
            'dmdLeastDampedReal': TWO_PI * leastDampedFrequency * TIME_SCALE,
            'dmdLeastDampedImaginary': leastDampedGrowth * TIME_SCALE,
        })

    for record in records:
        record['differenceReal'] = record['felicsReal'] - record['dmdReal']
        record['differenceImaginary'] = (
            record['felicsImaginary'] - record['dmdImaginary']
        )
        record['strouhalFelics'] = record['felicsReal'] / TWO_PI
        record['strouhalDmd'] = record['dmdReal'] / TWO_PI
        record['differenceStrouhal'] = (
            record['strouhalFelics'] - record['strouhalDmd']
        )
        record['relativeStrouhal'] = (
            100.0 * record['differenceStrouhal'] / record['strouhalDmd']
            if record['strouhalDmd'] != 0.0 else float('nan')
        )
    return records


def write_csv(records):
    """Write the comparison table as CSV.

    Parameters
    ----------
    records : list of dict
        The records assembled by :func:`collect`.
    """
    fields = [
        'label', 'caseName', 'caseTag', 'thickness', 'rule',
        'felicsReal', 'felicsImaginary', 'strouhalFelics',
        'dmdReal', 'dmdImaginary', 'strouhalDmd',
        'differenceReal', 'differenceImaginary', 'differenceStrouhal',
        'relativeStrouhal',
        'dmdLeastDampedReal', 'dmdLeastDampedImaginary',
    ]
    with open(OUTPUT_CSV, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for record in records:
            writer.writerow({field: record[field] for field in fields})


def draw_table(pdf, records):
    """Draw the comparison table on its own page.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    records : list of dict
        The records assembled by :func:`collect`.
    """
    header = [
        't/D', 'DMD mode',
        r'$\omega_r$ LSA', r'$\omega_i$ LSA',
        r'$\omega_r$ DMD', r'$\omega_i$ DMD',
        r'$\Delta\omega_r$', r'$\Delta\omega_i$',
        'St LSA', 'St DMD', r'$\Delta$St [%]',
    ]
    rows = [
        [
            '%.3f' % record['thickness'],
            record['rule'],
            '%.4f' % record['felicsReal'],
            '%+.4f' % record['felicsImaginary'],
            '%.4f' % record['dmdReal'],
            '%+.4f' % record['dmdImaginary'],
            '%+.4f' % record['differenceReal'],
            '%+.4f' % record['differenceImaginary'],
            '%.4f' % record['strouhalFelics'],
            '%.4f' % record['strouhalDmd'],
            '%+.1f' % record['relativeStrouhal'],
        ]
        for record in records
    ]

    figure = plt.figure(figsize=(11.69, 8.27))
    figure.suptitle(
        'Leading mode of the FELiCS linear stability analysis against the '
        'leading DMD mode of the DNS',
        fontsize=13, y=0.95,
    )

    axes = figure.add_axes([0.03, 0.30, 0.94, 0.55])
    axes.axis('off')
    table = axes.table(
        cellText=rows,
        colLabels=header,
        cellLoc='center',
        loc='center',
    )
    table.auto_set_font_size(False)
    table.set_fontsize(9)
    table.scale(1.0, 1.7)
    for column in range(len(header)):
        table[0, column].set_facecolor('#dfe6ee')
        table[0, column].set_text_props(weight='bold')
    for rowIndex, record in enumerate(records, start=1):
        if record['rule'] == 'most unstable':
            for column in range(len(header)):
                table[rowIndex, column].set_facecolor('#fdf2e2')

    notes = (
        r'$\omega = \omega_r + i\,\omega_i$ of the FELiCS ansatz '
        r'$u^\prime = \hat{u}\,e^{-i\omega t}$, non-dimensionalised with '
        r'$D$ and $U_\infty$; $\mathrm{St} = \omega_r / 2\pi$. '
        r'$\Delta = $ LSA $-$ DMD.'
        '\n'
        r'LSA: least damped eigenvalue over the continuation search and the '
        r'wide branch search together.'
        '\n'
        r'DMD: most unstable oscillatory mode where the spectrum has one '
        r'(shaded rows), otherwise the oscillatory mode of highest energy. '
        r'Purely real mean-shift modes are excluded.'
        '\n'
        r'DNS converted with $D = %.1f$ m, $U_\infty = %.1f$ m/s: '
        r'$\omega_i = \sigma D / U_\infty$, $\omega_r = 2\pi f D / U_\infty$.'
        % (DIAMETER, FREE_STREAM_VELOCITY)
    )
    figure.text(0.03, 0.22, notes, fontsize=9, va='top')
    pdf.savefig(figure)
    plt.close(figure)


def draw_plots(pdf, records):
    """Draw the comparison and the error over thickness on a second page.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    records : list of dict
        The records assembled by :func:`collect`.
    """
    thickness = np.array([record['thickness'] for record in records])
    felicsReal = np.array([record['felicsReal'] for record in records])
    felicsImaginary = np.array([record['felicsImaginary'] for record in records])
    dmdReal = np.array([record['dmdReal'] for record in records])
    dmdImaginary = np.array([record['dmdImaginary'] for record in records])
    leastDampedReal = np.array(
        [record['dmdLeastDampedReal'] for record in records]
    )
    leastDampedImaginary = np.array(
        [record['dmdLeastDampedImaginary'] for record in records]
    )
    differenceReal = np.array([record['differenceReal'] for record in records])
    differenceImaginary = np.array(
        [record['differenceImaginary'] for record in records]
    )
    isUnstableRule = np.array(
        [record['rule'] == 'most unstable' for record in records]
    )

    figure, axesGrid = plt.subplots(2, 2, figsize=(11.69, 8.27))
    figure.suptitle(
        'FELiCS linear stability analysis against DMD of the DNS, '
        'per plate thickness',
        fontsize=13,
    )

    axes = axesGrid[0, 0]
    axes.plot(thickness, felicsReal, 'o-', color='#1f4e79', label='LSA')
    axes.plot(thickness, dmdReal, 's-', color='#c0392b', label='DMD, selected')
    axes.plot(thickness, leastDampedReal, '^--', color='#c0392b', alpha=0.45,
              markerfacecolor='none', label='DMD, least damped')
    axes.set_ylabel(r'$\omega_r$')
    axes.set_title(r'(a) real part')

    axes = axesGrid[0, 1]
    axes.plot(thickness, felicsImaginary, 'o-', color='#1f4e79', label='LSA')
    axes.plot(thickness, dmdImaginary, 's-', color='#c0392b',
              label='DMD, selected')
    axes.plot(thickness, leastDampedImaginary, '^--', color='#c0392b',
              alpha=0.45, markerfacecolor='none', label='DMD, least damped')
    axes.axhline(0.0, color='0.4', linewidth=0.8)
    axes.set_ylabel(r'$\omega_i$  (growth rate)')
    axes.set_title(r'(b) imaginary part')

    for axes, difference, title, symbol in [
        (axesGrid[1, 0], differenceReal, '(c) error in the real part',
         r'$\Delta\omega_r$'),
        (axesGrid[1, 1], differenceImaginary,
         '(d) error in the imaginary part', r'$\Delta\omega_i$'),
    ]:
        colors = ['#e08214' if flag else '#7fa9d0' for flag in isUnstableRule]
        axes.bar(thickness, difference, width=0.035, color=colors,
                 edgecolor='#2c3e50', linewidth=0.6)
        axes.axhline(0.0, color='0.2', linewidth=0.9)
        axes.set_ylabel(symbol + r'  (LSA $-$ DMD)')
        axes.set_title(title)

    for axes in axesGrid.ravel():
        axes.set_xlabel('plate thickness  $t/D$')
        axes.grid(True, alpha=0.3)
        axes.set_xlim(-0.02, 0.82)
    axesGrid[0, 0].legend(fontsize=8, loc='best')
    axesGrid[0, 1].legend(fontsize=8, loc='best')

    figure.text(
        0.5, 0.015,
        'Orange bars: the DMD spectrum has an unstable mode, so the most '
        'unstable one is compared. Blue bars: no unstable mode, the '
        'highest-energy oscillatory mode is compared.',
        ha='center', fontsize=9,
    )
    figure.tight_layout(rect=[0, 0.04, 1, 0.95])
    pdf.savefig(figure)
    plt.close(figure)


def main():
    """Build the table, the plots and the CSV."""
    records = collect()
    write_csv(records)
    with PdfPages(OUTPUT_PDF) as pdf:
        draw_table(pdf, records)
        draw_plots(pdf, records)

    print('%-8s %-15s %10s %10s %10s %10s'
          % ('t/D', 'DMD rule', 'wr LSA', 'wi LSA', 'wr DMD', 'wi DMD'))
    for record in records:
        print('%-8.3f %-15s %10.4f %+10.4f %10.4f %+10.4f'
              % (record['thickness'], record['rule'],
                 record['felicsReal'], record['felicsImaginary'],
                 record['dmdReal'], record['dmdImaginary']))
    print('\nWritten %s\n        %s' % (OUTPUT_PDF, OUTPUT_CSV))


if __name__ == '__main__':
    main()
