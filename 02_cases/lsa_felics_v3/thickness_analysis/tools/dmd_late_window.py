#!/usr/bin/env python3
"""DMD of the 0.5 D DNS, over two time windows and about two baselines.

The published DMD of this case (``dmd_all_cases.py``) took the whole
``stabilityFoam`` run, from the instant the base flow was perturbed to the end
of the series, and removed the *temporal mean of that window* before the
decomposition. Both of those choices sit badly next to a global stability
analysis:

* the early part of the run is the initial adjustment to the perturbation, not
  the asymptotic behaviour a stability eigenvalue describes, and
* a global stability analysis linearises about the steady **base flow**, which
  ``stabilityFoam`` carries along in the ``UB`` field, not about the mean of a
  transient.

This script therefore repeats the decomposition four ways - the full window and
a late window, each about the temporal mean and about ``UB`` - so that the two
effects can be separated. ``UB`` is verified to be frozen before it is used.

The DMD itself is deliberately identical to the published one: exact DMD on the
snapshot pair, the rank set by the retained singular-value energy, growth rate
and frequency read from ``omega = ln(lambda) / dt`` in physical units.

Which mode of the spectrum is then held up against the eigenvalue is a separate
question, and on a decaying wake it matters more than the decomposition itself.
Three rules are reported side by side: the highest-amplitude oscillatory mode,
which is what the published comparison used, and the least damped oscillatory
mode above a one per cent and above a five per cent amplitude floor. The least
damped mode is the DMD counterpart of a leading eigenvalue; the amplitude floor
is what keeps it from latching onto numerical noise.

Methods
-------
exact_dmd
    Growth rate, frequency and amplitude of every DMD mode of a snapshot matrix.
read_snapshots
    Read the velocity series of one time window into a snapshot matrix.
main
    Run the four decompositions and write the report.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

# Standard libraries
import argparse
import glob
import os

# Third-party libraries
import fluidfoam
import matplotlib
import numpy as np

matplotlib.use('Agg')

# Third-party libraries
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Local Libraries and methods
from study_cases import STUDY_DIRECTORY

CASE_DIRECTORY = P('/media/iman/Expansion2/ubuntu_system/0.5D_simplefoam')
OUTPUT_DIRECTORY = os.path.join(STUDY_DIRECTORY, 'dmd_0.5D_late_window')
OUTPUT_PDF = os.path.join(STUDY_DIRECTORY, 'DMD_0.5D_window_and_baseline.pdf')

# Diameter and free-stream velocity of the DNS, in metres and metres per second.
DIAMETER = 0.1
FREE_STREAM_VELOCITY = 1.0

# The two windows, in seconds. The full one reproduces the published run; the
# late one keeps the second half of the series, which is roughly four shedding
# periods at the frequency this case settles on.
FULL_WINDOW = (0.0, 6.0)
LATE_WINDOW = (3.0, 6.0)

# Snapshots aimed at per window, and the two rules of the published DMD.
TARGET_SNAPSHOTS = 250
ENERGY_KEPT = 0.9999
SINGULAR_VALUE_FLOOR = 1.0e-8
MODES_REPORTED = 15

# A frequency below this, in hertz, counts as a non-oscillatory mode.
FREQUENCY_FLOOR = 1.0e-9

# The frequency band, in hertz, that the wake shedding of this body family
# occupies. It is taken from the DNS alone and owes nothing to the stability
# analysis: the four thicknesses whose DNS reached a saturated limit cycle shed
# at 1.290 Hz (thin), 1.421 Hz (0.1 D), 1.480 Hz (0.2 D) and 1.431 Hz
# (0.775 D). Anything well below the band is the slow relaxation of the flow
# towards its saturated state rather than shedding.
SHEDDING_BAND = (1.0, 2.0)

# The selection rules reported for every variant: a label and, for the least
# damped rules, the amplitude floor below which a mode counts as noise. The
# floor matters: at one per cent the least damped mode of the late window is a
# barely resolved 1.9 Hz mode carrying 1.3 per cent of the peak amplitude,
# while at five per cent it is the wake mode itself.
SELECTION_RULES = [
    ('highest amplitude', None),
    ('least damped, A > 1 %', 0.01),
    ('least damped, A > 5 %', 0.05),
    ('band 1-2 Hz', SHEDDING_BAND),
]

# Modes below this relative amplitude are noise and are never selected by the
# shedding-band rule.
BAND_AMPLITUDE_FLOOR = 0.005

# Oscillatory modes listed per variant in the spectrum table.
MODES_LISTED = 8

# The eigenvalue FELiCS returns for this case, non-dimensional, and the branch
# it belongs to. Both searches of t0.5D are pooled, as in compare_dmd_vs_lsa.py.
FELICS_EIGENVALUE = complex(0.9047329083547306, -0.03450366581771874)

TWO_PI = 2.0 * np.pi


def _time_names(windowStart, windowEnd):
    """Return the time directories of one window, sub-sampled to the target count.

    Parameters
    ----------
    windowStart, windowEnd : float
        Bounds of the window in seconds, the start excluded so that the
        unperturbed initial field never enters the snapshot matrix.

    Returns
    -------
    tuple of (list of str, ndarray of float, float)
        Directory names, their times, and the median time step between them.
    """
    times = []
    for entry in glob.glob(os.path.join(CASE_DIRECTORY, '*')):
        name = os.path.basename(entry)
        if not os.path.isdir(entry):
            continue
        try:
            time = float(name)
        except ValueError:
            continue
        if not windowStart < time <= windowEnd:
            continue
        if os.path.isfile(os.path.join(entry, 'U')) \
                or os.path.isfile(os.path.join(entry, 'U.gz')):
            times.append((time, name))

    times.sort()
    if len(times) > TARGET_SNAPSHOTS:
        stride = int(np.ceil(len(times) / TARGET_SNAPSHOTS))
        times = times[::stride]

    timeValues = np.array([time for time, name in times])
    timeNames = [name for time, name in times]
    timeStep = float(np.median(np.diff(timeValues)))
    return timeNames, timeValues, timeStep


def read_snapshots(windowStart, windowEnd):
    """Read the velocity series of one window into a snapshot matrix.

    The streamwise and the transverse component are stacked, so the matrix has
    twice as many rows as the mesh has cells. Nothing is subtracted here; the
    two baselines are removed by the caller from the same matrix.

    Parameters
    ----------
    windowStart, windowEnd : float
        Bounds of the window in seconds.

    Returns
    -------
    tuple of (ndarray, ndarray, ndarray, float)
        The snapshot matrix, the base flow stacked the same way, the snapshot
        times, and the time step between them.
    """
    timeNames, timeValues, timeStep = _time_names(windowStart, windowEnd)
    if len(timeNames) < 3:
        raise RuntimeError(
            'only %d snapshots in [%g, %g]' % (len(timeNames), windowStart,
                                               windowEnd))

    firstField = fluidfoam.readvector(
        CASE_DIRECTORY, time_name=timeNames[0], name='U')
    numberCells = firstField.shape[1]

    snapshots = np.empty((2 * numberCells, len(timeNames)))
    snapshots[:numberCells, 0] = firstField[0]
    snapshots[numberCells:, 0] = firstField[1]
    for index, timeName in enumerate(timeNames[1:], start=1):
        field = fluidfoam.readvector(
            CASE_DIRECTORY, time_name=timeName, name='U')
        snapshots[:numberCells, index] = field[0]
        snapshots[numberCells:, index] = field[1]

    # stabilityFoam writes the base flow at every time. It is meant to be
    # frozen, and the comparison below is what lets the last snapshot stand for
    # the whole window.
    firstBase = fluidfoam.readvector(
        CASE_DIRECTORY, time_name=timeNames[0], name='UB')
    lastBase = fluidfoam.readvector(
        CASE_DIRECTORY, time_name=timeNames[-1], name='UB')
    drift = np.max(np.abs(lastBase[:2] - firstBase[:2]))
    if drift > 1.0e-10:
        print('  warning: UB is not frozen, it drifts by %.3e over the window'
              % drift)
    baseFlow = np.concatenate([lastBase[0], lastBase[1]])

    return snapshots, baseFlow, timeValues, timeStep


def exact_dmd(fluctuations, timeStep):
    """Return growth rate, frequency and amplitude of every DMD mode.

    Parameters
    ----------
    fluctuations : ndarray, shape (2 * nCells, nSnapshots)
        Snapshot matrix with a baseline already removed.
    timeStep : float
        Time between snapshots, in seconds.

    Returns
    -------
    tuple of (ndarray, ndarray, ndarray, int)
        Growth rates in 1/s, frequencies in Hz, mode amplitudes, and the rank
        the decomposition was truncated to.
    """
    beforeStep = fluctuations[:, :-1]
    afterStep = fluctuations[:, 1:]

    leftVectors, singularValues, rightVectorsTransposed = np.linalg.svd(
        beforeStep, full_matrices=False)
    cumulativeEnergy = np.cumsum(singularValues**2) / np.sum(singularValues**2)
    rank = int(np.searchsorted(cumulativeEnergy, ENERGY_KEPT) + 1)
    rankAvailable = int(
        np.sum(singularValues / singularValues[0] > SINGULAR_VALUE_FLOOR))
    rank = min(
        max(rank, min(MODES_REPORTED, fluctuations.shape[1] - 1)),
        rankAvailable,
    )

    leftTruncated = leftVectors[:, :rank]
    singularTruncated = singularValues[:rank]
    rightTruncated = rightVectorsTransposed[:rank].conj().T

    projected = (
        leftTruncated.conj().T @ afterStep @ rightTruncated
        @ np.diag(1.0 / singularTruncated)
    )
    eigenvalues, eigenvectors = np.linalg.eig(projected)
    modes = (
        afterStep @ rightTruncated @ np.diag(1.0 / singularTruncated)
        @ eigenvectors
    )
    amplitudes = np.linalg.lstsq(modes, beforeStep[:, 0], rcond=None)[0]

    continuousEigenvalues = np.log(eigenvalues.astype(complex)) / timeStep
    return (
        continuousEigenvalues.real,
        continuousEigenvalues.imag / TWO_PI,
        np.abs(amplitudes),
        rank,
    )


def energy_slope(fluctuations, timeStep):
    """Return the exponential growth rate of the fluctuation norm.

    This is an independent check on the leading DMD growth rate: if the window
    really is dominated by one mode, the two agree.

    Parameters
    ----------
    fluctuations : ndarray
        Snapshot matrix with a baseline already removed.
    timeStep : float
        Time between snapshots, in seconds.

    Returns
    -------
    float
        ``d/dt ln||u'||`` in 1/s.
    """
    norm = np.linalg.norm(fluctuations, axis=0)
    times = np.arange(fluctuations.shape[1]) * timeStep
    return float(np.polyfit(times, np.log(norm), 1)[0])


def select_mode(growthRates, frequencies, amplitudes, amplitudeFloor=None):
    """Return one oscillatory mode of a spectrum, under one selection rule.

    Purely real modes are never returned. They are mean-shift and transient
    modes with no frequency, so they have no counterpart in a shedding
    eigenvalue, and on a perturbed base flow the largest of them is simply the
    difference between the base flow and the mean of the window.

    Parameters
    ----------
    growthRates : ndarray
        Growth rates in 1/s.
    frequencies : ndarray
        Frequencies in Hz.
    amplitudes : ndarray
        Mode amplitudes.
    amplitudeFloor : float, tuple of float, or None, optional
        None selects the highest-amplitude oscillatory mode, the rule the
        published DMD used. A number selects the least damped oscillatory mode
        whose amplitude is at least that fraction of the largest amplitude in
        the spectrum. A pair of frequencies selects the highest-amplitude mode
        inside that band, which is how the wake mode is picked out of a
        spectrum whose largest modes are slow relaxation rather than shedding.

    Returns
    -------
    tuple of (float, float, float)
        Growth rate, frequency and relative amplitude of the selected mode.
    """
    peakAmplitude = amplitudes.max()
    oscillatory = np.where(frequencies > FREQUENCY_FLOOR)[0]
    if oscillatory.size == 0:
        raise RuntimeError('the spectrum holds no oscillatory mode')

    if amplitudeFloor is None:
        selected = oscillatory[int(np.argmax(amplitudes[oscillatory]))]
    elif isinstance(amplitudeFloor, tuple):
        lower, upper = amplitudeFloor
        inBand = oscillatory[
            (frequencies[oscillatory] >= lower)
            & (frequencies[oscillatory] <= upper)
            & (amplitudes[oscillatory]
               >= BAND_AMPLITUDE_FLOOR * peakAmplitude)
        ]
        if inBand.size == 0:
            raise RuntimeError(
                'no resolved mode between %g and %g Hz' % (lower, upper))
        selected = inBand[int(np.argmax(amplitudes[inBand]))]
    else:
        resolved = oscillatory[
            amplitudes[oscillatory] >= amplitudeFloor * peakAmplitude
        ]
        if resolved.size == 0:
            raise RuntimeError(
                'no oscillatory mode above %.0f %% of the peak amplitude'
                % (100.0 * amplitudeFloor))
        selected = resolved[int(np.argmax(growthRates[resolved]))]

    return (
        float(growthRates[selected]),
        float(frequencies[selected]),
        float(amplitudes[selected] / peakAmplitude),
    )


def list_oscillatory_modes(growthRates, frequencies, amplitudes,
                           numberListed=MODES_LISTED):
    """Return the strongest oscillatory modes of a spectrum, amplitude-ranked.

    Only the half of each complex-conjugate pair with a positive frequency is
    listed, so one physical mode appears once.

    Parameters
    ----------
    growthRates : ndarray
        Growth rates in 1/s.
    frequencies : ndarray
        Frequencies in Hz.
    amplitudes : ndarray
        Mode amplitudes.
    numberListed : int, optional
        How many modes to return.

    Returns
    -------
    list of tuple
        ``(frequency, growthRate, relativeAmplitude)`` per mode.
    """
    peakAmplitude = amplitudes.max()
    oscillatory = np.where(frequencies > FREQUENCY_FLOOR)[0]
    ranked = oscillatory[np.argsort(-amplitudes[oscillatory])][:numberListed]
    return [
        (float(frequencies[index]), float(growthRates[index]),
         float(amplitudes[index] / peakAmplitude))
        for index in ranked
    ]


def run_variant(name, snapshots, baseFlow, timeStep, baseline):
    """Decompose one snapshot matrix about one baseline and report the result.

    Parameters
    ----------
    name : str
        Label of the variant, used in the printout and the figures.
    snapshots : ndarray
        Raw snapshot matrix of the window.
    baseFlow : ndarray
        The ``UB`` field, stacked like the snapshots.
    timeStep : float
        Time between snapshots, in seconds.
    baseline : {'mean', 'base flow'}
        What to remove before the decomposition.

    Returns
    -------
    dict
        Growth rates, frequencies, amplitudes, rank, the selected mode and the
        energy slope of the variant.
    """
    if baseline == 'mean':
        fluctuations = snapshots - snapshots.mean(axis=1, keepdims=True)
    elif baseline == 'base flow':
        fluctuations = snapshots - baseFlow[:, None]
    else:
        raise ValueError('unknown baseline %r' % baseline)

    growthRates, frequencies, amplitudes, rank = exact_dmd(
        fluctuations, timeStep)

    selections = {}
    for ruleName, amplitudeFloor in SELECTION_RULES:
        try:
            selections[ruleName] = select_mode(
                growthRates, frequencies, amplitudes, amplitudeFloor)
        except RuntimeError as error:
            print('  %-34s %s' % (ruleName, error))
    growth, frequency, _ = selections[SELECTION_RULES[0][0]]

    record = {
        'name': name,
        'baseline': baseline,
        'growthRates': growthRates,
        'frequencies': frequencies,
        'amplitudes': amplitudes,
        'rank': rank,
        'numberSnapshots': snapshots.shape[1],
        'timeStep': timeStep,
        'growth': growth,
        'frequency': frequency,
        'selections': selections,
        'oscillatoryModes': list_oscillatory_modes(
            growthRates, frequencies, amplitudes),
        'energySlope': energy_slope(fluctuations, timeStep),
        'fluctuationNorm': np.linalg.norm(fluctuations, axis=0),
    }
    print('  %s   rank %d, N %d, dt %.4g s, E-slope %+.4f 1/s'
          % (name, rank, record['numberSnapshots'], timeStep,
             record['energySlope']))
    for ruleName, _ in SELECTION_RULES:
        if ruleName in selections:
            ruleGrowth, ruleFrequency, ruleAmplitude = selections[ruleName]
            print('      %-22s sigma %+8.4f 1/s   f %7.4f Hz   A %6.3f'
                  % (ruleName, ruleGrowth, ruleFrequency, ruleAmplitude))
    print('      strongest oscillatory modes: %s'
          % '  '.join('f=%.3f s=%+.3f (A=%.2f)' % mode
                      for mode in record['oscillatoryModes']), flush=True)
    return record


def _dimensionless(growth, frequency):
    """Return a DNS growth rate and frequency in the FELiCS convention.

    Parameters
    ----------
    growth : float
        Growth rate in 1/s.
    frequency : float
        Frequency in Hz.

    Returns
    -------
    complex
        ``omega_r + i omega_i`` non-dimensionalised with ``D`` and ``U``.
    """
    timeScale = DIAMETER / FREE_STREAM_VELOCITY
    return complex(TWO_PI * frequency * timeScale, growth * timeScale)


def _variant_stem(name):
    """Return the file stem a variant's spectrum is stored under.

    Parameters
    ----------
    name : str
        Variant name built by :func:`main`.

    Returns
    -------
    str
        Path without an extension.
    """
    window, baseline = name.split(', minus ')
    return os.path.join(
        OUTPUT_DIRECTORY,
        '%s_%s' % (window.split()[0], baseline.replace(' ', '_')),
    )


def save_variant(record):
    """Write the spectrum and the scalars of one variant to disk.

    Parameters
    ----------
    record : dict
        A variant returned by :func:`run_variant`.
    """
    stem = _variant_stem(record['name'])
    np.save(stem + '_growth.npy', record['growthRates'])
    np.save(stem + '_freq.npy', record['frequencies'])
    np.save(stem + '_amp.npy', record['amplitudes'])
    np.savez(
        stem + '_extra.npz',
        rank=record['rank'],
        numberSnapshots=record['numberSnapshots'],
        timeStep=record['timeStep'],
        energySlope=record['energySlope'],
        fluctuationNorm=record['fluctuationNorm'],
        baseline=record['baseline'],
    )


def load_variant(name):
    """Rebuild one variant from the files :func:`save_variant` wrote.

    Parameters
    ----------
    name : str
        Variant name built by :func:`main`.

    Returns
    -------
    dict
        The same record :func:`run_variant` returns.
    """
    stem = _variant_stem(name)
    growthRates = np.load(stem + '_growth.npy')
    frequencies = np.load(stem + '_freq.npy')
    amplitudes = np.load(stem + '_amp.npy')
    with np.load(stem + '_extra.npz') as extra:
        scalars = {key: extra[key] for key in extra.files}

    selections = {}
    for ruleName, amplitudeFloor in SELECTION_RULES:
        try:
            selections[ruleName] = select_mode(
                growthRates, frequencies, amplitudes, amplitudeFloor)
        except RuntimeError:
            continue

    return {
        'name': name,
        'baseline': str(scalars['baseline']),
        'growthRates': growthRates,
        'frequencies': frequencies,
        'amplitudes': amplitudes,
        'rank': int(scalars['rank']),
        'numberSnapshots': int(scalars['numberSnapshots']),
        'timeStep': float(scalars['timeStep']),
        'growth': selections[SELECTION_RULES[0][0]][0],
        'frequency': selections[SELECTION_RULES[0][0]][1],
        'energySlope': float(scalars['energySlope']),
        'fluctuationNorm': scalars['fluctuationNorm'],
        'selections': selections,
        'oscillatoryModes': list_oscillatory_modes(
            growthRates, frequencies, amplitudes),
    }


def _draw_spectra(pdf, records):
    """Draw the four spectra, with the FELiCS eigenvalue marked on each.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    records : list of dict
        The variants of the study.
    """
    timeScale = DIAMETER / FREE_STREAM_VELOCITY
    felicsGrowth = FELICS_EIGENVALUE.imag / timeScale
    felicsFrequency = FELICS_EIGENVALUE.real / (TWO_PI * timeScale)

    figure, axesGrid = plt.subplots(2, 2, figsize=(11.69, 8.27))
    figure.suptitle(
        'DMD of the 0.5 D DNS: effect of the time window and of the baseline '
        'that is removed', fontsize=13)

    for axes, record in zip(axesGrid.ravel(), records):
        relativeAmplitude = record['amplitudes'] / record['amplitudes'].max()
        axes.scatter(
            record['growthRates'], record['frequencies'],
            s=20 + 180 * relativeAmplitude,
            facecolors='none', edgecolors='#1f4e79', linewidths=1.1,
            alpha=0.85, label='DMD modes (size ~ amplitude)',
        )
        markers = {'highest amplitude': ('s', '#c0392b'),
                   'least damped, A > 1 %': ('^', '#e08214'),
                   'least damped, A > 5 %': ('v', '#7b3294'),
                   'band 1-2 Hz': ('D', '#0b7285')}
        for ruleName, (marker, colour) in markers.items():
            if ruleName not in record['selections']:
                continue
            growth, frequency, _ = record['selections'][ruleName]
            axes.scatter([growth], [frequency], s=150, marker=marker,
                         facecolors=colour, edgecolors='k', linewidths=1.2,
                         zorder=6, label=ruleName)
        axes.scatter([felicsGrowth], [felicsFrequency], s=220, marker='*',
                     facecolors='#2ca25f', edgecolors='k', linewidths=1.2,
                     zorder=7, label='FELiCS eigenvalue')
        axes.axvline(0.0, ls='--', color='k', lw=1.0)
        axes.axhline(felicsFrequency, ls=':', color='#2ca25f', lw=1.0)
        axes.set_title(
            '%s\nrank %d, N = %d, dt = %.4g s'
            % (record['name'], record['rank'], record['numberSnapshots'],
               record['timeStep']),
            fontsize=10,
        )
        axes.set_xlabel(r'$\sigma$  [1/s]')
        axes.set_ylabel(r'$f$  [Hz]')
        axes.set_xlim(-2.5, 0.6)
        axes.set_ylim(-0.1, 2.6)
        axes.grid(True, ls=':', alpha=0.5)

    axesGrid[0, 0].legend(fontsize=7, loc='upper left')
    figure.text(
        0.5, 0.012,
        'The FELiCS eigenvalue is placed on these axes with '
        r'$\sigma = \omega_i U_\infty / D$ and $f = \omega_r U_\infty / 2\pi D$, '
        'the only conversion used in this report. Its frequency is the dotted '
        'line.',
        ha='center', fontsize=8.5,
    )
    figure.tight_layout(rect=[0, 0.03, 1, 0.94])
    pdf.savefig(figure)
    plt.close(figure)


def _draw_comparison(pdf, records):
    """Draw the table of every variant and rule against the FELiCS eigenvalue.

    Parameters
    ----------
    pdf : matplotlib.backends.backend_pdf.PdfPages
        The open PDF.
    records : list of dict
        The variants of the study.
    """
    felicsStrouhal = FELICS_EIGENVALUE.real / TWO_PI
    felicsRatio = FELICS_EIGENVALUE.imag / FELICS_EIGENVALUE.real

    header = [
        'window', 'baseline', 'selection rule', 'A',
        r'$f$ [Hz]', r'$\sigma$ [1/s]',
        r'$\omega_r$', r'$\omega_i$', 'St',
        r'$\Delta$St [%]', r'$\omega_i/\omega_r$',
    ]
    rows = []
    highlighted = []
    for record in records:
        window = record['name'].split(',')[0].replace(' window', '')
        for ruleName, _ in SELECTION_RULES:
            if ruleName not in record['selections']:
                continue
            growth, frequency, amplitude = record['selections'][ruleName]
            eigenvalue = _dimensionless(growth, frequency)
            strouhal = eigenvalue.real / TWO_PI
            rows.append([
                window,
                record['baseline'],
                ruleName,
                '%.3f' % amplitude,
                '%.4f' % frequency,
                '%+.4f' % growth,
                '%.4f' % eigenvalue.real,
                '%+.4f' % eigenvalue.imag,
                '%.4f' % strouhal,
                '%+.1f' % (100.0 * (felicsStrouhal - strouhal) / strouhal),
                '%+.4f' % (eigenvalue.imag / eigenvalue.real),
            ])
            highlighted.append(
                abs(felicsStrouhal - strouhal) / felicsStrouhal < 0.15)

    rows.append([
        'FELiCS t0.5D', 'steady base flow', 'leading eigenvalue', '-',
        '%.4f' % (FELICS_EIGENVALUE.real
                  / (TWO_PI * DIAMETER / FREE_STREAM_VELOCITY)),
        '%+.4f' % (FELICS_EIGENVALUE.imag
                   / (DIAMETER / FREE_STREAM_VELOCITY)),
        '%.4f' % FELICS_EIGENVALUE.real,
        '%+.4f' % FELICS_EIGENVALUE.imag,
        '%.4f' % felicsStrouhal,
        '-',
        '%+.4f' % felicsRatio,
    ])
    highlighted.append(False)

    figure = plt.figure(figsize=(11.69, 8.27))
    figure.suptitle(
        'Every window, baseline and selection rule against the FELiCS '
        'eigenvalue of t0.5D', fontsize=13, y=0.96)

    axes = figure.add_axes([0.02, 0.47, 0.96, 0.42])
    axes.axis('off')
    table = axes.table(
        cellText=rows, colLabels=header, cellLoc='center', loc='center')
    table.auto_set_font_size(False)
    table.set_fontsize(7.5)
    table.scale(1.0, 1.30)

    # The first three columns carry words, the rest numbers, so the equal
    # widths matplotlib defaults to truncate the labels.
    columnWidths = [0.09, 0.11, 0.13] + [0.075] * (len(header) - 3)
    total = sum(columnWidths)
    for (rowIndex, columnIndex), cell in table.get_celld().items():
        cell.set_width(columnWidths[columnIndex] / total)

    for column in range(len(header)):
        table[0, column].set_facecolor('#dfe6ee')
        table[0, column].set_text_props(weight='bold')
    for rowIndex, isClose in enumerate(highlighted, start=1):
        if isClose:
            for column in range(len(header)):
                table[rowIndex, column].set_facecolor('#e3f0dc')
    for column in range(len(header)):
        table[len(rows), column].set_facecolor('#fdf2e2')
        table[len(rows), column].set_text_props(weight='bold')

    axes = figure.add_axes([0.09, 0.06, 0.83, 0.24])
    for record in records:
        times = np.arange(record['numberSnapshots']) * record['timeStep']
        axes.semilogy(times, record['fluctuationNorm'], label=record['name'])
    axes.set_xlabel('time within the window  [s]')
    axes.set_ylabel(r"$\|u^\prime\|$")
    axes.set_title(
        'Fluctuation norm of each variant. Measured against the base flow the '
        'signal is still drifting away from it, so the run has not settled; '
        'measured against the window mean it decays.', fontsize=9)
    axes.grid(True, ls=':', alpha=0.5)
    axes.legend(fontsize=7.5)

    figure.text(
        0.02, 0.40,
        'Green rows are within 15 % of the FELiCS Strouhal number. The band of '
        'the last rule, 1.0-2.0 Hz, is read off the four DNS cases that '
        'reached a limit cycle, not off the eigenvalue.\n'
        r'$\omega_i/\omega_r$ is the one column free of any choice of $D$ and '
        r'$U_\infty$; see LSA_vs_DMD_scale_free_comparison.pdf. A = amplitude '
        'of the selected mode relative to the largest in its spectrum.\n'
        'The windows are short next to the shedding period of about 0.7 s: '
        '6 s is roughly nine cycles and 3 s roughly four, so the DMD resolves '
        'frequencies only to about 1/T, i.e. 0.17 and 0.33 Hz.',
        fontsize=8.5, va='top',
    )
    pdf.savefig(figure)
    plt.close(figure)


def draw_report(records):
    """Write the figure and table of the four variants.

    Parameters
    ----------
    records : list of dict
        The variants returned by :func:`run_variant`.
    """
    with PdfPages(OUTPUT_PDF) as pdf:
        _draw_spectra(pdf, records)
        _draw_comparison(pdf, records)
    print('written', OUTPUT_PDF)


def main():
    """Run the four decompositions and write the report."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--late-start',
        type=float,
        default=LATE_WINDOW[0],
        help='start of the late window in seconds',
    )
    parser.add_argument(
        '--report-only',
        action='store_true',
        help='redraw the report from the spectra already on disk',
    )
    arguments = parser.parse_args()

    os.makedirs(OUTPUT_DIRECTORY, exist_ok=True)
    windows = (
        ('full window %g-%g s' % FULL_WINDOW, FULL_WINDOW),
        ('late window %g-%g s' % (arguments.late_start, LATE_WINDOW[1]),
         (arguments.late_start, LATE_WINDOW[1])),
    )

    records = []
    for windowName, (windowStart, windowEnd) in windows:
        if arguments.report_only:
            for baseline in ('mean', 'base flow'):
                records.append(
                    load_variant('%s, minus %s' % (windowName, baseline)))
            continue

        print('%s' % windowName, flush=True)
        snapshots, baseFlow, timeValues, timeStep = read_snapshots(
            windowStart, windowEnd)
        for baseline in ('mean', 'base flow'):
            record = run_variant(
                '%s, minus %s' % (windowName, baseline),
                snapshots, baseFlow, timeStep, baseline,
            )
            save_variant(record)
            records.append(record)

    draw_report(records)


if __name__ == '__main__':
    main()
