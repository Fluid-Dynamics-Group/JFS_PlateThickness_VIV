#!/usr/bin/env python3
"""DMD of the 0.4 D and 0.7 D runs on uniformly sampled windows only.

The published DMD of these two cases (``dmd.py``, ``DMD_all_cases_summary.txt``)
took every written time of the run, thinned to about 250 snapshots, and gave
the decomposition the *median* spacing as its time step. Both runs changed
their write interval part-way through, so the snapshot series was not uniform:

* 0.4 D: 199 gaps of 0.02 s up to t = 3.985 s, one gap of 1.04 s, then
  49 gaps of 0.1 s, all treated as 0.02 s;
* 0.7 D: 154 gaps of 0.045 s up to t = 6.9 s, then 79 gaps of 0.9 s, all
  treated as 0.045 s (and 0.9 s is longer than the 0.7 s shedding period).

Exact DMD assumes one constant step, so every eigenvalue of those two spectra
is distorted. That is where the comb of equally damped modes and the nearly
stationary "least damped" modes (St = 0.014 and 0.005) of
``LSA_vs_DMD_comparison.csv`` come from. The other cases were sampled
uniformly.

Here each window is a stretch of constant write interval:

* 0.4 D: the raw fields no longer exist, so the snapshots are rebuilt from the
  ten POD modes saved by the POD study (as ``dmd.py`` already did for 0.2 D and
  0.775 D). The window is 0.005-3.985 s at 0.02 s, the same window as the
  published 0.6 D DMD. No ``UB`` is left for this case, so only the window mean
  is removed.
* 0.7 D: raw fields with ``UB``. Window 0.005-6.935 s (written every 0.005 s)
  thinned to 0.04 s, about the window mean and about ``UB``. Only this part
  of the case directory is the linearised ``stabilityFoam`` run: from t = 7 s
  on it holds a nonlinear ``pimpleFoam`` continuation (no ``UB``/``phiB``),
  which the published DMD mixed in as well.

Result (2026-10-31): 0.4 D gives St 0.1117, R -0.0217 under every amplitude
floor from 0.1 to 5 % (FELiCS: 0.1160, -0.0337). 0.7 D has no robust leading
mode: the published rule (least damped, A > 0.1 %) lands on a 0.2 % noise mode
with R > 0, and the other rules give St 0.15-0.17 with R between -0.002 and
-0.06, so the 0.7 D DMD point is withdrawn rather than replaced.

The decomposition and the selection rules are those of
``dmd_late_window.py``, imported unchanged.

Usage
-----
``/usr/bin/python3 dmd_uniform_windows.py``  (fluidfoam is needed for 0.7 D)
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

# Standard libraries
import csv
import glob
import os

# Third-party libraries
import fluidfoam
import numpy as np

# Local Libraries and methods
from dmd_late_window import (
    SELECTION_RULES,
    energy_slope,
    exact_dmd,
    list_oscillatory_modes,
    select_mode,
)
from study_cases import STUDY_DIRECTORY

POD_DIRECTORY = (P('/media/iman/data/sorting_documentation_stability_analysis/'
                 'rigid_case/POD_modes/POD_each_case'))
CASE_07D = P('/media/iman/Expansion/ubuntu_system/0.7D')
OUTPUT_DIRECTORY = os.path.join(STUDY_DIRECTORY, 'dmd_uniform_windows')
OUTPUT_CSV = os.path.join(OUTPUT_DIRECTORY, 'dmd_uniform_windows.csv')

TIME_SCALE = 0.1 / 1.0
TWO_PI = 2.0 * np.pi
UNIFORM_TOLERANCE = 1.0e-6

# FELiCS base-flow eigenvalues (LSA_vs_DMD_comparison.csv), for the printout.
FELICS = {
    '0.4D': complex(0.7287575853129473, -0.03365529395109608),
    '0.7D': complex(0.8902016099317449, -0.013311241244987521),
}


def _check_uniform(times):
    """Return the constant step of a time series, or raise if it has none.

    Parameters
    ----------
    times : ndarray
        Snapshot times in seconds.

    Returns
    -------
    float
        The time step in seconds.
    """
    steps = np.diff(times)
    if np.max(np.abs(steps - steps[0])) > UNIFORM_TOLERANCE:
        raise RuntimeError('non-uniform window: steps %g-%g s'
                           % (steps.min(), steps.max()))
    return float(steps[0])


def pod_window(caseTag, windowStart, windowEnd):
    """Return POD coefficients of one window; the basis is orthonormal.

    Exact DMD of ``Phi @ a`` equals exact DMD of ``a`` when the columns of
    ``Phi`` are orthonormal, so the coefficients are decomposed directly.

    Parameters
    ----------
    caseTag : str
        Case name in the POD study.
    windowStart, windowEnd : float
        Window bounds in seconds (both inclusive).

    Returns
    -------
    tuple of (ndarray, ndarray)
        Coefficient matrix of the window and its times.
    """
    dataDirectory = os.path.join(POD_DIRECTORY, caseTag, 'data')
    modes = np.load(os.path.join(dataDirectory, 'POD_modes.npy'), mmap_mode='r')
    gram = modes.T @ modes
    if np.max(np.abs(gram - np.eye(gram.shape[0]))) > 1.0e-8:
        raise RuntimeError('POD modes of %s are not orthonormal' % caseTag)
    coefficients = np.load(os.path.join(dataDirectory, 'POD_time_coeffs.npy'))
    times = np.load(os.path.join(dataDirectory, 'times.npy'))
    inWindow = (times >= windowStart - 1.0e-9) & (times <= windowEnd + 1.0e-9)
    return coefficients[:, inWindow], times[inWindow]


def raw_window(caseDirectory, windowStart, windowEnd, step):
    """Read U (and the last UB) of one window, thinned to a constant step.

    Parameters
    ----------
    caseDirectory : str
        OpenFOAM case.
    windowStart, windowEnd : float
        Window bounds in seconds (both inclusive).
    step : float
        Wanted constant step; must be a multiple of the write interval.

    Returns
    -------
    tuple of (ndarray, ndarray, ndarray)
        Snapshot matrix (U_x stacked over U_y), base flow stacked the same
        way, and the snapshot times.
    """
    written = []
    for entry in glob.glob(os.path.join(caseDirectory, '*')):
        try:
            time = float(os.path.basename(entry))
        except ValueError:
            continue
        if max(windowStart - 1.0e-9, 0.0) < time <= windowEnd + 1.0e-9 \
                and os.path.isfile(os.path.join(entry, 'U')):
            written.append((time, os.path.basename(entry)))
    written.sort()

    chosen = [written[0]]
    for time, name in written[1:]:
        if time - chosen[-1][0] >= step - 1.0e-6:
            chosen.append((time, name))
    times = np.array([time for time, _ in chosen])
    _check_uniform(times)

    first = fluidfoam.readvector(caseDirectory, time_name=chosen[0][1],
                                 name='U', verbose=False)
    numberCells = first.shape[1]
    snapshots = np.empty((2 * numberCells, len(chosen)))
    for index, (_, name) in enumerate(chosen):
        field = fluidfoam.readvector(caseDirectory, time_name=name, name='U',
                                     verbose=False)
        snapshots[:numberCells, index] = field[0]
        snapshots[numberCells:, index] = field[1]

    firstBase = fluidfoam.readvector(caseDirectory, time_name=chosen[0][1],
                                     name='UB', verbose=False)
    lastBase = fluidfoam.readvector(caseDirectory, time_name=chosen[-1][1],
                                    name='UB', verbose=False)
    drift = np.max(np.abs(lastBase[:2] - firstBase[:2]))
    if drift > 1.0e-10:
        print('  warning: UB drifts by %.3e over the window' % drift)
    return snapshots, np.concatenate([lastBase[0], lastBase[1]]), times


def decompose(case, window, source, fluctuations, timeStep):
    """Run the DMD of one window and return one CSV row per selection rule.

    Parameters
    ----------
    case, window, source : str
        Labels of the variant.
    fluctuations : ndarray
        Snapshot matrix with the baseline removed.
    timeStep : float
        Constant step in seconds.

    Returns
    -------
    list of dict
        One row per selection rule.
    """
    growthRates, frequencies, amplitudes, rank = exact_dmd(fluctuations, timeStep)
    slope = energy_slope(fluctuations, timeStep)
    print('%s | %s | %s   N %d, dt %.4g s, rank %d, E-slope %+.4f 1/s'
          % (case, window, source, fluctuations.shape[1], timeStep, rank, slope))
    print('    strongest: %s' % '  '.join(
        'St=%.4f R=%+.4f (A=%.2f)' % (frequency * TIME_SCALE,
                                      growth * TIME_SCALE, amplitude)
        for frequency, growth, amplitude
        in list_oscillatory_modes(growthRates, frequencies, amplitudes)))

    rows = []
    for ruleName, amplitudeFloor in SELECTION_RULES + [('least damped, A > 0.1 %', 1.0e-3)]:
        try:
            growth, frequency, amplitude = select_mode(
                growthRates, frequencies, amplitudes, amplitudeFloor)
        except RuntimeError as error:
            print('    %-24s %s' % (ruleName, error))
            continue
        print('    %-24s St %.4f  R %+.4f  A %.3f'
              % (ruleName, frequency * TIME_SCALE, growth * TIME_SCALE, amplitude))
        rows.append({
            'case': case,
            'window': window,
            'source': source,
            'rule': ruleName,
            'nSnapshots': fluctuations.shape[1],
            'timeStep': timeStep,
            'rank': rank,
            'strouhal': frequency * TIME_SCALE,
            'growthRate': growth * TIME_SCALE,
            'relativeAmplitude': amplitude,
            'energySlope': slope * TIME_SCALE,
        })
    felics = FELICS[case]
    print('    FELiCS base flow:        St %.4f  R %+.4f'
          % (felics.real / TWO_PI, felics.imag), flush=True)
    return rows


def main():
    """Decompose the uniform windows of 0.4 D and 0.7 D and write the CSV."""
    os.makedirs(OUTPUT_DIRECTORY, exist_ok=True)
    rows = []

    coefficients, times = pod_window('0.4D_simplefoam', 0.0, 3.985)
    timeStep = _check_uniform(times)
    rows += decompose('0.4D', '%.3f-%.3f s' % (times[0], times[-1]),
                      'POD (10 modes), minus mean',
                      coefficients - coefficients.mean(axis=1, keepdims=True),
                      timeStep)

    for windowStart, windowEnd, step in ((0.0, 6.935, 0.04),):
        snapshots, baseFlow, times = raw_window(CASE_07D, windowStart, windowEnd, step)
        timeStep = _check_uniform(times)
        window = '%.3f-%.3f s' % (times[0], times[-1])
        rows += decompose('0.7D', window, 'raw, minus mean',
                          snapshots - snapshots.mean(axis=1, keepdims=True),
                          timeStep)
        rows += decompose('0.7D', window, 'raw, minus UB',
                          snapshots - baseFlow[:, None], timeStep)
        del snapshots

    with open(OUTPUT_CSV, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('written', OUTPUT_CSV)


if __name__ == '__main__':
    main()
