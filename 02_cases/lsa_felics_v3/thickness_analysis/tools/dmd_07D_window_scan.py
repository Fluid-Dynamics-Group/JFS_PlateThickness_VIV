#!/usr/bin/env python3
"""Window scan of the 0.7 D linearised run, to settle its DMD point.

``dmd_uniform_windows.py`` found no robust leading mode for 0.7 D on the whole
linearised window (0.005-6.925 s): the early part holds the decay of the
initial condition, which the DMD spreads over many damped modes. Here the
perturbation ``U - UB`` is read once at 0.01 s and decomposed on windows that
start later and later, at two snapshot steps. A mode that is really the
leading eigenmode keeps its St and R as the window start moves; the
amplitude-ranked comb does not.

An independent check is taken from probes: the cross-stream perturbation
``u_y`` at wake points, whose Hilbert envelope gives R and whose zero
crossings give St, with no decomposition at all.

Usage
-----
``/usr/bin/python3 dmd_07D_window_scan.py``  (fluidfoam is needed)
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
from scipy.signal import hilbert

# Local Libraries and methods
from dmd_late_window import exact_dmd, energy_slope, select_mode
from study_cases import STUDY_DIRECTORY

CASE_07D = P('/media/iman/Expansion/ubuntu_system/0.7D')
CACHE = os.path.join(STUDY_DIRECTORY, 'dmd_uniform_windows',
                     '0.7D_perturbation_dt0.01.npz')
OUTPUT_CSV = os.path.join(STUDY_DIRECTORY, 'dmd_uniform_windows',
                          'dmd_07D_window_scan.csv')

READ_STEP = 0.01
WINDOW_END = 6.925
WINDOW_STARTS = (0.0, 1.0, 2.0, 3.0, 4.0)
SNAPSHOT_STEPS = (0.02, 0.04)
AMPLITUDE_FLOORS = (1.0e-3, 1.0e-2, 5.0e-2)
TIME_SCALE = 0.1 / 1.0
PROBES = ((0.3, 0.05), (0.5, 0.05), (0.8, 0.05))   # x, y in m (D = 0.1 m); off the centreline


def load_perturbation():
    """Return u - UB (U_x over U_y), the times and the cell centres."""
    if os.path.isfile(CACHE):
        data = np.load(CACHE)
        return data['perturbation'], data['times'], data['centres']
    written = []
    for entry in glob.glob(os.path.join(CASE_07D, '*')):
        try:
            time = float(os.path.basename(entry))
        except ValueError:
            continue
        if 0.0 < time <= WINDOW_END + 1.0e-9 and os.path.isfile(os.path.join(entry, 'U')):
            written.append((time, os.path.basename(entry)))
    written.sort()
    chosen = [written[0]]
    for time, name in written[1:]:
        if time - chosen[-1][0] >= READ_STEP - 1.0e-6:
            chosen.append((time, name))
    times = np.array([time for time, _ in chosen])
    steps = np.diff(times)
    assert np.max(np.abs(steps - READ_STEP)) < 1.0e-6, (steps.min(), steps.max())

    base = fluidfoam.readvector(CASE_07D, time_name=chosen[-1][1], name='UB',
                                verbose=False)
    numberCells = base.shape[1]
    perturbation = np.empty((2 * numberCells, len(chosen)))
    for index, (_, name) in enumerate(chosen):
        field = fluidfoam.readvector(CASE_07D, time_name=name, name='U',
                                     verbose=False)
        perturbation[:numberCells, index] = field[0] - base[0]
        perturbation[numberCells:, index] = field[1] - base[1]
        if index % 100 == 0:
            print('  read', name, flush=True)
    centres = np.array(fluidfoam.readmesh(CASE_07D, verbose=False))[:2].T
    np.savez(CACHE, perturbation=perturbation, times=times, centres=centres)
    return perturbation, times, centres


def probe_estimate(signal, times):
    """Return St and R of one probe signal from zero crossings and envelope."""
    signal = signal - np.polyval(np.polyfit(times, signal, 3), times)
    crossings = times[:-1][np.diff(np.sign(signal)) > 0]
    frequency = (len(crossings) - 1) / (crossings[-1] - crossings[0])
    envelope = np.abs(hilbert(signal))
    trim = slice(len(signal) // 10, -len(signal) // 10)
    growth = np.polyfit(times[trim], np.log(envelope[trim]), 1)[0]
    return frequency * TIME_SCALE, growth * TIME_SCALE


def main():
    """Scan window start and step; write one row per (window, step, floor)."""
    perturbation, times, centres = load_perturbation()
    numberCells = centres.shape[0]
    print('cached: %d snapshots, %.3f-%.3f s' % (len(times), times[0], times[-1]))

    rows = []
    for windowStart in WINDOW_STARTS:
        for snapshotStep in SNAPSHOT_STEPS:
            stride = int(round(snapshotStep / READ_STEP))
            selected = np.where(times >= windowStart + 1.0e-9)[0][::stride]
            block = perturbation[:, selected]
            growthRates, frequencies, amplitudes, rank = exact_dmd(block, snapshotStep)
            slope = energy_slope(block, snapshotStep)
            line = '%.1f-%.3f s dt %.2f N %3d rank %2d  E-slope/2 %+.4f |' % (
                windowStart, times[selected[-1]], snapshotStep, len(selected),
                rank, 0.5 * slope * TIME_SCALE)
            for amplitudeFloor in AMPLITUDE_FLOORS:
                growth, frequency, amplitude = select_mode(
                    growthRates, frequencies, amplitudes, amplitudeFloor)
                line += '  A>%g: St %.4f R %+.4f (%.3f)' % (
                    amplitudeFloor, frequency * TIME_SCALE, growth * TIME_SCALE,
                    amplitude)
                rows.append({
                    'windowStart': windowStart, 'windowEnd': times[selected[-1]],
                    'timeStep': snapshotStep, 'nSnapshots': len(selected),
                    'rank': rank, 'amplitudeFloor': amplitudeFloor,
                    'strouhal': frequency * TIME_SCALE,
                    'growthRate': growth * TIME_SCALE,
                    'relativeAmplitude': amplitude,
                    'halfEnergySlope': 0.5 * slope * TIME_SCALE,
                })
            print(line, flush=True)

    with open(OUTPUT_CSV, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('written', OUTPUT_CSV)

    for x, y in PROBES:
        cell = int(np.argmin(np.hypot(centres[:, 0] - x, centres[:, 1] - y)))
        for windowStart in WINDOW_STARTS:
            keep = times >= windowStart + 1.0e-9
            strouhal, growth = probe_estimate(
                perturbation[numberCells + cell, keep], times[keep])
            print('probe x=%.1f y=%.1f  from %.1f s:  St %.4f  R %+.4f'
                  % (x, y, windowStart, strouhal, growth))



if __name__ == '__main__':
    main()
