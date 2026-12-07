"""DMD of the full-thickness (h/D = 1) stabilityFoam run, done like the other nine cases.

The snapshot selection, mean removal and exact DMD are imported unchanged from
``/home/iman/POD_real_velocity/dmd_all_cases.py``, the script behind the published
DMD of the other thicknesses, so this point is directly comparable with them:
every time directory in (0, 1000] s, thinned to at most 250 snapshots, minus the
temporal mean of the window, 99.99 % of the SVD energy retained.

The mode reported is the least-damped oscillatory one (largest growth rate with
f > 0), the rule of ``DMD_most_unstable_summary.txt`` and of the
``dmdLeastDamped*`` columns of ``LSA_vs_DMD_comparison.csv``.

Writes ``DMD_full_D/dmd/`` (full spectrum, summary) and ``DMD_full_D/dmd_result.csv``
(the one row the thickness figure reads). Dimensionless values use D = 0.1 m and
U = 1 m/s: ``Re(lambda) = sigma * D / U`` and ``St = f * D / U``.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

# Standard library
import csv
import os
import sys

# Third party
import numpy

sys.path.insert(0, P('/home/iman/POD_real_velocity'))

# Local
from dmd_all_cases import (  # noqa: E402
    MODES_WANTED,
    dmd,
    dominant_shedding,
    energy_growth_slope,
    load_raw,
)

STUDY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# The paper-procedure run (simpleFoam UB + 0.01 kick -> stabilityFoam, t = 0-20 s). The
# first run in STUDY/stability had a symmetric seed and never shed: its DMD is kept in
# dmd_symmetric_seed_INVALID/. Only the 200 times load_raw keeps (every 4th of the 800
# written) are reconstructed, U only, for disk space.
CASE = os.path.join(STUDY, 'paper_procedure', 'stability')
OUTPUT = os.path.join(STUDY, 'dmd')
RESULT = os.path.join(STUDY, 'dmd_result.csv')
DIAMETER = 0.1
FREE_STREAM_VELOCITY = 1.0
THICKNESS = 1.0


def main():
    os.makedirs(OUTPUT, exist_ok=True)
    fluctuation, time_step, number_snapshots = load_raw({'path': CASE})
    growth, frequency, amplitude, rank = dmd(
        fluctuation,
        time_step,
        rank_min=min(MODES_WANTED, fluctuation.shape[1] - 1),
    )
    slope = energy_growth_slope(fluctuation, time_step)
    growth_dominant, frequency_dominant = dominant_shedding(growth, frequency, amplitude)

    oscillatory = numpy.where(frequency > 1e-6)[0]
    least_damped = oscillatory[numpy.argmax(growth[oscillatory])]
    sigma = float(growth[least_damped])
    frequency_least_damped = float(frequency[least_damped])

    numpy.save(os.path.join(OUTPUT, 'DMD_growth.npy'), growth)
    numpy.save(os.path.join(OUTPUT, 'DMD_freq.npy'), frequency)
    numpy.save(os.path.join(OUTPUT, 'DMD_amp.npy'), amplitude)

    scale = DIAMETER / FREE_STREAM_VELOCITY
    lines = [
        'DMD of the full-thickness stabilityFoam run (method of dmd_all_cases.py)',
        f'rank {rank}, N {number_snapshots}, dt {time_step:.4g} s',
        f'energy-norm slope d/dt ln||u\'|| = {slope:+.4f} 1/s',
        f'highest-amplitude oscillatory mode: sigma = {growth_dominant:+.4f} 1/s, '
        f'f = {frequency_dominant:.4f} Hz',
        f'least-damped oscillatory mode:      sigma = {sigma:+.4f} 1/s, '
        f'f = {frequency_least_damped:.4f} Hz',
        f'  -> Re(lambda) = {sigma * scale:+.5f}, St = {frequency_least_damped * scale:.5f}',
        '',
        f'{"#":>3}{"amp(rel)":>11}{"sigma[1/s]":>12}{"f[Hz]":>10}',
    ]
    order = numpy.argsort(amplitude)[::-1][:MODES_WANTED]
    for position, index in enumerate(order, 1):
        lines.append(
            f'{position:3d}{amplitude[index] / amplitude.max():11.4f}'
            f'{growth[index]:12.4f}{frequency[index]:10.4f}'
        )
    summary = '\n'.join(lines)
    print(summary)
    with open(os.path.join(OUTPUT, 'DMD_summary.txt'), 'w') as handle:
        handle.write(summary + '\n')

    with open(RESULT, 'w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['caseName', 'thickness', 'growthRate', 'strouhal', 'sigma', 'frequency'])
        writer.writerow([
            'full_D',
            THICKNESS,
            sigma * scale,
            frequency_least_damped * scale,
            sigma,
            frequency_least_damped,
        ])
    print('wrote', RESULT)


if __name__ == '__main__':
    main()
