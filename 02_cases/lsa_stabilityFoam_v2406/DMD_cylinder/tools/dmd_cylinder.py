"""DMD of the bare-cylinder (h/D = 0, no plate) stabilityFoam run, done like full-D.

The snapshot selection, mean removal and exact DMD are imported unchanged from
``/home/iman/POD_real_velocity/dmd_all_cases.py``, the script behind the published
DMD of the other thicknesses, so this point is directly comparable with them:
every time directory in (0, 1000] s, thinned to at most 250 snapshots, minus the
temporal mean of the window, 99.99 % of the SVD energy retained.

The mode reported is the least-damped oscillatory one (largest growth rate with
f > 0), the rule of ``DMD_most_unstable_summary.txt`` and of the
``dmdLeastDamped*`` columns of ``LSA_vs_DMD_comparison.csv``.

Writes ``DMD_cylinder/dmd/`` (full spectrum, summary) and ``DMD_cylinder/dmd_result.csv``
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

sys.path.insert(0, str(_sys.modules['paths'].ROOT / '03_stability_POD_PCA' / 'DMD'))  # dmd_all_cases.py

# Local
from dmd_all_cases import (  # noqa: E402
    MODES_WANTED,
    dmd,
    dominant_shedding,
    energy_growth_slope,
    load_raw,
)

STUDY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# The paper-procedure run on the O-grid cylinder (same domain as full-D). It writes every
# 0.1 s, so load_raw keeps all 200 times -- the same snapshots as the full-D DMD.
CASE = os.path.join(STUDY, 'paper_procedure', 'stability')
OUTPUT = os.path.join(STUDY, 'dmd')
RESULT = os.path.join(STUDY, 'dmd_result.csv')
DIAMETER = 0.1
FREE_STREAM_VELOCITY = 1.0
THICKNESS = 0.0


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
        'DMD of the bare-cylinder stabilityFoam run (method of dmd_all_cases.py)',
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
            'cylinder',
            THICKNESS,
            sigma * scale,
            frequency_least_damped * scale,
            sigma,
            frequency_least_damped,
        ])
    print('wrote', RESULT)


if __name__ == '__main__':
    main()
