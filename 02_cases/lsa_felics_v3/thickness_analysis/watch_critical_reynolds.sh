#!/bin/bash
# Wait for the critical-Reynolds-number sweep, then locate the neutral point by
# linear interpolation of the growth rate and compare it with the benchmark.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

while pgrep -f "run_critical_reynolds.sh" > /dev/null; do
    sleep 60
done
cat "$STUDY/run_critical_reynolds.out"

cd "$STUDY"
$PY - <<'PYEOF'
import glob

import h5py
import numpy as np

REYNOLDS_NUMBERS = [44, 46, 47, 48, 50]

results = []
for reynoldsNumber in REYNOLDS_NUMBERS:
    files = glob.glob(
        'cylinder_Re%d/modal_analysis/output_dir/Mode_*.h5' % reynoldsNumber)
    if not files:
        print('Re = %-3d  no modes written' % reynoldsNumber)
        continue
    omegas = []
    for name in files:
        with h5py.File(name, 'r') as handle:
            omegas.append(complex(np.atleast_1d(handle['omega'][()]).ravel()[0]))
    leading = max(omegas, key=lambda value: value.imag)
    results.append((reynoldsNumber, leading))
    print('Re = %-3d  omega = %.6f%+.6fj   growth = %+.6f   St = %.5f'
          % (reynoldsNumber, leading.real, leading.imag,
             leading.imag, leading.real / (2.0 * np.pi)))

print()
for index in range(len(results) - 1):
    lowRe, lowOmega = results[index]
    highRe, highOmega = results[index + 1]
    if lowOmega.imag < 0.0 <= highOmega.imag:
        fraction = -lowOmega.imag / (highOmega.imag - lowOmega.imag)
        criticalRe = lowRe + fraction * (highRe - lowRe)
        criticalOmega = lowOmega.real \
            + fraction * (highOmega.real - lowOmega.real)
        print('NEUTRAL POINT (linear interpolation)')
        print('  Re_c = %.2f          benchmark 46.6 - 47.0' % criticalRe)
        print('  St_c = %.4f          benchmark ~0.117'
              % (criticalOmega / (2.0 * np.pi)))
        break
else:
    print('no sign change bracketed by the sampled Reynolds numbers')
PYEOF
