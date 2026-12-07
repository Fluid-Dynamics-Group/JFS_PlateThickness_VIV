#!/bin/bash
# Wait for the branch search to finish, then report every eigenvalue it found,
# flagging any with a positive growth rate.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

while pgrep -f "run_branch_search.sh" > /dev/null; do
    sleep 60
done
cat "$STUDY/run_branch_search.out"

cd "$STUDY"
$PY - <<'PYEOF'
import glob

import h5py
import numpy as np

dnsStrouhal = {'t0.775D': 0.145, 't0.8D': None, 'full_D': 0.120}

for case in ['t0.775D', 't0.8D', 'full_D']:
    files = glob.glob('%s/branch_search/output_dir/Mode_*.h5' % case)
    if not files:
        print('%-9s no modes written - check branch_search/modal.log' % case)
        continue
    omegas = []
    for name in files:
        with h5py.File(name, 'r') as handle:
            omegas.append(complex(np.atleast_1d(handle['omega'][()]).ravel()[0]))
    omegas.sort(key=lambda value: -value.imag)
    unstable = [value for value in omegas if value.imag > 0.0]
    print('\n%-9s %d eigenvalues, omega_r in [%.3f, %.3f]'
          % (case, len(omegas),
             min(v.real for v in omegas), max(v.real for v in omegas)))
    print('  leading   %.6f%+.6fj   St = %.4f'
          % (omegas[0].real, omegas[0].imag, omegas[0].real / (2 * np.pi)))
    print('  unstable  %d' % len(unstable))
    for value in unstable[:5]:
        print('     %.6f%+.6fj   St = %.4f'
              % (value.real, value.imag, value.real / (2 * np.pi)))
    target = dnsStrouhal.get(case)
    if target:
        want = 2 * np.pi * target
        near = min(omegas, key=lambda value: abs(value.real - want))
        print('  DNS St %.3f -> omega_r %.3f ; nearest %.6f%+.6fj (St %.4f)'
              % (target, want, near.real, near.imag, near.real / (2 * np.pi)))
PYEOF
