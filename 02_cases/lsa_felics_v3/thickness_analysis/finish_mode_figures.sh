#!/bin/bash
# Wait for the mesh-convergence run to finish, then compare its leading
# eigenvalue with the one computed on the standard mesh. The mode figures are
# already drawn - t0.2D_r1.5 is a convergence check, not a panel of the figure.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
FELICS_PY=${FELICS_PY:-python3}   # Python of the FELiCS conda env (INSTALL.md)

while pgrep -f "run_new_cases.sh" > /dev/null; do
    sleep 60
done
echo "=== t0.2D_r1.5 finished $(date +%T)"
tail -6 "$STUDY/run_new_cases.out"

cd "$STUDY/tools"
$FELICS_PY - <<'PYEOF'
import sys

import numpy as np

sys.path.insert(0, '.')
from mode_field_extraction import _leading_mode_file

reference = None
for case in ['t0.2D', 't0.2D_r1.5']:
    try:
        modeFile, omega = _leading_mode_file(
            '../%s/modal_analysis/output_dir' % case)
    except Exception as error:
        print('%-12s %s' % (case, error))
        continue
    print('%-12s omega = %.8f%+.8fj   St = %.6f'
          % (case, omega.real, omega.imag, omega.real / (2.0 * np.pi)))
    if reference is None:
        reference = omega
    else:
        print('%-12s |delta omega| = %.3e   (%.4f %% of |omega|)'
              % ('difference', abs(omega - reference),
                 100.0 * abs(omega - reference) / abs(reference)))
        print('%-12s growth rate %+.6f -> %+.6f'
              % ('', reference.imag, omega.imag))
PYEOF
echo "=== done $(date +%T)"
