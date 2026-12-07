#!/bin/bash
# Wait for run_upper_transition.sh to finish, then summarise every case of the
# upper transition - both the continuation branch and the wide branch search -
# so the thickness at which the wake destabilises again can be read off.
set -u
STUDY=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)/02_cases/lsa_felics_v3/thickness_analysis
PY=${FELICS_PY:-python3}          # Python of the FELiCS conda env (INSTALL.md)

while pgrep -f "run_upper_transition" > /dev/null; do
    sleep 120
done
cat "$STUDY/run_upper_transition.out"

cd "$STUDY/tools"
# Redraw the study figures so that the new thicknesses appear in them.
$PY PlotSpectrumAllCases.py > "$STUDY/replot_after_upper_transition.log" 2>&1 \
    && echo "figures redrawn" || echo "figure redraw FAILED - see replot_after_upper_transition.log"

cd "$STUDY"
$PY - <<'PYEOF'
# Standard libraries
import csv
import os

CASES = [
    ('t0.7D', 0.700), ('t0.71D', 0.710), ('t0.72D', 0.720), ('t0.73D', 0.730),
    ('t0.74D', 0.740), ('t0.75D', 0.750), ('t0.76D', 0.760), ('t0.77D', 0.770),
    ('t0.775D', 0.775), ('t0.78D', 0.780), ('t0.79D', 0.790), ('t0.8D', 0.800),
]
TWO_PI = 6.283185307179586


def leading(path):
    """Return the least damped eigenvalue of a spectrum file, or None."""
    if not os.path.exists(path):
        return None
    eigenvalues = []
    with open(path, 'r', newline='') as handle:
        reader = csv.reader(handle)
        next(reader, None)
        for row in reader:
            if len(row) >= 2:
                eigenvalues.append(complex(float(row[0]), float(row[1])))
    if not eigenvalues:
        return None
    return max(eigenvalues, key=lambda omega: omega.imag)


print('%-9s %-6s %-34s %-34s' % ('case', 't/D', 'continuation branch', 'wide branch search'))
for name, ratio in CASES:
    columns = ['%-9s %-6.3f' % (name, ratio)]
    for directory in ('modal_analysis', 'branch_search'):
        omega = leading('%s/%s/output_dir/spectrum.csv' % (name, directory))
        if omega is None:
            columns.append('%-34s' % 'not solved')
        else:
            columns.append('%.6f%+.6fj St %.4f %-9s'
                           % (omega.real, omega.imag, omega.real / TWO_PI,
                              'UNSTABLE' if omega.imag > 0.0 else 'stable'))
    print(' '.join(columns))
PYEOF
