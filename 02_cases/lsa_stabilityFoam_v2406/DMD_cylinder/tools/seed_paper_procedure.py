"""Seed the bare-cylinder stabilityFoam from its simpleFoam run, as in Kant et al. (FMFP 2022).

The procedure of the paper, applied to ``paper_procedure/``:

1. ``base_flow``: simpleFoam on the full domain (the original ``full_stability``
   blockMeshDict; here the O-grid cylinder) for 8000 iterations, reconstructed;
2. ``stability/0``: the simpleFoam ``U`` of the chosen iteration renamed ``UB``
   (frozen base flow), ``U`` = ``UB`` + 0.01 m/s in x on the internal field only,
   ``p`` copied as it is.

Both runs share one mesh, so the fields are copied cell for cell. Boundary
conditions are kept exactly as simpleFoam wrote them.

Usage: python3 seed_paper_procedure.py <simpleFoam time directory name>
"""

# Standard library
import os
import re
import shutil
import sys

STUDY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'paper_procedure')  # -> data drive
BASE_FLOW = os.path.join(STUDY, 'base_flow')
STABILITY = os.path.join(STUDY, 'stability')
PERTURBATION_VELOCITY = 0.01

INTERNAL_VECTOR_FIELD = re.compile(
    r'(internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\(\n)(.*?)(\n\)\n;)',
    re.S,
)


def perturb(text):
    """Return ``text`` with PERTURBATION_VELOCITY added to every internal Ux."""
    match = INTERNAL_VECTOR_FIELD.search(text)
    if match is None:
        raise ValueError('no nonuniform vector internalField')
    rows = []
    for row in match.group(2).split('\n'):
        x, y, z = (float(value) for value in row.strip()[1:-1].split())
        rows.append(f'({x + PERTURBATION_VELOCITY:.12g} {y:.12g} {z:.12g})')
    return text[:match.start(2)] + '\n'.join(rows) + text[match.end(2):]


def main():
    source = os.path.join(BASE_FLOW, sys.argv[1])
    target = os.path.join(STABILITY, '0')
    os.makedirs(target, exist_ok=True)

    velocity = open(os.path.join(source, 'U')).read()
    base_velocity = re.sub(r'(object\s+)U;', r'\1UB;', velocity, count=1)
    with open(os.path.join(target, 'UB'), 'w') as handle:
        handle.write(base_velocity)
    with open(os.path.join(target, 'U'), 'w') as handle:
        handle.write(perturb(velocity))
    shutil.copy(os.path.join(source, 'p'), os.path.join(target, 'p'))
    print(f'seeded {target} from {source}')


if __name__ == '__main__':
    main()
