"""Seed the full-domain stabilityFoam run with the half-domain simpleFoam base flow.

The stability mesh is ``mirrorMesh`` of the half mesh about y = 0, so every full-domain
cell centre is the exact mirror image of a half-domain one and the transfer is a
permutation plus a sign flip on Uy -- no interpolation.

Writes, in ``stability/0``:

- ``UB``: the base flow, frozen by stabilityFoam;
- ``U``: the base flow plus a uniform 0.01 m/s in x over the whole field;
- ``p``: the base-flow pressure.

Top/bottom walls (``wall1``) and the body (``obstacle``) are no-slip in every field.

Usage: python3 seed_stability.py <half-domain time directory name>
"""

# Standard library
import os
import re
import sys

# Third party
import numpy
from scipy.spatial import cKDTree

STUDY = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HALF = os.path.join(STUDY, 'base_flow_half')
FULL = os.path.join(STUDY, 'stability')
PERTURBATION_VELOCITY = 0.01

HEADER = '''FoamFile
{{
    version     2.0;
    format      ascii;
    class       {kind};
    location    "0";
    object      {name};
}}

dimensions      {dimensions};

internalField   nonuniform List<{element}>
{count}
(
{body}
)
;

boundaryField
{{
{boundary}
}}
'''

VELOCITY_BOUNDARY = '''    inlet        { type fixedValue; value uniform (1 0 0); }
    outlet       { type zeroGradient; }
    wall1        { type noSlip; }
    obstacle     { type noSlip; }
    symmetry     { type symmetryPlane; }
    frontAndBack { type empty; }'''

PRESSURE_BOUNDARY = '''    inlet        { type zeroGradient; }
    outlet       { type fixedValue; value uniform 0; }
    wall1        { type zeroGradient; }
    obstacle     { type zeroGradient; }
    symmetry     { type symmetryPlane; }
    frontAndBack { type empty; }'''


def read_internal_field(path):
    """Return the internal field of an ascii OpenFOAM field as an (n, m) array."""
    text = open(path).read()
    match = re.search(
        r'internalField\s+nonuniform\s+List<(scalar|vector)>\s*\n(\d+)\s*\n\(\n(.*?)\n\)\n;',
        text,
        re.S,
    )
    if match is None:
        raise ValueError(f'no nonuniform internalField in {path}')
    kind, count, body = match.group(1), int(match.group(2)), match.group(3)
    rows = body.split('\n')
    assert len(rows) == count, (len(rows), count)
    if kind == 'scalar':
        return numpy.array([float(row) for row in rows]).reshape(-1, 1)
    return numpy.array([[float(v) for v in row.strip()[1:-1].split()] for row in rows])


def write_field(name, values, boundary):
    if values.shape[1] == 1:
        kind, element, dimensions = 'volScalarField', 'scalar', '[0 2 -2 0 0 0 0]'
        body = '\n'.join(f'{v:.12g}' for v in values[:, 0])
    else:
        kind, element, dimensions = 'volVectorField', 'vector', '[0 1 -1 0 0 0 0]'
        body = '\n'.join('(' + ' '.join(f'{c:.12g}' for c in row) + ')' for row in values)
    path = os.path.join(FULL, '0', name)
    with open(path, 'w') as handle:
        handle.write(HEADER.format(
            kind=kind,
            name=name,
            dimensions=dimensions,
            element=element,
            count=len(values),
            body=body,
            boundary=boundary,
        ))
    print('wrote', path)


def main():
    half_time = sys.argv[1]
    half_centres = read_internal_field(os.path.join(HALF, half_time, 'C'))
    full_centres = read_internal_field(os.path.join(FULL, '0', 'C'))
    print(f'half cells {len(half_centres)}, full cells {len(full_centres)}')
    assert len(full_centres) == 2 * len(half_centres)

    folded = full_centres.copy()
    folded[:, 1] = numpy.abs(folded[:, 1])
    distance, index = cKDTree(half_centres).query(folded)
    print(f'largest mirror mismatch {distance.max():.3e}')

    # Set by the written precision of the cell centres; the smallest cell is ~3e-4 across.
    assert distance.max() < 1e-7, 'full mesh is not an exact mirror of the half mesh'
    assert len(set(index.tolist())) == len(half_centres)

    lower = full_centres[:, 1] < 0.0
    base_velocity = read_internal_field(os.path.join(HALF, half_time, 'U'))[index]
    base_velocity[lower, 1] *= -1.0
    base_pressure = read_internal_field(os.path.join(HALF, half_time, 'p'))[index]

    perturbed_velocity = base_velocity.copy()
    perturbed_velocity[:, 0] += PERTURBATION_VELOCITY

    write_field('UB', base_velocity, VELOCITY_BOUNDARY)
    write_field('U', perturbed_velocity, VELOCITY_BOUNDARY)
    write_field('p', base_pressure, PRESSURE_BOUNDARY)

    print(f'  Ux range {base_velocity[:, 0].min():.6f} .. {base_velocity[:, 0].max():.6f}')
    print(f'  Uy range {base_velocity[:, 1].min():.6f} .. {base_velocity[:, 1].max():.6f}')
    print(f'  sum(Uy) {base_velocity[:, 1].sum():+.3e}   (zero for a symmetric base flow)')


if __name__ == '__main__':
    main()
