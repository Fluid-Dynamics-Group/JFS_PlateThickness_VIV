#  ___________________________________   _______________________________________________________
# /-----------------------------------\ /-------------------------------------------------------\
# |   (         (                (     |  This source code is part of FELiCS                     |
# |   )\ )     ) )        (      )\ )  |  (F)inite (E)lement (Li)nearized (C)ombustion (S)olver  |
# |  (()/(  (  (()/( (    )\   (()/(   |                                                         |
# |  /(_)) )\  /(_)))\  (((_)  /(_))   |  Licensed under the GNU GPLv3                           |
# |  (_)_)((_) (_)) ((_) )\___ (_))    |                                                         |
# |  | __|| __|| |   (_)((/ __|/ __|   |  (C) 2018-2025: The FELiCS Developers (www.felics.eu)   |
# |  | _| | _| | |__ | | | (__ \__ \   |  Visit          www.felics.eu                           |
# |  |_|  |___||____||_|  \___||___/   |  Contact        info@felics.eu                          |
# \___________________________________/ \_______________________________________________________/
#
"""Write the z-vorticity of every leading mode for ParaView and for Tecplot.

Post-processes what ``export_leading_mode_vorticity`` wrote, so no mesh is
loaded and no field is recomputed. Per case it writes, into
``<case>/vorticityz``:

``vorticity_z.xmf`` + ``vorticity_z.h5``
    for ParaView, referencing the ``mesh.h5`` already in that folder.
``vorticity_z.dat``
    for Tecplot, an ASCII finite element triangle zone. ASCII on purpose: the
    binary writer needs ``pytecplot``, which on this machine imports only
    through the ``tec360-env`` wrapper, while a ``.dat`` is read by every
    Tecplot version.

Both hold the same five variables:

``omega_z_real``, ``omega_z_imag``, ``omega_z_mag``
    the complex z-vorticity, phase fixed (see below), in the amplitude the
    solver produced.
``omega_z_real_unitnorm``, ``omega_z_mag_unitnorm``
    the same field divided by the L2 norm of the complex velocity over the
    near-wake window, which is what makes mode *shape* comparable between
    cases.

An eigenvector carries no absolute amplitude and no absolute phase, so raw real
parts of different cases are snapshots of different instants at arbitrary
scales. Both are fixed here the way ``mode_field_extraction`` does it: the mode
is rotated so that the transverse velocity is real and positive at the point
where its magnitude peaks inside the window, which picks the same instant of the
oscillation in every case.

    python tools/export_leading_mode_vorticity_fields.py              # every case
    python tools/export_leading_mode_vorticity_fields.py t0.5D t0.8D  # named cases
"""

# Standard libraries
import argparse
import os
import sys

# Third party libraries
import h5py
import numpy as np

# Local Libraries and methods
from convert_spectra_to_lambda import STUDY_ROOT, case_parameter
from study_cases import X_LIMITS, Y_LIMITS

EXPORT_DIRECTORY_NAME = 'vorticityz'
MESH_FILE_NAME = 'mesh.h5'
MODE_FILE_NAME = 'leading_mode.h5'
VORTICITY_FILE_NAME = 'leading_mode_vorticity.h5'

OUTPUT_BASE_NAME = 'vorticity_z'
VARIABLE_NAMES = [
    'omega_z_real',
    'omega_z_imag',
    'omega_z_mag',
    'omega_z_real_unitnorm',
    'omega_z_mag_unitnorm',
]

# enough digits to keep the field smooth, few enough to keep the file readable
VALUE_FORMAT = '%.8g'


def nodal_areas(x, y, triangles):
    """Return the area each node carries, a third of each triangle it touches.

    Parameters
    ----------
    x, y : numpy.ndarray
        Node coordinates.
    triangles : numpy.ndarray
        Triangle connectivity, zero based, shape (nElements, 3).

    Returns
    -------
    numpy.ndarray
        Area associated with every node.
    """
    firstX = x[triangles[:, 0]]
    firstY = y[triangles[:, 0]]
    secondX = x[triangles[:, 1]]
    secondY = y[triangles[:, 1]]
    thirdX = x[triangles[:, 2]]
    thirdY = y[triangles[:, 2]]

    doubleArea = np.abs(
        (secondX - firstX) * (thirdY - firstY)
        - (thirdX - firstX) * (secondY - firstY)
    )
    areas = np.zeros(len(x))
    for corner in range(3):
        np.add.at(
            areas,
            triangles[:, corner],
            doubleArea / 6.0,
        )
    return areas


def read_exported_case(exportDirectory):
    """Read mesh, velocity and vorticity of one exported case.

    Parameters
    ----------
    exportDirectory : str
        Directory written by ``export_leading_mode_vorticity``.

    Returns
    -------
    dict
        Node coordinates, connectivity, complex velocity components and the
        complex z-vorticity.
    """
    with h5py.File(os.path.join(exportDirectory, MESH_FILE_NAME), 'r') as handle:
        x = handle['coordinates/x'][:]
        y = handle['coordinates/y'][:]
        triangles = handle['cells/triangles'][:]

    with h5py.File(os.path.join(exportDirectory, MODE_FILE_NAME), 'r') as handle:
        velocityX = handle['ux_real'][:] + 1j * handle['ux_imag'][:]
        velocityY = handle['uy_real'][:] + 1j * handle['uy_imag'][:]

    with h5py.File(os.path.join(exportDirectory, VORTICITY_FILE_NAME), 'r') as handle:
        vorticity = handle['vorticity_real'][:] + 1j * handle['vorticity_imag'][:]

    return dict(
        x = x,
        y = y,
        triangles = triangles,
        velocityX = velocityX,
        velocityY = velocityY,
        vorticity = vorticity,
    )


def fix_phase_and_scale(fields):
    """Rotate the mode to a common instant and return the unit-norm scale.

    Parameters
    ----------
    fields : dict
        As returned by :func:`read_exported_case`.

    Returns
    -------
    numpy.ndarray
        The phase fixed complex z-vorticity.
    float
        Factor that divides the field to unit velocity norm over the window.
    """
    inWindow = (
        (fields['x'] > X_LIMITS[0]) & (fields['x'] < X_LIMITS[1])
        & (fields['y'] > Y_LIMITS[0]) & (fields['y'] < Y_LIMITS[1])
    )

    # the same reference the twelve-panel figures use: the peak of the
    # transverse velocity inside the near wake
    magnitudeY = np.where(inWindow, np.abs(fields['velocityY']), 0.0)
    referenceNode = int(np.argmax(magnitudeY))
    phase = np.exp(-1j * np.angle(fields['velocityY'][referenceNode]))

    # The grid version of this norm sums over uniformly spaced samples, which
    # approximates an area integral. On the unstructured mesh the nodes crowd
    # around the body, so the same measure needs the nodal areas as weights.
    areas = nodal_areas(fields['x'], fields['y'], fields['triangles'])
    squares = (
        np.abs(fields['velocityX'])**2 + np.abs(fields['velocityY'])**2
    )
    normalization = np.sqrt(np.sum(squares[inWindow] * areas[inWindow]))

    return fields['vorticity'] * phase, normalization


def build_variables(vorticity, normalization):
    """Return the five exported variables of a case.

    Parameters
    ----------
    vorticity : numpy.ndarray
        Phase fixed complex z-vorticity.
    normalization : float
        Unit-norm divisor.

    Returns
    -------
    list of numpy.ndarray
        Values in the order of ``VARIABLE_NAMES``.
    """
    magnitude = np.abs(vorticity)
    return [
        vorticity.real,
        vorticity.imag,
        magnitude,
        vorticity.real / normalization,
        magnitude / normalization,
    ]


def write_hdf5(filePath, values):
    """Write the exported variables to an HDF5 file.

    Parameters
    ----------
    filePath : str
        Path of the file to write.
    values : list of numpy.ndarray
        Values in the order of ``VARIABLE_NAMES``.
    """
    with h5py.File(filePath, 'w') as handle:
        for name, array in zip(VARIABLE_NAMES, values):
            handle.create_dataset(
                name,
                data = array,
            )


def write_xmf(filePath, dataFileName, numberOfNodes, numberOfElements):
    """Write the XDMF description ParaView reads.

    Parameters
    ----------
    filePath : str
        Path of the '.xmf' file to write.
    dataFileName : str
        Name of the HDF5 file holding the variables, next to the XMF.
    numberOfNodes, numberOfElements : int
        Size of the mesh the variables live on.
    """
    attributes = '\n'.join(
        '      <Attribute Name="%s" Center="Node" AttributeType="Scalar">\n'
        '        <DataItem Format="HDF" NumberType="Float" Precision="8" '
        'Dimensions="%d">\n'
        '          %s:/%s\n'
        '        </DataItem>\n'
        '      </Attribute>' % (name, numberOfNodes, dataFileName, name)
        for name in VARIABLE_NAMES
    )

    with open(filePath, 'w') as outputFile:
        outputFile.write(
            '<?xml version="1.0" ?>\n'
            '<Xdmf Version="2.0" xmlns:xi="http://www.w3.org/2001/XInclude">\n'
            '  <Domain>\n'
            '    <Grid Name="grid">\n'
            '      <Topology Type="Triangle" NumberOfElements="%d">\n'
            '        <DataItem Format="HDF" DataType="Int" Dimensions="%d 3">\n'
            '          %s:/cells/triangles\n'
            '        </DataItem>\n'
            '      </Topology>\n'
            '      <Geometry Type="X_Y">\n'
            '        <DataItem Format="HDF" NumberType="Float" Precision="8" '
            'Dimensions="%d">\n'
            '          %s:/coordinates/x\n'
            '        </DataItem>\n'
            '        <DataItem Format="HDF" NumberType="Float" Precision="8" '
            'Dimensions="%d">\n'
            '          %s:/coordinates/y\n'
            '        </DataItem>\n'
            '      </Geometry>\n'
            '%s\n'
            '    </Grid>\n'
            '  </Domain>\n'
            '</Xdmf>\n'
            % (
                numberOfElements,
                numberOfElements,
                MESH_FILE_NAME,
                numberOfNodes,
                MESH_FILE_NAME,
                numberOfNodes,
                MESH_FILE_NAME,
                attributes,
            )
        )


def write_tecplot(filePath, zoneName, title, x, y, triangles, values):
    """Write one finite element triangle zone in Tecplot ASCII format.

    Parameters
    ----------
    filePath : str
        Path of the '.dat' file to write.
    zoneName : str
        Name given to the zone, shown in the Tecplot zone list.
    title : str
        Title line of the file.
    x, y : numpy.ndarray
        Node coordinates.
    triangles : numpy.ndarray
        Triangle connectivity, zero based.
    values : list of numpy.ndarray
        Values in the order of ``VARIABLE_NAMES``.
    """
    with open(filePath, 'w') as outputFile:
        outputFile.write('TITLE = "%s"\n' % title)
        outputFile.write(
            'VARIABLES = "x", "y", %s\n'
            % ', '.join('"%s"' % name for name in VARIABLE_NAMES)
        )
        outputFile.write(
            'ZONE T="%s", NODES=%d, ELEMENTS=%d, DATAPACKING=BLOCK, '
            'ZONETYPE=FETRIANGLE\n' % (zoneName, len(x), len(triangles))
        )

        # BLOCK packing writes one variable after the other, which lets every
        # array go out in a single call instead of node by node
        for array in [x, y] + list(values):
            np.savetxt(
                outputFile,
                array,
                fmt = VALUE_FORMAT,
            )

        # Tecplot numbers nodes from one
        np.savetxt(
            outputFile,
            triangles + 1,
            fmt = '%d',
        )


def export_case(caseName):
    """Write both files of one case.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    dict or None
        Summary of what was written, or None if the case was not exported yet.
    """
    exportDirectory = os.path.join(STUDY_ROOT, caseName, EXPORT_DIRECTORY_NAME)
    if not os.path.isfile(os.path.join(exportDirectory, VORTICITY_FILE_NAME)):
        return None

    fields = read_exported_case(exportDirectory)
    vorticity, normalization = fix_phase_and_scale(fields)
    values = build_variables(vorticity, normalization)

    sweep, parameter = case_parameter(caseName)
    description = ('h/D = %g' % parameter if sweep == 'thickness'
                   else 'Re = %g' % parameter)

    hdf5Path = os.path.join(exportDirectory, OUTPUT_BASE_NAME + '.h5')
    xmfPath = os.path.join(exportDirectory, OUTPUT_BASE_NAME + '.xmf')
    tecplotPath = os.path.join(exportDirectory, OUTPUT_BASE_NAME + '.dat')

    write_hdf5(hdf5Path, values)
    write_xmf(
        xmfPath,
        OUTPUT_BASE_NAME + '.h5',
        len(fields['x']),
        len(fields['triangles']),
    )
    write_tecplot(
        tecplotPath,
        caseName,
        '%s (%s) leading global mode, z-vorticity' % (caseName, description),
        fields['x'],
        fields['y'],
        fields['triangles'],
        values,
    )

    return dict(
        case = caseName,
        nodes = len(fields['x']),
        elements = len(fields['triangles']),
        peak = float(np.max(np.abs(values[0]))),
        peakUnitNorm = float(np.max(np.abs(values[3]))),
        megabytes = os.path.getsize(tecplotPath) / 1.0e6,
    )


def all_case_names():
    """Return every case directory that holds an exported vorticity field.

    Returns
    -------
    list of str
        Case directory names, sorted.
    """
    return sorted(
        name for name in os.listdir(STUDY_ROOT)
        if os.path.isfile(os.path.join(
            STUDY_ROOT,
            name,
            EXPORT_DIRECTORY_NAME,
            VORTICITY_FILE_NAME,
        ))
    )


def main():
    """Write the ParaView and Tecplot files of the requested cases."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'cases',
        nargs = '*',
        help = 'case directories to export; every exported case when omitted',
    )
    arguments = parser.parse_args()

    caseNames = arguments.cases if arguments.cases else all_case_names()

    written = []
    for caseName in caseNames:
        summary = export_case(caseName)
        if summary is None:
            print('skipped %-14s no exported vorticity yet' % caseName, flush=True)
            continue
        written.append(summary)
        print('%-14s %7d nodes  peak %9.3e  peak/norm %9.3e  %5.1f MB'
              % (summary['case'],
                 summary['nodes'],
                 summary['peak'],
                 summary['peakUnitNorm'],
                 summary['megabytes']), flush=True)

    print('\nWrote %d cases, %.1f MB of Tecplot files.'
          % (len(written), sum(entry['megabytes'] for entry in written)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
