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
"""Export the leading global mode of every case as a ParaView-readable field.

FELiCS writes each mode as ``ux``, ``uy`` and ``p``, split into real and
imaginary parts; it does not write vorticity, which is what the wake structure
is normally looked at in. This script loads the leading mode of a case, computes
its vorticity on the same finite element space with
``Field.get_vorticity_field``, and writes it next to a copy of the mode itself
into a per-case folder that ParaView can open directly.

The leading mode is searched over every analysis directory of a case, because a
shift-invert solve only returns the eigenvalues near its shift: for the thicker
plates the least damped mode lies on the branch found by ``branch_search``, not
in ``modal_analysis``.

    python tools/export_leading_mode_vorticity.py                # every case
    python tools/export_leading_mode_vorticity.py t0.5D t0.8D    # named cases

Open ``<case>/vorticityz/vorticity_z.xmf`` in ParaView.
"""

# Standard libraries
import argparse
import os
import sys

# Third party libraries
import numpy as np

# Local Libraries and methods
from FELiCS.Fields.Mode import Mode
from FELiCS.IO.Reader import Reader
from FELiCS.IO.Writer import Writer
from FELiCS.Misc.logging import Logger
from FELiCS.Parameters.Config import Config
from FELiCS.SpaceDisc.FEMSpaces import FEMSpaces

from convert_spectra_to_lambda import STUDY_ROOT, rotate_to_lambda
from mode_field_extraction import _leading_mode_file

# Analysis directories a case may hold, in the order they are searched
ANALYSIS_DIRECTORIES = (
    'modal_analysis',
    'modal_analysis_scan',
    'branch_search',
    'modal_analysis_lambda',
)

EXPORT_DIRECTORY_NAME = 'vorticityz'

logger = Logger.get_logger("felics")


def case_directories(caseName):
    """Return the output directories of a case that exist.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    list of str
        Absolute paths of the ``output_dir`` folders holding mode files.
    """
    directories = []
    for analysis in ANALYSIS_DIRECTORIES:
        outputDirectory = os.path.join(
            STUDY_ROOT,
            caseName,
            analysis,
            'output_dir',
        )
        if os.path.isdir(outputDirectory):
            directories.append(outputDirectory)
    return directories


def export_case(caseName):
    """Write the leading mode and its vorticity of one case.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    dict or None
        Summary of what was written, or None if the case holds no mode files.
    """
    directories = case_directories(caseName)
    if not directories:
        return None

    modeFilePath, omega = _leading_mode_file(*directories)
    analysisDirectory = os.path.dirname(os.path.dirname(modeFilePath))

    # the settings file next to the mode guarantees the same mesh and the same
    # finite element spaces the mode was computed on
    settingsFilePath = os.path.join(analysisDirectory, 'modal.json')
    if not os.path.isfile(settingsFilePath):
        raise RuntimeError('no modal.json next to %s' % modeFilePath)

    # Config resolves the mesh path relative to the working directory
    previousDirectory = os.getcwd()
    os.chdir(analysisDirectory)
    try:
        param = Config()
        param.import_from_file('modal.json')
        mesh = param.get_mesh()
        femSpaces = FEMSpaces(param, mesh)
    finally:
        os.chdir(previousDirectory)

    outputDirectory = os.path.dirname(modeFilePath)
    mode = Mode(
        femSpaces.VMixed,
        mesh,
        isStateVector = True,
        analysisType = 'Modal',
        modeType = 'Direct',
    )
    reader = Reader(
        sourceDir = outputDirectory,
        needInterpolation = False,
    )
    mode.import_data(
        reader,
        outputDirectory,
        importFileName = os.path.basename(modeFilePath),
    )

    velocity = mode.get_list_of_sub_fields()[0]
    vorticity = velocity.get_vorticity_field()

    exportDirectory = os.path.join(STUDY_ROOT, caseName, EXPORT_DIRECTORY_NAME)
    writer = Writer(
        mesh,
        exportDirectory,
    )
    vorticity.export_to_h5(writer, 'leading_mode_vorticity')
    mode.export_to_h5(writer, 'leading_mode')

    return dict(
        case = caseName,
        source = os.path.relpath(modeFilePath, STUDY_ROOT),
        omega = omega,
        eigenvalue = rotate_to_lambda(omega),
        exportDirectory = os.path.relpath(exportDirectory, STUDY_ROOT),
    )


def all_case_names():
    """Return every case directory of the study.

    Returns
    -------
    list of str
        Case directory names, sorted.
    """
    excluded = ('DMD_first_unstable_cases', 'dmd_0.5D_late_window', 'figures', 'tools')
    return sorted(
        name for name in os.listdir(STUDY_ROOT)
        if os.path.isdir(os.path.join(STUDY_ROOT, name)) and name not in excluded
    )


def main():
    """Export the leading mode of the requested cases."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'cases',
        nargs = '*',
        help = 'case directories to export; every case when omitted',
    )
    arguments = parser.parse_args()

    caseNames = arguments.cases if arguments.cases else all_case_names()

    written = []
    failed = []
    for caseName in caseNames:
        try:
            summary = export_case(caseName)
        except Exception as error:
            failed.append((caseName, str(error)))
            print('FAILED %-14s %s' % (caseName, str(error)[:90]), flush=True)
            continue
        if summary is None:
            print('skipped %-14s no mode files' % caseName, flush=True)
            continue
        written.append(summary)
        print('%-14s lambda = %+.6f %+.6fj  <- %s'
              % (summary['case'],
                 summary['eigenvalue'].real,
                 summary['eigenvalue'].imag,
                 summary['source']), flush=True)

    print('\nExported %d cases, %d failed.' % (len(written), len(failed)))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
