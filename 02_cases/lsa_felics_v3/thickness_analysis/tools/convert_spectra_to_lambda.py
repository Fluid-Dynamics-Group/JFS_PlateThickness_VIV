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
"""Rotate every spectrum of the study into the lambda (growth-rate) convention.

FELiCS writes its modal spectra as the complex angular frequency of the ansatz
exp(-j*omega*t), for which the growth rate is the imaginary part. The textbook
convention uses exp(lambda*t), for which it is the real part. The two are the
same statement rotated by 90 degrees,

    lambda = -j * omega            (direct modes)
    lambda = +j * omega            (adjoint modes, whose operator conjugates j)

so no case has to be solved again: this script converts the spectra that are
already on disk, exactly, and writes a 'spectrum_lambda.csv' next to every
'spectrum.csv' it finds. A run of the case through the lambda build of FELiCS
reproduces these numbers to machine precision for the converged modes; only the
least converged tail of a shift-invert basis drifts, and then by about 1e-5.

It also writes 'leading_modes_lambda.csv' at the top of the study, holding the
leading eigenvalue of every case in the lambda convention.

    python tools/convert_spectra_to_lambda.py
"""

# Standard libraries
import csv
import math
import os
import re

STUDY_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUMMARY_FILE_PATH = os.path.join(STUDY_ROOT, 'leading_modes_lambda.csv')

# Directories that hold DMD results rather than FELiCS spectra
EXCLUDED_TOP_LEVEL = ('DMD_first_unstable_cases', 'dmd_0.5D_late_window', 'figures', 'tools')

# Eigenvalues closer than this in the merged spectrum of a case are the same one
DUPLICATE_TOLERANCE = 1.0e-6


def rotate_to_lambda(omega, isAdjoint=False):
    """Return an eigenvalue of the omega convention in the lambda convention.

    Parameters
    ----------
    omega : complex
        Eigenvalue of the ansatz exp(-j*omega*t).
    isAdjoint : bool, optional
        Whether the eigenvalue belongs to the adjoint problem. The adjoint
        operator conjugates the imaginary unit, so its eigenvalues rotate the
        other way, which preserves lambda_adjoint = conj(lambda).

    Returns
    -------
    complex
        Eigenvalue of the ansatz exp(lambda*t).
    """
    return 1j * omega if isAdjoint else -1j * omega


def read_spectrum(filePath):
    """Read a FELiCS spectrum file.

    Parameters
    ----------
    filePath : str
        Path to a 'spectrum.csv' written by ``ModeCollection.export_spectrum_to_csv``.

    Returns
    -------
    list of str
        The column names.
    list of list of float
        One list of column values per row.
    """
    with open(filePath, 'r', newline='') as spectrumFile:
        reader = csv.reader(spectrumFile)
        header = next(reader)
        rows = [[float(value) for value in row] for row in reader if row]
    return header, rows


def convert_file(filePath):
    """Write the lambda-convention twin of one spectrum file.

    Parameters
    ----------
    filePath : str
        Path of the 'spectrum.csv' to convert.

    Returns
    -------
    str or None
        Path of the file written, or None if the spectrum was not in the omega
        convention and needed no conversion.
    """
    header, rows = read_spectrum(filePath)
    if not header or not header[0].startswith('omega'):
        return None

    outputPath = os.path.join(
        os.path.dirname(filePath),
        'spectrum_lambda.csv',
    )
    outputHeader = [name.replace('omega', 'lambda') for name in header]

    with open(outputPath, 'w', newline='') as outputFile:
        writer = csv.writer(outputFile)
        writer.writerow(outputHeader)
        for row in rows:
            converted = []
            for column in range(0, len(row) - 1, 2):
                isAdjoint = 'adjoint' in header[column]
                eigenvalue = rotate_to_lambda(
                    complex(row[column], row[column + 1]),
                    isAdjoint,
                )
                converted.extend([
                    '%.18e' % eigenvalue.real,
                    '%.18e' % eigenvalue.imag,
                ])
            writer.writerow(converted)
    return outputPath


def find_spectra():
    """Return every FELiCS spectrum file of the study.

    Returns
    -------
    list of str
        Paths of the 'spectrum.csv' files, sorted.
    """
    spectra = []
    for root, directories, files in os.walk(STUDY_ROOT):
        relative = os.path.relpath(root, STUDY_ROOT)
        topLevel = relative.split(os.sep)[0]
        if topLevel in EXCLUDED_TOP_LEVEL:
            directories[:] = []
            continue
        if 'spectrum.csv' in files:
            spectra.append(os.path.join(root, 'spectrum.csv'))
    return sorted(spectra)


def case_parameter(caseName):
    """Return the sweep parameter a case belongs to.

    Parameters
    ----------
    caseName : str
        Directory name of the case, e.g. 't0.25D' or 'cylinder_Re100'.

    Returns
    -------
    str
        'thickness' or 'reynolds'.
    float
        Plate thickness over D, or the Reynolds number.
    """
    reynoldsMatch = re.match(r'^cylinder_Re(\d+)$', caseName)
    if reynoldsMatch:
        return 'reynolds', float(reynoldsMatch.group(1))

    thicknessMatch = re.match(r'^t(\d*\.?\d+)D(?:_r[\d.]+)?$', caseName)
    if thicknessMatch:
        return 'thickness', float(thicknessMatch.group(1))

    # the bodies without a swept plate: no plate at all, a plate of zero meshed
    # thickness, and the single full-diameter body
    if caseName == 'cylinder':
        return 'thickness', 0.0
    if caseName == 'thin':
        return 'thickness', 0.0
    if caseName == 'full_D':
        return 'thickness', 1.0
    return 'thickness', float('nan')


def leading_mode_of_case(caseDirectory):
    """Return the leading eigenvalue of a case, merged over all its analyses.

    Shift-invert returns only the eigenvalues nearest its shift, so a case that
    was also run with a wider scan or a branch search has its spectra merged
    before the leading mode is picked, exactly as PlotSpectrumAllCases does.

    Parameters
    ----------
    caseDirectory : str
        Absolute path of the case directory.

    Returns
    -------
    complex or None
        The eigenvalue of largest growth rate, in the lambda convention, or
        None if the case holds no spectrum.
    int
        Number of distinct eigenvalues merged.
    """
    eigenvalues = []
    for root, directories, files in os.walk(caseDirectory):
        if 'spectrum.csv' not in files:
            continue
        header, rows = read_spectrum(os.path.join(root, 'spectrum.csv'))
        if not header:
            continue
        isLambdaFile = header[0].startswith('lambda')
        for row in rows:
            eigenvalue = complex(row[0], row[1])
            if not isLambdaFile:
                eigenvalue = rotate_to_lambda(eigenvalue)
            if all(abs(eigenvalue - other) > DUPLICATE_TOLERANCE
                   for other in eigenvalues):
                eigenvalues.append(eigenvalue)

    if not eigenvalues:
        return None, 0
    return max(eigenvalues, key=lambda value: value.real), len(eigenvalues)


def main():
    """Convert every spectrum and write the summary table."""

    spectra = find_spectra()
    converted = []
    skipped = []
    for filePath in spectra:
        outputPath = convert_file(filePath)
        if outputPath is None:
            skipped.append(filePath)
        else:
            converted.append(outputPath)

    print('Converted %d spectra, skipped %d already in the lambda convention.'
          % (len(converted), len(skipped)))

    caseDirectories = sorted(
        name for name in os.listdir(STUDY_ROOT)
        if os.path.isdir(os.path.join(STUDY_ROOT, name))
        and name not in EXCLUDED_TOP_LEVEL
    )

    summary = []
    for caseName in caseDirectories:
        leading, count = leading_mode_of_case(os.path.join(STUDY_ROOT, caseName))
        if leading is None:
            continue
        sweep, value = case_parameter(caseName)
        summary.append(dict(
            case=caseName,
            sweep=sweep,
            parameter=value,
            eigenvalue=leading,
            strouhal=abs(leading.imag) / (2.0 * math.pi),
            nModes=count,
        ))

    summary.sort(key=lambda entry: (entry['sweep'], entry['parameter']))

    with open(SUMMARY_FILE_PATH, 'w', newline='') as summaryFile:
        writer = csv.writer(summaryFile)
        writer.writerow([
            'case',
            'sweep',
            'parameter',
            'lambda_r',
            'lambda_i',
            'strouhal',
            'unstable',
            'n_modes',
        ])
        for entry in summary:
            writer.writerow([
                entry['case'],
                entry['sweep'],
                '%g' % entry['parameter'],
                '%.9f' % entry['eigenvalue'].real,
                '%.9f' % entry['eigenvalue'].imag,
                '%.6f' % entry['strouhal'],
                'yes' if entry['eigenvalue'].real > 0.0 else 'no',
                entry['nModes'],
            ])

    print('Wrote %s with %d cases.' % (SUMMARY_FILE_PATH, len(summary)))
    unstableCount = sum(1 for entry in summary if entry['eigenvalue'].real > 0.0)
    print('%d of %d cases have a growing leading mode.'
          % (unstableCount, len(summary)))


if __name__ == '__main__':
    main()
