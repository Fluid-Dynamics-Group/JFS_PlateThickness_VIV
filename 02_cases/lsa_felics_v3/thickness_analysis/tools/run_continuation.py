#!/usr/bin/env python3
"""Drive the thickness study in continuation order.

For each case in turn the driver solves the base flow, runs the modal analysis
and reads back the leading eigenvalue. That eigenvalue becomes the shift
(``EigenValueGuess``) of the next thickness, which is what keeps the search
centred on the physical mode instead of on the advection branch.

Cases whose results are already present are skipped unless ``--force`` is given,
so the study can be resumed after an interruption.

Usage
-----
``python run_continuation.py [--force] [--from <caseName>] [--only <caseName> ...]``
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

# Standard libraries
import argparse
import csv
import json
import os
import subprocess
import sys

# Local Libraries and methods
from make_cases import CASES, STUDY_DIRECTORY

PYTHON_EXECUTABLE = sys.executable
FELICS_SRC = os.environ.get('FELICS_SRC') or os.path.dirname(P('/home/iman/FELICS/FELiCS/src/main.py'))
FELICS_MAIN = os.path.join(FELICS_SRC, 'main.py')   # export FELICS_SRC=<FELiCS clone>/src


def read_leading_eigenvalue(spectrumFilePath):
    """Return the least damped eigenvalue of a spectrum file.

    Parameters
    ----------
    spectrumFilePath : str
        Path of the ``spectrum.csv`` written by FELiCS.

    Returns
    -------
    complex or None
        The eigenvalue with the largest imaginary part, or None if the file
        holds no eigenvalues.
    """
    eigenvalues = []
    with open(spectrumFilePath, 'r', newline='') as spectrumFile:
        reader = csv.reader(spectrumFile)
        next(reader, None)
        for row in reader:
            if len(row) >= 2:
                eigenvalues.append(complex(float(row[0]), float(row[1])))
    if not eigenvalues:
        return None
    return max(eigenvalues, key=lambda omega: omega.imag)


def set_eigenvalue_guess(modalSettingsPath, guess):
    """Overwrite ``EigenValueGuess`` in a modal settings file.

    Parameters
    ----------
    modalSettingsPath : str
        Path of the ``modal.json`` to edit.
    guess : complex
        Shift to write, stored as a string so that FELiCS parses it as complex.
    """
    with open(modalSettingsPath) as settingsFile:
        settings = json.load(settingsFile)
    settings['Numerics']['EigenValueGuess'] = [
        '%.6f%+.6fj' % (guess.real, guess.imag)
    ]
    with open(modalSettingsPath, 'w') as settingsFile:
        json.dump(settings, settingsFile, indent=4)
        settingsFile.write('\n')


def run(command, workingDirectory, logPath):
    """Run a command, streaming its output to a log file.

    Parameters
    ----------
    command : list of str
        Command and arguments.
    workingDirectory : str
        Directory to run in.
    logPath : str
        File the combined output is written to.

    Raises
    ------
    RuntimeError
        If the command exits with a non-zero status.
    """
    with open(logPath, 'w') as logFile:
        completed = subprocess.run(
            command,
            cwd=workingDirectory,
            stdout=logFile,
            stderr=subprocess.STDOUT,
        )
    if completed.returncode != 0:
        raise RuntimeError(
            'command %s failed in %s, see %s'
            % (' '.join(command), workingDirectory, logPath)
        )


def solve_case(caseName, force):
    """Solve the base flow and the modal analysis of one case.

    Parameters
    ----------
    caseName : str
        Directory name of the case.
    force : bool
        Re-run even if results are already present.

    Returns
    -------
    complex or None
        The leading eigenvalue of the case.
    """
    caseDirectory = os.path.join(STUDY_DIRECTORY, caseName)
    modalDirectory = os.path.join(caseDirectory, 'modal_analysis')
    baseFlowFile = os.path.join(caseDirectory, 'base_flow_for_FELiCS.fel')
    spectrumFile = os.path.join(modalDirectory, 'output_dir', 'spectrum.csv')

    if not force and os.path.exists(spectrumFile):
        print('  %-10s already solved, skipping' % caseName)
        return read_leading_eigenvalue(spectrumFile)

    if force or not os.path.exists(baseFlowFile):
        print('  %-10s base flow ...' % caseName, flush=True)
        run(
            [PYTHON_EXECUTABLE, 'solveBaseFlow.py'],
            caseDirectory,
            os.path.join(caseDirectory, 'baseflow.log'),
        )

    # The modal run reads the mesh and the base flow from its own directory.
    for fileName in ('splitter_wake.msh', 'base_flow_for_FELiCS.fel'):
        linkPath = os.path.join(modalDirectory, fileName)
        if os.path.islink(linkPath) or os.path.exists(linkPath):
            os.remove(linkPath)
        os.symlink(os.path.join('..', fileName), linkPath)

    print('  %-10s modal analysis ...' % caseName, flush=True)
    run(
        [PYTHON_EXECUTABLE, FELICS_MAIN, '-f', 'modal.json'],
        modalDirectory,
        os.path.join(modalDirectory, 'modal.log'),
    )
    run(
        [PYTHON_EXECUTABLE, 'PlotSpectrumAnnotated.py'],
        modalDirectory,
        os.path.join(modalDirectory, 'plot.log'),
    )
    return read_leading_eigenvalue(spectrumFile)


def main():
    """Walk the cases in order, carrying the shift forward."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--force', action='store_true',
                        help='re-run cases that already have results')
    parser.add_argument('--from', dest='startCase', default=None,
                        help='start from this case, seeding from the previous one')
    parser.add_argument('--only', nargs='*', default=None,
                        help='run only these cases')
    arguments = parser.parse_args()

    names = [name for name, _, _, _ in CASES]
    if arguments.startCase:
        names = names[names.index(arguments.startCase):]
    if arguments.only:
        names = [name for name in names if name in arguments.only]

    results = {}
    previousEigenvalue = None
    for caseName in names:
        print('== %s' % caseName, flush=True)
        modalSettingsPath = os.path.join(
            STUDY_DIRECTORY, caseName, 'modal_analysis', 'modal.json'
        )
        # The first case keeps the shift written by make_cases.py; every later
        # case inherits the converged eigenvalue of the previous thickness.
        if previousEigenvalue is not None:
            set_eigenvalue_guess(modalSettingsPath, previousEigenvalue)
            print('  shift set to %.6f%+.6fj (from the previous case)'
                  % (previousEigenvalue.real, previousEigenvalue.imag))

        eigenvalue = solve_case(caseName, arguments.force)
        results[caseName] = eigenvalue
        if eigenvalue is None:
            print('  %-10s no eigenvalues returned' % caseName)
        else:
            print('  %-10s leading omega = %.6f%+.6fj  (growth %+.4f, St %.4f)'
                  % (caseName, eigenvalue.real, eigenvalue.imag,
                     eigenvalue.imag, eigenvalue.real / (2.0 * 3.141592653589793)))
            previousEigenvalue = eigenvalue

    summaryPath = os.path.join(STUDY_DIRECTORY, 'leading_modes.csv')
    with open(summaryPath, 'w', newline='') as summaryFile:
        writer = csv.writer(summaryFile)
        writer.writerow(['case', 'thickness_over_D', 'omega_r', 'omega_i', 'strouhal'])
        for name, ratio, _, _ in CASES:
            eigenvalue = results.get(name)
            if eigenvalue is None:
                continue
            writer.writerow([
                name, ratio, '%.9f' % eigenvalue.real, '%.9f' % eigenvalue.imag,
                '%.6f' % (eigenvalue.real / (2.0 * 3.141592653589793)),
            ])
    print('\nSummary written to %s' % summaryPath)


if __name__ == '__main__':
    main()
