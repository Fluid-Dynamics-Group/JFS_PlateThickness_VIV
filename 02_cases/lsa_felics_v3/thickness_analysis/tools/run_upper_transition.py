#!/usr/bin/env python3
"""Solve the cases that refine the upper stability transition, 0.71 D to 0.79 D.

The thin side of the study is already resolved in steps of 0.01 D between 0.2 D
and 0.3 D, where the wake restabilises. The wide shift search showed that the
wake destabilises again somewhere between 0.7 D and 0.775 D, on a *different*
branch than the one the continuation follows, so this driver runs both searches
for every new thickness:

``branch_search``
    The three wide shifts of the earlier search, 30 eigenvalues each. This is
    the run that decides whether a case is stable, because the leading branch of
    the thick cases sits near ``omega_r = 0.87``, far from the continuation
    shift.
``modal_analysis``
    The continuation branch near ``omega_r = 0.814``, seeded with the converged
    eigenvalue of the previous thickness, so that the new cases stay comparable
    with the ones already in ``leading_modes.csv``.

Cases whose results are already present are skipped, so the run can be resumed
after an interruption.

Usage
-----
``python run_upper_transition.py [--force] [--only <caseName> ...]``
"""

# Standard libraries
import argparse
import csv
import json
import os
import shutil

# Local Libraries and methods
from make_cases import CASES, MESH_FILE_NAME, STUDY_DIRECTORY
from run_continuation import (
    FELICS_MAIN,
    PYTHON_EXECUTABLE,
    read_leading_eigenvalue,
    run,
    set_eigenvalue_guess,
    solve_case,
)

# The cases this driver adds, in continuation order. ``t0.775D`` is already
# solved and only supplies its eigenvalue to the case that follows it.
NEW_CASES = [
    't0.71D', 't0.72D', 't0.73D', 't0.74D', 't0.75D',
    't0.76D', 't0.77D', 't0.78D', 't0.79D',
]

# The case whose converged eigenvalues seed the first new thickness.
SEED_CASE = 't0.7D'

# The shifts of the wide search, copied from the thick cases that first showed
# the second branch. Together with nSolut they cover omega_r in roughly
# [0.7, 0.95], which contains both the continuation branch and the branch that
# actually leads for the thick plates.
BRANCH_SEARCH_GUESSES = ['0.91+0.02j', '0.75+0.02j', '0.814-0.036j']
BRANCH_SEARCH_NUMBER_SOLUTIONS = 30

TWO_PI = 6.283185307179586


def scaffold_branch_search(caseName):
    """Create the ``branch_search`` directory of one case.

    The directory mirrors the one the thick cases already carry: the modal
    boundary conditions of the case, symbolic links to its mesh and base flow,
    and a settings file that differs from ``modal_analysis/modal.json`` only in
    the shifts and in the number of eigenvalues per shift.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    str
        Path of the ``branch_search`` directory.
    """
    caseDirectory = os.path.join(STUDY_DIRECTORY, caseName)
    searchDirectory = os.path.join(caseDirectory, 'branch_search')
    os.makedirs(searchDirectory, exist_ok=True)

    shutil.copy(
        os.path.join(caseDirectory, 'modal_analysis', 'bc_modal.json'),
        os.path.join(searchDirectory, 'bc_modal.json'),
    )

    with open(os.path.join(caseDirectory, 'modal_analysis', 'modal.json')) as handle:
        settings = json.load(handle)
    settings['Numerics']['EigenValueGuess'] = list(BRANCH_SEARCH_GUESSES)
    settings['Numerics']['nSolut'] = BRANCH_SEARCH_NUMBER_SOLUTIONS
    with open(os.path.join(searchDirectory, 'modal.json'), 'w') as handle:
        json.dump(settings, handle, indent=4)
        handle.write('\n')

    for fileName in (MESH_FILE_NAME, 'base_flow_for_FELiCS.fel'):
        linkPath = os.path.join(searchDirectory, fileName)
        if os.path.islink(linkPath) or os.path.exists(linkPath):
            os.remove(linkPath)
        os.symlink(os.path.join('..', fileName), linkPath)

    return searchDirectory


def report_spectrum(label, spectrumFilePath):
    """Print the leading eigenvalue and the unstable ones of a spectrum file.

    Parameters
    ----------
    label : str
        Text put in front of the report.
    spectrumFilePath : str
        Path of the ``spectrum.csv`` written by FELiCS.
    """
    eigenvalues = []
    with open(spectrumFilePath, 'r', newline='') as spectrumFile:
        reader = csv.reader(spectrumFile)
        next(reader, None)
        for row in reader:
            if len(row) >= 2:
                eigenvalues.append(complex(float(row[0]), float(row[1])))
    if not eigenvalues:
        print('  %s no eigenvalues returned' % label, flush=True)
        return

    eigenvalues.sort(key=lambda omega: -omega.imag)
    unstable = [omega for omega in eigenvalues if omega.imag > 0.0]
    leading = eigenvalues[0]
    print('  %s %d eigenvalues, leading %.6f%+.6fj  St = %.4f  unstable = %d'
          % (label, len(eigenvalues), leading.real, leading.imag,
             leading.real / TWO_PI, len(unstable)), flush=True)


def solve_branch_search(caseName, force):
    """Run the wide shift search of one case.

    Parameters
    ----------
    caseName : str
        Directory name of the case.
    force : bool
        Re-run even if a spectrum is already present.
    """
    searchDirectory = os.path.join(STUDY_DIRECTORY, caseName, 'branch_search')
    spectrumFile = os.path.join(searchDirectory, 'output_dir', 'spectrum.csv')

    if not force and os.path.exists(spectrumFile):
        print('  branch search  already solved, skipping', flush=True)
    else:
        scaffold_branch_search(caseName)
        print('  branch search  running ...', flush=True)
        run(
            [PYTHON_EXECUTABLE, FELICS_MAIN, '-f', 'modal.json'],
            searchDirectory,
            os.path.join(searchDirectory, 'modal.log'),
        )
    report_spectrum('branch search ', spectrumFile)


def main():
    """Solve every new thickness in turn, wide search first."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--force', action='store_true',
                        help='re-run cases that already have results')
    parser.add_argument('--only', nargs='*', default=None,
                        help='run only these cases')
    arguments = parser.parse_args()

    knownCases = [name for name, _, _, _ in CASES]
    names = [name for name in NEW_CASES if name in knownCases]
    if arguments.only:
        names = [name for name in names if name in arguments.only]

    seedSpectrum = os.path.join(
        STUDY_DIRECTORY, SEED_CASE, 'modal_analysis', 'output_dir', 'spectrum.csv'
    )
    previousEigenvalue = read_leading_eigenvalue(seedSpectrum)

    for caseName in names:
        print('== %s' % caseName, flush=True)
        caseDirectory = os.path.join(STUDY_DIRECTORY, caseName)
        baseFlowFile = os.path.join(caseDirectory, 'base_flow_for_FELiCS.fel')

        if arguments.force or not os.path.exists(baseFlowFile):
            print('  base flow      running ...', flush=True)
            run(
                [PYTHON_EXECUTABLE, 'solveBaseFlow.py'],
                caseDirectory,
                os.path.join(caseDirectory, 'baseflow.log'),
            )

        solve_branch_search(caseName, arguments.force)

        modalSettings = os.path.join(caseDirectory, 'modal_analysis', 'modal.json')
        if previousEigenvalue is not None:
            set_eigenvalue_guess(modalSettings, previousEigenvalue)
        eigenvalue = solve_case(caseName, arguments.force)
        if eigenvalue is not None:
            previousEigenvalue = eigenvalue
            print('  continuation   leading %.6f%+.6fj  St = %.4f'
                  % (eigenvalue.real, eigenvalue.imag, eigenvalue.real / TWO_PI),
                  flush=True)


if __name__ == '__main__':
    main()
