#!/usr/bin/env python3
"""Read one global mode of every thickness case onto a common grid.

The modal analysis writes one HDF5 file per eigenvalue, holding the complex
velocity and pressure of that mode on the P2 node set of the case mesh. Every
case has its own mesh, so the modes cannot be compared node by node; this module
samples them all onto one Cartesian grid that is shared by every case and every
figure, and caches the result so the figures can be re-drawn without touching
the HDF5 files again.

Three fields are produced per case: the streamwise velocity of the mode, its
transverse velocity, and its vorticity. Vorticity is not written by FELiCS and
is computed here from the nodal velocity on the mesh triangulation, before the
interpolation, so that it is never differenced across the body.

The mode is chosen by rank in the spectrum: rank one is the least damped
eigenvalue of the case, rank two the next one down, and so on. Each rank is
cached in its own file, so the figures of the first and the second mode can be
drawn from the same study without re-sampling either.

Methods
-------
build_cache
    Sample every case onto the shared grid and write the cache file.
load_cache
    Read the cache written by ``build_cache``.
"""

# Standard libraries
import argparse
import glob
import os

# Third party libraries
import h5py
import numpy as np
from matplotlib.tri import LinearTriInterpolator, Triangulation

# Local Libraries and methods
from study_cases import (
    FIGURE_CASES,
    GRID_STEP,
    STUDY_DIRECTORY,
    X_LIMITS,
    Y_LIMITS,
    cache_file,
)

# Two eigenvalues closer together than this are the same mode, found twice.
# The two searches of a case overlap, and a shift-invert solve can return the
# same eigenvalue twice within its own window; the duplicates agree to about
# ten decimals, while the nearest genuinely distinct pair of the study is
# separated by more than a thousandth, so any threshold between the two works.
DUPLICATE_TOLERANCE = 1.0e-6


def _ranked_mode_file(modeRank, *outputDirectories):
    """Return the mode file holding the ``modeRank``-th least damped eigenvalue.

    The eigenvalue is read from the ``omega`` dataset of each file rather than
    from the file name, which is rounded to three decimals and can therefore be
    ambiguous when two eigenvalues lie close together.

    Several directories may be given, and the whole set of eigenvalues they hold
    is searched. That matters because a shift-invert solve only returns
    eigenvalues close to its shift: the continuation of the study carries one
    shift forward in thickness, and for the thicker plates the least damped
    eigenvalue turned out to lie on a different branch, outside that window and
    only found by a separate search. Taking the leading mode of one directory
    alone would report those cases as stable.

    Because the searches overlap, the same eigenvalue is usually present in
    both, and a single search can return it twice as well. Those repeats are
    dropped before the ranking, so that rank two is the next *distinct* mode of
    the spectrum and not a second copy of rank one.

    Parameters
    ----------
    modeRank : int
        One for the least damped eigenvalue, two for the next one down, and so
        on.
    *outputDirectories : str
        Directories holding ``Mode_Modal_Direct_Omega_*.h5`` files. Directories
        that do not exist are skipped, so a case without a second search can be
        passed the same way as one with it.

    Returns
    -------
    tuple of (str, complex)
        Path of the mode file and its eigenvalue.
    """
    modeFiles = []
    for outputDirectory in outputDirectories:
        modeFiles.extend(glob.glob(os.path.join(outputDirectory, 'Mode_*.h5')))
    if not modeFiles:
        raise RuntimeError(
            'no mode files in %s' % ' or '.join(outputDirectories))

    found = []
    for modeFile in modeFiles:
        with h5py.File(modeFile, 'r') as handle:
            eigenvalue = complex(np.atleast_1d(handle['omega'][()]).ravel()[0])
        found.append((eigenvalue, modeFile))
    found.sort(key=lambda entry: -entry[0].imag)

    distinct = []
    for eigenvalue, modeFile in found:
        if any(abs(eigenvalue - kept) < DUPLICATE_TOLERANCE
               for kept, _ in distinct):
            continue
        distinct.append((eigenvalue, modeFile))

    if modeRank > len(distinct):
        raise RuntimeError(
            'only %d distinct modes in %s, rank %d asked for'
            % (len(distinct), ' or '.join(outputDirectories), modeRank))

    eigenvalue, modeFile = distinct[modeRank - 1]
    return modeFile, eigenvalue


def _leading_mode_file(*outputDirectories):
    """Return the mode file holding the least damped eigenvalue.

    Kept as the rank-one shorthand of :func:`_ranked_mode_file`.

    Parameters
    ----------
    *outputDirectories : str
        Directories holding ``Mode_Modal_Direct_Omega_*.h5`` files.

    Returns
    -------
    tuple of (str, complex)
        Path of the mode file and its eigenvalue.
    """
    return _ranked_mode_file(1, *outputDirectories)


def _nodal_vorticity(triangles, x, y, velocityX, velocityY):
    """Return the nodal vorticity of a complex velocity field.

    The velocity is differentiated element by element on the linear
    triangulation, which gives one constant gradient per triangle, and the
    element values are averaged back onto the nodes with the element areas as
    weights. Nothing is differenced across the body, because no triangle spans
    it.

    Parameters
    ----------
    triangles : ndarray of int, shape (nElements, 3)
        Node indices of every triangle.
    x, y : ndarray of float, shape (nNodes,)
        Node coordinates.
    velocityX, velocityY : ndarray of complex, shape (nNodes,)
        Complex velocity components of the mode.

    Returns
    -------
    ndarray of complex, shape (nNodes,)
        Nodal vorticity, ``dv/dx - du/dy``.
    """
    firstNode, secondNode, thirdNode = triangles.T
    x1, x2, x3 = x[firstNode], x[secondNode], x[thirdNode]
    y1, y2, y3 = y[firstNode], y[secondNode], y[thirdNode]

    doubleArea = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
    area = 0.5 * np.abs(doubleArea)

    # Gradients of the three linear shape functions of each triangle.
    gradientX = np.stack([y2 - y3, y3 - y1, y1 - y2]) / doubleArea
    gradientY = np.stack([x3 - x2, x1 - x3, x2 - x1]) / doubleArea

    nodesOfElement = np.stack([firstNode, secondNode, thirdNode])
    dvdx = np.einsum('in,in->n', gradientX, velocityY[nodesOfElement])
    dudy = np.einsum('in,in->n', gradientY, velocityX[nodesOfElement])
    elementVorticity = dvdx - dudy

    nodalVorticity = np.zeros(x.size, dtype=complex)
    nodalWeight = np.zeros(x.size)
    for localNode in range(3):
        np.add.at(nodalVorticity, triangles[:, localNode], elementVorticity * area)
        np.add.at(nodalWeight, triangles[:, localNode], area)
    nodalWeight[nodalWeight == 0.0] = 1.0
    return nodalVorticity / nodalWeight


def _interpolate(triangulation, values, gridX, gridY):
    """Sample a nodal field onto the grid, masked wherever the mesh has no data.

    Parameters
    ----------
    triangulation : matplotlib.tri.Triangulation
        Triangulation of the case mesh.
    values : ndarray of complex, shape (nNodes,)
        Nodal values to sample.
    gridX, gridY : ndarray of float
        Coordinates of the grid points.

    Returns
    -------
    ndarray of complex
        The sampled field, with ``nan`` inside the body and outside the mesh.
    """
    sampled = np.empty(gridX.shape, dtype=complex)
    for component, part in (('real', values.real), ('imag', values.imag)):
        interpolator = LinearTriInterpolator(triangulation, part)
        result = interpolator(gridX, gridY)
        filled = np.where(result.mask, np.nan, result.data) \
            if np.ma.is_masked(result) else np.asarray(result)
        if component == 'real':
            sampled.real = filled
        else:
            sampled.imag = filled
    return sampled


def build_cache(modeRank=1, cacheFile=None, skipMissing=True):
    """Sample one mode of every case onto the shared grid.

    The complex phase of each mode is fixed before it is stored: the whole mode
    is rotated so that the transverse velocity is real and positive at the point
    where its magnitude is largest inside the plotted window. That is a single
    rotation applied to all three fields, so the phase relation between them is
    preserved, and it makes the same instant of the oscillation comparable
    between cases.

    Parameters
    ----------
    modeRank : int, optional
        Rank of the mode in the spectrum of each case, counted from the least
        damped eigenvalue down. The same rank is taken in every case, so the
        panels of a figure are the same rank but not necessarily the same
        branch - check the mode shapes before reading a trend into them.
    cacheFile : str, optional
        Path of the ``.npz`` file to write. Defaults to the cache belonging to
        ``modeRank``.
    skipMissing : bool, optional
        Pass over cases whose modal analysis has not been solved yet instead of
        raising. The names actually sampled are stored under ``cases``, so the
        figures can be drawn from a partial cache while the remaining cases are
        still running.

    Returns
    -------
    str
        The path written.
    """
    if cacheFile is None:
        cacheFile = cache_file(modeRank)

    gridXAxis = np.arange(X_LIMITS[0], X_LIMITS[1] + 0.5 * GRID_STEP, GRID_STEP)
    gridYAxis = np.arange(Y_LIMITS[0], Y_LIMITS[1] + 0.5 * GRID_STEP, GRID_STEP)
    gridX, gridY = np.meshgrid(gridXAxis, gridYAxis)

    cache = {'gridXAxis': gridXAxis, 'gridYAxis': gridYAxis}
    cachedCaseNames = []
    for label, caseName, thickness, hasPlate in FIGURE_CASES:
        searchDirectories = [
            os.path.join(
                STUDY_DIRECTORY, caseName, 'modal_analysis', 'output_dir'),
            os.path.join(
                STUDY_DIRECTORY, caseName, 'branch_search', 'output_dir'),
        ]
        try:
            modeFile, eigenvalue = _ranked_mode_file(
                modeRank, *searchDirectories)
        except RuntimeError as error:
            if not skipMissing:
                raise
            print('%-10s skipped: %s' % (caseName, error), flush=True)
            continue
        # The mesh is read from beside the mode file, which may come from
        # either search directory.
        with h5py.File(
                os.path.join(os.path.dirname(modeFile), 'mesh.h5'), 'r'
        ) as handle:
            x = handle['coordinates/x'][:]
            y = handle['coordinates/y'][:]
            triangles = handle['cells/triangles'][:]
        with h5py.File(modeFile, 'r') as handle:
            velocityX = handle['ux_real'][:] + 1j * handle['ux_imag'][:]
            velocityY = handle['uy_real'][:] + 1j * handle['uy_imag'][:]

        vorticity = _nodal_vorticity(triangles, x, y, velocityX, velocityY)

        inWindow = (
            (x > X_LIMITS[0]) & (x < X_LIMITS[1])
            & (y > Y_LIMITS[0]) & (y < Y_LIMITS[1])
        )
        referenceNode = np.argmax(np.where(inWindow, np.abs(velocityY), 0.0))
        phase = np.exp(-1j * np.angle(velocityY[referenceNode]))

        triangulation = Triangulation(x, y, triangles)
        for name, field in (
                ('velocityX', velocityX),
                ('velocityY', velocityY),
                ('vorticity', vorticity),
        ):
            cache['%s_%s' % (caseName, name)] = _interpolate(
                triangulation, field * phase, gridX, gridY
            )
        cache['%s_omega' % caseName] = np.array(eigenvalue)
        cachedCaseNames.append(caseName)
        print('%-10s t/D = %.3f  omega = %.6f%+.6fj  %s'
              % (caseName, thickness, eigenvalue.real, eigenvalue.imag,
                 os.path.basename(modeFile)), flush=True)

    cache['cases'] = np.array(cachedCaseNames)
    cache['modeRank'] = np.array(modeRank)
    os.makedirs(os.path.dirname(cacheFile), exist_ok=True)
    np.savez_compressed(cacheFile, **cache)
    return cacheFile


def load_cache(cacheFile=None):
    """Return the cached grid data as a dictionary.

    Parameters
    ----------
    cacheFile : str, optional
        Path of the ``.npz`` file written by :func:`build_cache`. Defaults to
        the rank-one cache.

    Returns
    -------
    dict
        The arrays stored in the cache.
    """
    with np.load(cacheFile or cache_file(1)) as archive:
        return {name: archive[name] for name in archive.files}


def main():
    """Sample the mode rank named on the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--mode',
        type=int,
        default=1,
        help='rank of the mode to sample, 1 being the least damped one',
    )
    parser.add_argument(
        '--cache',
        default=None,
        help='path of the cache to write, default follows the mode rank',
    )
    arguments = parser.parse_args()
    print('written to',
          build_cache(modeRank=arguments.mode, cacheFile=arguments.cache))


if __name__ == '__main__':
    main()
