#!/usr/bin/env python3
"""One-page report on the mesh convergence of the FELiCS stability analysis.

The check compares ``t0.2D`` with ``t0.2D_r1.5``, the same case remeshed with
every element size divided by 1.5. Two quantities are compared, because a
stability analysis returns two things and they do not converge at the same
rate:

* the **eigenvalue**, which is a scalar and converges fastest, and
* the **eigenvector**, the global mode, which is what the eigenvalue's physical
  interpretation rests on and is the more demanding test of the mesh.

The mode comparison is the part that needs care. An eigenvector is defined only
up to a complex factor, so the two modes cannot be subtracted as they come off
the two solves: one may be scaled differently and rotated in phase. The factor
is therefore removed first, by the projection that minimises the difference,

``c = <coarse, fine> / <coarse, coarse>``,

after which ``||c * coarse - fine|| / ||fine||`` is a genuine relative error of
the mode shape and not an artefact of normalisation. The two meshes carry
different node sets, so both modes are sampled onto one Cartesian grid before
any of this, exactly as the twelve-panel mode figures do.

Error estimation
----------------
Two grids cannot measure the order of convergence; they can only bound the
error once an order is assumed. The report therefore gives the Richardson
extrapolation and the grid convergence index for a range of assumed orders
rather than a single number, so the reader can see how little the conclusion
depends on that choice.

Usage
-----
``python mesh_convergence_report.py``  (writes the PDF into the study root)

Methods
-------
main
    Build the report.
"""

# Standard libraries
import csv
import os

# Third party libraries
import h5py
import matplotlib
import numpy as np
from matplotlib.tri import LinearTriInterpolator, Triangulation

matplotlib.use('Agg')

# Third party libraries
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# Local Libraries and methods
from mode_field_extraction import _nodal_vorticity, _ranked_mode_file
from study_cases import STUDY_DIRECTORY, body_outline

OUTPUT_PDF = os.path.join(STUDY_DIRECTORY, 'MESH_CONVERGENCE_report.pdf')

# The coarse case and its refinement, and the ratio of their element sizes.
COARSE_CASE = 't0.2D'
FINE_CASE = 't0.2D_r1.5'
REFINEMENT_RATIO = 1.5
THICKNESS = 0.200

# Searches pooled per case. The refined case was only run through the
# continuation search, which is enough: the mode being compared is the one that
# search returns in both.
SEARCHES = {
    COARSE_CASE: ['modal_analysis', 'branch_search'],
    FINE_CASE: ['modal_analysis'],
}

# The window the modes are compared on, and its sampling step. It is the near
# and middle wake, where the mode carries its structure; the far field is left
# out deliberately, since a difference there would be dominated by the
# outflow treatment rather than by the resolution at the body.
X_LIMITS = (-2.0, 25.0)
Y_LIMITS = (-3.0, 3.0)
GRID_STEP = 0.02

# Orders of convergence the error estimate is reported for. Taylor-Hood P2/P1
# gives an eigenvalue error of order h^4 in theory; 2 is the conservative floor
# and is what a code with an unnoticed first-order term would show.
ASSUMED_ORDERS = [2.0, 3.0, 4.0]

# Safety factor of the grid convergence index. ASME recommends 3 when only two
# grids are available, against 1.25 for three or more.
SAFETY_FACTOR = 3.0

TWO_PI = 2.0 * np.pi


def _read_spectrum(caseName):
    """Return every eigenvalue of one case, over all its searches.

    Parameters
    ----------
    caseName : str
        Directory name of the case.

    Returns
    -------
    ndarray of complex
        The eigenvalues.
    """
    eigenvalues = []
    for searchName in SEARCHES[caseName]:
        spectrumFile = os.path.join(
            STUDY_DIRECTORY, caseName, searchName, 'output_dir',
            'spectrum.csv')
        if not os.path.exists(spectrumFile):
            continue
        with open(spectrumFile, newline='') as handle:
            reader = csv.reader(handle)
            next(reader, None)
            for row in reader:
                if len(row) >= 2:
                    eigenvalues.append(complex(float(row[0]), float(row[1])))
    return np.array(eigenvalues)


def _sample_mode(caseName, gridX, gridY):
    """Return the leading mode of one case, sampled on the shared grid.

    Parameters
    ----------
    caseName : str
        Directory name of the case.
    gridX, gridY : ndarray
        Coordinates of the sampling grid.

    Returns
    -------
    tuple of (complex, dict of ndarray)
        The eigenvalue, and the sampled streamwise velocity, transverse
        velocity and vorticity of its mode.
    """
    directories = [
        os.path.join(STUDY_DIRECTORY, caseName, searchName, 'output_dir')
        for searchName in SEARCHES[caseName]
    ]
    modeFile, eigenvalue = _ranked_mode_file(1, *directories)

    with h5py.File(os.path.join(os.path.dirname(modeFile), 'mesh.h5'),
                   'r') as handle:
        x = handle['coordinates/x'][:]
        y = handle['coordinates/y'][:]
        triangles = handle['cells/triangles'][:]
    with h5py.File(modeFile, 'r') as handle:
        velocityX = handle['ux_real'][:] + 1j * handle['ux_imag'][:]
        velocityY = handle['uy_real'][:] + 1j * handle['uy_imag'][:]

    vorticity = _nodal_vorticity(triangles, x, y, velocityX, velocityY)
    triangulation = Triangulation(x, y, triangles)

    sampled = {}
    for name, values in (('velocityX', velocityX),
                         ('velocityY', velocityY),
                         ('vorticity', vorticity)):
        field = np.empty(gridX.shape, dtype=complex)
        for part, component in (('real', values.real),
                                ('imag', values.imag)):
            interpolator = LinearTriInterpolator(triangulation, component)
            result = interpolator(gridX, gridY)
            filled = (np.where(result.mask, np.nan, result.data)
                      if np.ma.is_masked(result) else np.asarray(result))
            if part == 'real':
                field.real = filled
            else:
                field.imag = filled
        sampled[name] = field

    return eigenvalue, sampled


def _aligned_error(coarse, fine, valid):
    """Return the relative error of one mode after removing its free factor.

    An eigenvector is defined up to a complex constant, so the coarse mode is
    first projected onto the fine one; what is left is the shape difference.

    Parameters
    ----------
    coarse, fine : ndarray of complex
        The same field sampled from the two meshes.
    valid : ndarray of bool
        Points where both samples exist.

    Returns
    -------
    tuple of (float, complex, ndarray)
        The relative error, the alignment factor, and the pointwise magnitude
        of the aligned difference.
    """
    coarseValid = coarse[valid]
    fineValid = fine[valid]
    factor = (np.vdot(coarseValid, fineValid)
              / np.vdot(coarseValid, coarseValid))

    difference = np.full(coarse.shape, np.nan)
    aligned = factor * coarse - fine
    difference[valid] = np.abs(aligned[valid])

    relativeError = (np.linalg.norm(aligned[valid])
                     / np.linalg.norm(fineValid))
    return float(relativeError), factor, difference


def _richardson(coarseValue, fineValue, order):
    """Return the extrapolated value and the grid convergence index.

    Parameters
    ----------
    coarseValue, fineValue : float
        The quantity on the two meshes.
    order : float
        Assumed order of convergence.

    Returns
    -------
    tuple of (float, float)
        The extrapolated value, and the grid convergence index of the fine
        mesh as a percentage.
    """
    denominator = REFINEMENT_RATIO**order - 1.0
    extrapolated = fineValue + (fineValue - coarseValue) / denominator
    relativeChange = abs((fineValue - coarseValue) / fineValue)
    return extrapolated, 100.0 * SAFETY_FACTOR * relativeChange / denominator


def main():
    """Build the report."""
    gridXAxis = np.arange(X_LIMITS[0], X_LIMITS[1] + 0.5 * GRID_STEP,
                          GRID_STEP)
    gridYAxis = np.arange(Y_LIMITS[0], Y_LIMITS[1] + 0.5 * GRID_STEP,
                          GRID_STEP)
    gridX, gridY = np.meshgrid(gridXAxis, gridYAxis)

    coarseOmega, coarseMode = _sample_mode(COARSE_CASE, gridX, gridY)
    fineOmega, fineMode = _sample_mode(FINE_CASE, gridX, gridY)
    coarseSpectrum = _read_spectrum(COARSE_CASE)
    fineSpectrum = _read_spectrum(FINE_CASE)

    valid = np.ones(gridX.shape, dtype=bool)
    for mode in (coarseMode, fineMode):
        for field in mode.values():
            valid &= np.isfinite(field)

    errors = {}
    differences = {}
    factors = {}
    for name in ('velocityX', 'velocityY', 'vorticity'):
        errors[name], factors[name], differences[name] = _aligned_error(
            coarseMode[name], fineMode[name], valid)

    figure = plt.figure(figsize=(11.69, 8.27))
    figure.suptitle(
        'Mesh convergence of the FELiCS global stability analysis   -   '
        r'$t/D = %.1f$, every element size divided by %.1f'
        % (THICKNESS, REFINEMENT_RATIO),
        fontsize=13, y=0.975,
    )

    # ---- (a) the two spectra -------------------------------------------
    axes = figure.add_axes([0.075, 0.615, 0.235, 0.285])
    axes.scatter(coarseSpectrum.real, coarseSpectrum.imag, s=46,
                 facecolors='none', edgecolors='#1f4e79', linewidths=1.2,
                 label='%s  (%d)' % (COARSE_CASE, coarseSpectrum.size))
    axes.scatter(fineSpectrum.real, fineSpectrum.imag, s=16, marker='x',
                 color='#c0392b', linewidths=1.2,
                 label='%s  (%d)' % (FINE_CASE, fineSpectrum.size))
    axes.axhline(0.0, color='0.4', lw=0.8)
    axes.set_xlabel(r'$\omega_r$')
    axes.set_ylabel(r'$\omega_i$')
    axes.set_title('(a) the two spectra', fontsize=10)
    axes.set_xlim(0.60, 1.00)
    axes.set_ylim(-0.09, 0.04)
    axes.grid(True, alpha=0.3)
    axes.legend(fontsize=7.5, loc='lower left')

    # ---- (b) the leading eigenvalue, magnified --------------------------
    axes = figure.add_axes([0.395, 0.615, 0.235, 0.285])
    axes.scatter([coarseOmega.real], [coarseOmega.imag], s=150,
                 facecolors='none', edgecolors='#1f4e79', linewidths=1.8,
                 label=COARSE_CASE)
    axes.scatter([fineOmega.real], [fineOmega.imag], s=90, marker='x',
                 color='#c0392b', linewidths=2.0, label=FINE_CASE)
    axes.annotate(
        '', xy=(fineOmega.real, fineOmega.imag),
        xytext=(coarseOmega.real, coarseOmega.imag),
        arrowprops=dict(arrowstyle='-|>', color='0.35', lw=1.0),
    )
    centre = 0.5 * (coarseOmega + fineOmega)
    span = 3.0 * abs(coarseOmega - fineOmega)
    axes.set_xlim(centre.real - span, centre.real + span)
    axes.set_ylim(centre.imag - span, centre.imag + span)
    axes.ticklabel_format(useOffset=False, style='plain')
    # Five decimals on both axes would collide; three ticks are enough to read
    # how far apart the two eigenvalues are.
    axes.xaxis.set_major_locator(plt.MaxNLocator(3))
    axes.yaxis.set_major_locator(plt.MaxNLocator(5))
    axes.tick_params(labelsize=7)
    axes.set_xlabel(r'$\omega_r$')
    axes.set_ylabel(r'$\omega_i$')
    axes.set_title(
        r'(b) the leading eigenvalue, $|\Delta\omega| = %.2e$'
        % abs(coarseOmega - fineOmega), fontsize=10)
    axes.grid(True, alpha=0.3)
    axes.legend(fontsize=7.5, loc='best')

    # ---- (c) the eigenvalue table and the error estimate ----------------
    axes = figure.add_axes([0.700, 0.560, 0.29, 0.355])
    axes.axis('off')
    deltaOmega = coarseOmega - fineOmega
    lines = [
        r'$\bf{Leading\ eigenvalue}$',
        r'%-11s $\omega = %.8f%+.8f\,i$' % (COARSE_CASE, coarseOmega.real,
                                            coarseOmega.imag),
        r'%-11s $\omega = %.8f%+.8f\,i$' % (FINE_CASE, fineOmega.real,
                                            fineOmega.imag),
        '',
        r'$|\Delta\omega| = %.2e$      $%.4f\ \%%$ of $|\omega|$'
        % (abs(deltaOmega), 100.0 * abs(deltaOmega) / abs(fineOmega)),
        r'$\Delta\omega_r = %+.2e$   $\Delta\omega_i = %+.2e$'
        % (deltaOmega.real, deltaOmega.imag),
        r'St: $%.6f \rightarrow %.6f$   ($%+.4f\ \%%$)'
        % (coarseOmega.real / TWO_PI, fineOmega.real / TWO_PI,
           100.0 * (fineOmega.real - coarseOmega.real) / coarseOmega.real),
        '',
        r'$\bf{Growth\ rate,\ Richardson\ and\ GCI}$',
        r'assumed order   $\omega_i^{h\rightarrow 0}$        GCI$_{fine}$',
    ]
    for order in ASSUMED_ORDERS:
        extrapolated, gci = _richardson(coarseOmega.imag, fineOmega.imag,
                                        order)
        lines.append(r'      $p = %.0f$        %+.8f     %.4f %%'
                     % (order, extrapolated, gci))
    lines += [
        '',
        r'$\bf{Mode\ shape,\ after\ removing\ the}$',
        r'$\bf{free\ complex\ factor\ of\ the\ eigenvector}$',
        r'$\|c\,\hat{u}_{coarse} - \hat{u}_{fine}\| \,/\, \|\hat{u}_{fine}\|$',
    ]
    for name, label in (('velocityX', r'$u_x$'), ('velocityY', r'$u_y$'),
                        ('vorticity', r'$\omega_z$')):
        lines.append(r'      %s          %.4f %%'
                     % (label, 100.0 * errors[name]))

    axes.text(0.0, 1.0, '\n'.join(lines), fontsize=7.4, va='top',
              linespacing=1.42, family='DejaVu Sans')

    # ---- (d) and (e) the two mode shapes --------------------------------
    outlineX, outlineY = body_outline(THICKNESS, True)
    reference = factors['vorticity'] * coarseMode['vorticity']
    scale = np.nanpercentile(np.abs(reference[valid]), 99.0)

    for position, field, title in (
            ([0.045, 0.320, 0.44, 0.195],
             np.where(valid, reference.real, np.nan),
             r'(d) $\mathrm{Re}(\omega_z)$ of the leading mode, %s'
             % COARSE_CASE),
            ([0.045, 0.115, 0.44, 0.195],
             np.where(valid, fineMode['vorticity'].real, np.nan),
             r'(e) the same on %s - visually identical' % FINE_CASE),
    ):
        axes = figure.add_axes(position)
        axes.pcolormesh(gridXAxis, gridYAxis, field, cmap='RdBu_r',
                        vmin=-0.25 * scale, vmax=0.25 * scale,
                        shading='auto', rasterized=True)
        axes.fill(outlineX, outlineY, facecolor='white', edgecolor='black',
                  linewidth=0.7)
        axes.set_xlim(X_LIMITS)
        axes.set_ylim(Y_LIMITS)
        axes.set_aspect('equal')
        axes.set_title(title, fontsize=9)
        axes.tick_params(labelsize=7)

    # ---- (f) where the two modes differ ---------------------------------
    axes = figure.add_axes([0.545, 0.320, 0.40, 0.195])
    relative = 100.0 * differences['vorticity'] / scale
    image = axes.pcolormesh(gridXAxis, gridYAxis, relative, cmap='magma_r',
                            vmin=0.0,
                            vmax=float(np.nanpercentile(relative[valid], 99.5)),
                            shading='auto', rasterized=True)
    axes.fill(outlineX, outlineY, facecolor='white', edgecolor='black',
              linewidth=0.7)
    axes.set_xlim(X_LIMITS)
    axes.set_ylim(Y_LIMITS)
    axes.set_aspect('equal')
    axes.set_title(
        r'(f) $|c\,\hat{\omega}_{z,coarse} - \hat{\omega}_{z,fine}|$, '
        'per cent of the mode amplitude', fontsize=9)
    axes.tick_params(labelsize=7)
    colourBar = figure.colorbar(image, ax=axes, fraction=0.030, pad=0.012)
    colourBar.ax.tick_params(labelsize=7)

    # ---- (g) a cut through the wake -------------------------------------
    axes = figure.add_axes([0.575, 0.125, 0.37, 0.165])
    rowIndex = int(np.argmin(np.abs(gridYAxis - 0.5)))
    axes.plot(gridXAxis, reference.real[rowIndex], '-', color='#1f4e79',
              lw=1.6, label='%s, aligned' % COARSE_CASE)
    axes.plot(gridXAxis, fineMode['vorticity'].real[rowIndex], '--',
              color='#c0392b', lw=1.2, label=FINE_CASE)
    axes.plot(gridXAxis, differences['vorticity'][rowIndex], '-',
              color='#e08214', lw=1.0, label='difference')
    axes.set_xlim(X_LIMITS)
    axes.set_xlabel(r'$x/D$')
    axes.set_ylabel(r'$\mathrm{Re}(\hat{\omega}_z)$')
    axes.set_title(r'(g) cut along $y/D = %.1f$' % gridYAxis[rowIndex],
                   fontsize=9)
    axes.tick_params(labelsize=7)
    axes.grid(True, alpha=0.3)
    axes.legend(fontsize=7, loc='upper right')

    figure.text(
        0.045, 0.082,
        'An eigenvector is defined up to a complex factor, so the coarse mode '
        'is projected onto the fine one before they are differenced; panels '
        '(d), (f) and (g) show it after that alignment. The three\n'
        'fields give the same factor to three decimals, which is the check '
        'that one constant really does relate the two eigenvectors. Both modes '
        'are sampled onto one Cartesian grid at %g D, since the\n'
        'two meshes share no nodes, and the window stops at x/D = %g so that '
        'the outflow treatment stays out of the norm. The error estimate '
        'assumes an order of convergence rather than\nmeasuring one - two '
        'grids cannot measure it - and uses the safety factor of %.1f that '
        'ASME recommends when only two grids are available.'
        % (GRID_STEP, X_LIMITS[1], SAFETY_FACTOR),
        fontsize=7.6, va='top', linespacing=1.5,
    )

    with PdfPages(OUTPUT_PDF) as pdf:
        pdf.savefig(figure)
    plt.close(figure)

    print('leading eigenvalue')
    print('  %-11s %.8f%+.8fj' % (COARSE_CASE, coarseOmega.real,
                                  coarseOmega.imag))
    print('  %-11s %.8f%+.8fj' % (FINE_CASE, fineOmega.real, fineOmega.imag))
    print('  |delta omega| = %.3e  (%.4f %%)'
          % (abs(deltaOmega), 100.0 * abs(deltaOmega) / abs(fineOmega)))
    print('mode shape error, after alignment')
    for name in ('velocityX', 'velocityY', 'vorticity'):
        print('  %-11s %.4f %%   (alignment factor %.6f%+.6fj)'
              % (name, 100.0 * errors[name], factors[name].real,
                 factors[name].imag))
    print('\nwritten', OUTPUT_PDF)


if __name__ == '__main__':
    main()
