#!/usr/bin/env python3
"""
Re-plot POD spatial modes with spatial smoothing — ALL cases
============================================================
The raw tricontourf plots of the unstructured POD modes show speckle/noise,
especially in the low-amplitude regions.  This script auto-discovers every case
directory under OUT_ROOT that has saved POD results and re-plots each spatial
mode after resampling onto a regular grid and applying a Gaussian low-pass
filter that removes high-wavenumber noise while preserving coherent structures.

No OpenFOAM data is read — only the saved arrays:
    <case>/data/cell_centers.npy   (2, Ncells)
    <case>/data/POD_modes.npy      (2*Ncells, Nmodes)
    <case>/data/POD_eigenvalues.npy

For each case the existing <case>/modes/*.png are backed up to <case>/modes_raw/
(only if that backup does not already exist), then overwritten with the
smoothed versions.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

import os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter

OUT_ROOT = P("/home/iman/POD_real_velocity")

# --- smoothing / plotting controls ---------------------------------------- #
GRID_NX   = 1400     # regular-grid resolution in x
SMOOTH_PX = 2.4      # Gaussian filter sigma, in grid pixels (raise = smoother)
LEVELS    = 41       # number of filled-contour levels
PCTL      = 99.5     # colour-limit percentile (robust to outliers)


def smooth_field(x, y, vals, Xg, Yg, mask_finite, sigma=SMOOTH_PX):
    """Resample unstructured `vals` to the grid and Gaussian-smooth it.

    A normalised convolution handles the convex-hull NaNs so the filter does
    not bleed the domain edge inward; out-of-domain cells stay blank.
    """
    g = griddata((x, y), vals, (Xg, Yg), method="linear")
    mask = np.isfinite(g)
    num = gaussian_filter(np.where(mask, g, 0.0),  sigma=sigma, mode="nearest")
    den = gaussian_filter(mask.astype(float),      sigma=sigma, mode="nearest")
    out = np.where(den > 1e-6, num / np.maximum(den, 1e-6), np.nan)
    out[~mask] = np.nan
    return np.ma.masked_invalid(out)


def make_grid(x, y, nx=GRID_NX):
    dx = (x.max() - x.min()) / nx
    ny = max(2, int(round((y.max() - y.min()) / dx)))
    xi = np.linspace(x.min(), x.max(), nx)
    yi = np.linspace(y.min(), y.max(), ny)
    return np.meshgrid(xi, yi)


def discover_cases():
    cases = []
    for d in sorted(glob.glob(os.path.join(OUT_ROOT, "*"))):
        if (os.path.isfile(os.path.join(d, "data", "POD_modes.npy")) and
                os.path.isfile(os.path.join(d, "data", "cell_centers.npy"))):
            cases.append(d)
    return cases


def backup_raw(case):
    """Copy existing mode PNGs to modes_raw/ once (never overwrite a backup)."""
    src = os.path.join(case, "modes")
    dst = os.path.join(case, "modes_raw")
    if os.path.isdir(dst):
        return False                      # backup already exists -> leave it
    pngs = glob.glob(os.path.join(src, "mode_*.png"))
    if not pngs:
        return False
    os.makedirs(dst, exist_ok=True)
    import shutil
    for p in pngs:
        shutil.copy2(p, os.path.join(dst, os.path.basename(p)))
    return True


def run_case(case):
    tag = os.path.basename(case)
    cc  = np.load(os.path.join(case, "data", "cell_centers.npy"))
    Phi = np.load(os.path.join(case, "data", "POD_modes.npy"))
    ev  = np.load(os.path.join(case, "data", "POD_eigenvalues.npy"))
    x, y = cc
    Ncells = x.size
    Nmodes = Phi.shape[1]
    energy = ev / ev.sum() * 100.0

    backed = backup_raw(case)
    os.makedirs(os.path.join(case, "modes"), exist_ok=True)
    Xg, Yg = make_grid(x, y)
    finite = None
    print(f"\n{tag}: {Ncells} cells, {Nmodes} modes, grid {Xg.shape}, "
          f"sigma={SMOOTH_PX}px  (raw backup: {'created' if backed else 'kept'})")

    for k in range(Nmodes):
        mu  = Phi[:Ncells, k]
        Z   = smooth_field(x, y, mu, Xg, Yg, finite)
        lim = np.percentile(np.abs(mu), PCTL) or (np.abs(mu).max() or 1.0)

        fig, ax = plt.subplots(figsize=(9, 3.2))
        tcf = ax.contourf(Xg, Yg, Z, levels=np.linspace(-lim, lim, LEVELS),
                          cmap="seismic", extend="both")
        ax.set_aspect("equal")
        ax.set_title(f"{tag} — POD mode {k+1} (u)  {energy[k]:.2f}% energy "
                     f"(smoothed)")
        ax.set_xlabel("x"); ax.set_ylabel("y")
        fig.colorbar(tcf, ax=ax, shrink=0.85, pad=0.02).set_label("amplitude")
        plt.tight_layout()
        plt.savefig(os.path.join(case, "modes", f"mode_{k+1:02d}.png"), dpi=200)
        plt.close(fig)
    print(f"  wrote {Nmodes} smoothed mode PNGs")


def main():
    cases = discover_cases()
    print(f"Found {len(cases)} cases with saved POD data.")
    for c in cases:
        run_case(c)
    print("\nDone.")


if __name__ == "__main__":
    main()
