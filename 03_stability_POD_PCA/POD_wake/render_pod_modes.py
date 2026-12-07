#!/usr/bin/env python3
"""Render clean POD mode-1 (highest-energy) images for the composite figure.

Body is left white by masking the triangles that bridge the meshless body
hole (longest-edge threshold).  Style matches the sample 'Dominant modes'
column: seismic colormap, symmetric limits, no axes, 'Mode 1' + energy label.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

ROOT = P("/home/iman/POD_real_velocity")
OUT  = os.path.join(ROOT, "_panels_mode")
os.makedirs(OUT, exist_ok=True)

# --- spatial smoothing (matches modes/ replot: removes speckle/blurriness) -- #
SMOOTH_PX = 2.4         # Gaussian filter sigma in grid pixels (raise=smoother)
GRID_NX   = 1400        # regular-grid resolution in x used for smoothing
NN_THRESH = 0.09        # mask grid points farther than this from any cell
                        # (carves the body hole + trims coarse far-field,
                        #  mirroring the EDGE_THRESH triangle mask)


def smooth_grid(x, y, vals, sigma=SMOOTH_PX, nx=GRID_NX, nn_thresh=NN_THRESH):
    """Resample unstructured `vals` to a regular grid, Gaussian-smooth, and mask.

    Returns (Xg, Yg, Zmasked).  Normalised convolution keeps the filter from
    bleeding the domain edge inward; grid points farther than `nn_thresh` from
    any cell centre are blanked (body hole + far-field), matching the original
    triangle longest-edge mask.
    """
    dx = (x.max() - x.min()) / nx
    ny = max(2, int(round((y.max() - y.min()) / dx)))
    xi = np.linspace(x.min(), x.max(), nx)
    yi = np.linspace(y.min(), y.max(), ny)
    Xg, Yg = np.meshgrid(xi, yi)

    g = griddata((x, y), vals, (Xg, Yg), method="linear")
    valid = np.isfinite(g)
    num = gaussian_filter(np.where(valid, g, 0.0),  sigma=sigma, mode="nearest")
    den = gaussian_filter(valid.astype(float),      sigma=sigma, mode="nearest")
    out = np.where(den > 1e-6, num / np.maximum(den, 1e-6), np.nan)

    # blank grid points that sit too far from any real cell (body hole etc.)
    dist, _ = cKDTree(np.column_stack([x, y])).query(
        np.column_stack([Xg.ravel(), Yg.ravel()]))
    out.ravel()[dist > nn_thresh] = np.nan
    out[~valid] = np.nan
    return Xg, Yg, np.ma.masked_invalid(out)

# tag -> (POD dir, energy%)
CASES = [
    ("thin",  "thin_stability",   52.53),
    ("0.1D",  "0.1D_base_flow",   53.39),
    ("0.2D",  "0.2D_simplefoam",  51.59),
    ("0.3D",  "0.3D_simpleFoam",  45.00),
    ("0.4D",  "0.4D_simplefoam",  41.46),
    ("0.5D",  "0.5D_simplefoam",  51.27),
    ("0.6D",  "0.6D_simpleFoam",  52.47),
    ("0.7D",  "0.7D",             55.58),
    ("0.775D","0.775D_stability", 46.30),
]

EDGE_THRESH = 0.18      # longest-edge mask to carve out body hole (units of D)


def render(label, podtag, energy, only=None):
    d = os.path.join(ROOT, podtag, "data")
    cc  = np.load(os.path.join(d, "cell_centers.npy"))   # (2, Ncells)
    Phi = np.load(os.path.join(d, "POD_modes.npy"))      # (2*Ncells, Nmodes)
    x, y = cc[0], cc[1]
    Ncells = x.size
    mu = Phi[:Ncells, 0]                                 # mode 1, u-component

    Xg, Yg, Zg = smooth_grid(x, y, mu)

    lim = np.percentile(np.abs(mu), 99.5) or (np.abs(mu).max() or 1.0)

    xhi = min(x.max(), 5.5)
    xlo = max(x.min(), -1.2)
    fig, ax = plt.subplots(figsize=(7.0, 3.6), dpi=300)
    ax.contourf(Xg, Yg, Zg, levels=np.linspace(-lim, lim, 61),
                cmap="seismic", extend="both")
    ypad = 0.07 * (y.max() - y.min())   # hide far-field boundary stripes
    ax.set_xlim(xlo, xhi); ax.set_ylim(y.min() + ypad, y.max() - ypad)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(0.015, 0.96, "Mode 1", transform=ax.transAxes,
            fontsize=13, fontstyle="italic", va="top", ha="left")
    ax.text(0.985, 0.96, f"Energy\nE₁ = {energy:.1f}%", transform=ax.transAxes,
            fontsize=11, fontstyle="italic", va="top", ha="right")
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    out = os.path.join(OUT, f"mode_{label}.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("wrote", out, " lim=%.3g cells=%d masked=%d" %
          (lim, Ncells, int(Zg.mask.sum())))


if __name__ == "__main__":
    import sys
    sel = sys.argv[1] if len(sys.argv) > 1 else None
    for label, podtag, energy in CASES:
        if sel and label != sel:
            continue
        render(label, podtag, energy)
