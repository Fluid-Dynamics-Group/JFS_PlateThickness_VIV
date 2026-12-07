#!/usr/bin/env python3
"""omega_z of POD mode 1 (velocity POD, /home/iman/POD_real_velocity) for
h/D = 0.01, 0.3, 0.775 -> data/pod_vort_<case>.npz.

The saved modes are velocity modes, Phi = [u; v] (2N x K).  POD is linear, so
the vorticity of mode 1 is the curl of its two components: both are resampled
onto one regular grid in body units (X = (x - 0.2)/D, Y = (y - 0.2)/D, as
plot_mode1_geometry.py), lightly smoothed with the same normalised Gaussian,
and omega = dv/dX - du/dY.  The mode's sign is arbitrary; it is fixed so the
strongest omega in the upper near wake is negative (clockwise, as the upper
shear layer of the DNS fields).  Each field is scaled by its own max |omega|
inside the plotted window.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import numpy as np
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter

ROOT = P("/home/iman/POD_real_velocity")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
CX, CY, D = 0.2, 0.2, 0.1
XLIM, YLIM = (-0.7, 18.6), (-2.0, 2.0)          # the window of Fig. 2
DX = 0.02
SMOOTH = 3.0                                     # grid cells (0.06 D)
CASES = [("thin_stability", 0.01), ("0.3D_simpleFoam", 0.3),
         ("0.775D_stability", 0.775)]


def grid(X, Y, v, Xg, Yg):
    sel = ((X > XLIM[0] - 1) & (X < XLIM[1] + 1) &
           (Y > YLIM[0] - 1) & (Y < YLIM[1] + 1))
    g = griddata((X[sel], Y[sel]), v[sel], (Xg, Yg), method="linear")
    m = np.isfinite(g)
    num = gaussian_filter(np.where(m, g, 0.0), SMOOTH, mode="nearest")
    den = gaussian_filter(m.astype(float), SMOOTH, mode="nearest")
    out = np.where(den > 1e-6, num / np.maximum(den, 1e-6), np.nan)
    out[~m] = np.nan
    return out


def inside_body(Xg, Yg, hd):
    cyl = Xg ** 2 + Yg ** 2 <= 0.25
    plate = (Xg >= 0) & (Xg <= 4.0) & (np.abs(Yg) <= max(hd, 0.01) / 2)
    return cyl | plate


os.makedirs(OUT, exist_ok=True)
xi = np.arange(XLIM[0], XLIM[1] + DX / 2, DX)
yi = np.arange(YLIM[0], YLIM[1] + DX / 2, DX)
Xg, Yg = np.meshgrid(xi, yi)
for case, hd in CASES:
    dd = os.path.join(ROOT, case, "data")
    x, y = np.load(os.path.join(dd, "cell_centers.npy"))
    Phi = np.load(os.path.join(dd, "POD_modes.npy"), mmap_mode="r")
    ev = np.load(os.path.join(dd, "POD_eigenvalues.npy"))
    N = x.size
    X, Y = (x - CX) / D, (y - CY) / D
    u = grid(X, Y, np.asarray(Phi[:N, 0]), Xg, Yg)
    v = grid(X, Y, np.asarray(Phi[N:2 * N, 0]), Xg, Yg)
    w = np.gradient(v, DX, axis=1) - np.gradient(u, DX, axis=0)
    body = inside_body(Xg, Yg, hd)
    # one cell ring around the body carries the gradient of the hole: blank it
    ring = gaussian_filter(body.astype(float), 1.5) > 0.02
    w[ring | ~np.isfinite(w)] = np.nan
    band = (Xg > 1) & (Xg < 10) & (Yg > 0.2) & (Yg < 2.0) & np.isfinite(w)
    wb = np.where(band, w, 0.0)
    if wb.flat[np.argmax(np.abs(wb))] > 0:
        w = -w
    w = w / np.nanmax(np.abs(w))
    e = ev / ev.sum() * 100
    np.savez_compressed(os.path.join(OUT, f"pod_vort_{case}.npz"), x=xi, y=yi,
                        w=w.astype(np.float32), hd=hd, E=e[:4])
    print(f"{case}: N={N}  E1={e[0]:.2f}%  E2={e[1]:.2f}%  "
          f"|w| 99.5pct={np.nanpercentile(np.abs(w), 99.5):.3f}")
