#!/usr/bin/env python3
"""
First POD mode across the thickness sweep, on ONE common set of axes
====================================================================
Every case was run on the same mesh and domain, with the cylinder + splitter
plate assembly at the same place in mesh coordinates.  The geometry drawn here
was *measured back out of the data itself* -- the body is the hole in each
case's saved `cell_centers.npy` cloud -- so the overlay sits exactly where the
POD data was extracted from:

    cylinder centre  (x, y) = (0.2, 0.2)      diameter  D = 0.1
    splitter plate   x = 0.2 ... 0.6          thickness t = (t/D) * D
    (plate trailing edge therefore at 4D downstream of the cylinder axis)

Every panel is drawn in body units  X = (x-0.2)/D,  Y = (y-0.2)/D, on identical
axes, so the lobe positions can be read off and compared row to row.

Outputs
    FIG_mode1_all_cases.pdf/.png        raw mode 1, common axes + true body
    FIG_mode1_all_cases_norm.pdf/.png   same, amplitude-normalised per station
                                        (near wake no longer washed out)
    FIG_mode1_lobe_positions.pdf/.png   lobe/zero-crossing locations vs t/D
    mode1_lobe_positions.txt            the same numbers as text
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
from matplotlib.patches import Circle, Rectangle
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter, maximum_filter1d

ROOT = P("/home/iman/POD_real_velocity")

# ---- geometry in mesh units (measured from the meshes, see module docstring) #
CX, CY, D = 0.2, 0.2, 0.1
PLATE_X0, PLATE_X1 = 0.2, 0.6

# (label, case directory, t/D)
CASES = [
    ("0.01", "thin_stability",   0.01),
    ("0.1",  "0.1D_base_flow",   0.10),
    ("0.2",  "0.2D_simplefoam",  0.20),
    ("0.3",  "0.3D_simpleFoam",  0.30),
    ("0.4",  "0.4D_simplefoam",  0.40),
    ("0.5",  "0.5D_simplefoam",  0.50),
    ("0.6",  "0.6D_simpleFoam",  0.60),
    ("0.7",  "0.7D",             0.70),
    ("0.775","0.775D_stability", 0.775),
]

XLIM = (-3.0, 25.0)          # common window, in diameters
YLIM = (-3.5, 3.5)
NX = 1600
SMOOTH_PX = 2.0
LEVELS = 41
PCTL = 99.0
YCUT = 0.75                  # upper-shear-layer cut used for lobe positions


# --------------------------------------------------------------------------- #
def load_mode(case, k=0):
    dd = os.path.join(ROOT, case, "data")
    x, y = np.load(os.path.join(dd, "cell_centers.npy"))
    Phi = np.load(os.path.join(dd, "POD_modes.npy"))
    ev = np.load(os.path.join(dd, "POD_eigenvalues.npy"))
    N = x.size
    return (x - CX) / D, (y - CY) / D, Phi[:N, k], ev / ev.sum() * 100.0


def to_grid(X, Y, vals):
    xi = np.linspace(*XLIM, NX)
    dx = xi[1] - xi[0]
    yi = np.arange(YLIM[0], YLIM[1] + 0.5 * dx, dx)
    Xg, Yg = np.meshgrid(xi, yi)
    sel = ((X > XLIM[0] - 1) & (X < XLIM[1] + 1) &
           (Y > YLIM[0] - 1) & (Y < YLIM[1] + 1))
    g = griddata((X[sel], Y[sel]), vals[sel], (Xg, Yg), method="linear")
    m = np.isfinite(g)
    num = gaussian_filter(np.where(m, g, 0.0), SMOOTH_PX, mode="nearest")
    den = gaussian_filter(m.astype(float), SMOOTH_PX, mode="nearest")
    out = np.where(den > 1e-6, num / np.maximum(den, 1e-6), np.nan)
    out[~m] = np.nan
    return Xg, Yg, np.ma.masked_invalid(out)


def fix_sign(Xg, Yg, Z):
    """A POD mode is only defined up to a sign.  Force the strongest lobe in the
    upper near wake (4 < X < 12, 0.2 < Y < 2) to be positive so the colours mean
    the same thing in every panel."""
    band = (Xg > 4) & (Xg < 12) & (Yg > 0.2) & (Yg < 2.0)
    z = np.where(band & ~np.ma.getmaskarray(Z), np.ma.filled(Z, 0.0), 0.0)
    if np.abs(z).max() > 0 and z.flat[np.argmax(np.abs(z))] < 0:
        return -Z
    return Z


def envelope_normalise(Xg, Z, floor_frac=0.02):
    """Divide by the local streamwise amplitude envelope.  The wake mode grows
    by orders of magnitude downstream; without this the near-wake lobes are
    invisible next to the far-wake ones."""
    A = np.ma.max(np.abs(Z), axis=0).filled(0.0)          # per x-station
    A = maximum_filter1d(A, size=41, mode="nearest")
    A = gaussian_filter(A, 25.0, mode="nearest")
    A = np.maximum(A, floor_frac * A.max())
    return Z / A[None, :]


def draw_body(ax, t_over_D, **kw):
    """Cylinder + splitter plate, drawn in diameters at their true location."""
    style = dict(facecolor="0.12", edgecolor="black", lw=0.7, zorder=6,
                 joinstyle="miter")
    style.update(kw)
    x0 = (PLATE_X0 - CX) / D
    x1 = (PLATE_X1 - CX) / D
    th = max(t_over_D, 0.035)          # keep the thinnest plate visible
    ax.add_patch(Rectangle((x0, -th / 2), x1 - x0, th, **style))
    ax.add_patch(Circle((0.0, 0.0), 0.5, **style))


def zero_crossings(xs, prof, xmin):
    ok = np.isfinite(prof) & (xs > xmin)
    s = np.sign(prof)
    i = np.where(ok[:-1] & ok[1:] & (s[:-1] * s[1:] < 0))[0]
    a, b = np.abs(prof[i]), np.abs(prof[i + 1])
    return xs[i] + (xs[i + 1] - xs[i]) * a / np.maximum(a + b, 1e-30)


def lobe_extrema(xs, prof, xmin):
    """Signed lobe centres: local extrema of the cut, downstream of xmin."""
    ok = np.isfinite(prof) & (xs > xmin)
    p = np.where(ok, prof, 0.0)
    d = np.diff(p)
    i = np.where((d[:-1] > 0) != (d[1:] > 0))[0] + 1
    i = i[np.abs(p[i]) > 0.12 * np.abs(p[ok]).max()]
    return xs[i], p[i]


# --------------------------------------------------------------------------- #
def make_panel_figure(data, normalise, fname, title):
    fig, axes = plt.subplots(len(CASES), 1, figsize=(9.2, 14.0),
                             sharex=True, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.955, bottom=0.05,
                        hspace=0.16)
    for ax, (lab, case, tD) in zip(axes, CASES):
        Xg, Yg, Z, energy = data[case]
        Zp = envelope_normalise(Xg, Z) if normalise else Z
        lim = np.nanpercentile(np.abs(Zp.compressed()), PCTL)
        ax.contourf(Xg, Yg, Zp, levels=np.linspace(-lim, lim, LEVELS),
                    cmap="seismic", extend="both")
        draw_body(ax, tD)
        ax.axvline(4.0, color="0.3", lw=0.7, ls=(0, (4, 3)), zorder=5)
        ax.set_xlim(*XLIM); ax.set_ylim(*YLIM); ax.set_aspect("equal")
        ax.set_ylabel("$y/D$", fontsize=9)
        ax.tick_params(labelsize=8)
        ax.text(0.006, 0.93, f"$t/D$ = {lab}", transform=ax.transAxes,
                va="top", ha="left", fontsize=10, fontweight="bold",
                bbox=dict(fc="w", ec="0.6", alpha=0.9, pad=1.8))
        ax.text(0.994, 0.93, f"mode 1 = {energy[0]:.1f}%   "
                             f"(mode 2 = {energy[1]:.1f}%)",
                transform=ax.transAxes, va="top", ha="right", fontsize=7.5,
                color="0.2",
                bbox=dict(fc="w", ec="none", alpha=0.75, pad=1.2))
    axes[-1].set_xlabel("$x/D$   (0 = cylinder axis, dashed line = plate "
                        "trailing edge at 4$D$)", fontsize=10)
    fig.suptitle(title, fontsize=12.5, y=0.983)
    for ext, dpi in (("pdf", 300), ("png", 170)):
        p = os.path.join(ROOT, f"{fname}.{ext}")
        fig.savefig(p, dpi=dpi); print("wrote", p)
    plt.close(fig)


def make_lobe_figure(report):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 5.0),
                                   gridspec_kw=dict(width_ratios=[1.55, 1]))
    for lab, tD, e1, e2, xz, xl, sl, paired in report:
        c = "tab:red" if paired else "0.55"
        ax1.plot(xz, np.full_like(xz, tD), "|", ms=13, color=c, mew=1.6)
        if len(xl):
            ax1.scatter(xl, np.full_like(xl, tD), s=26,
                        c=["tab:red" if v > 0 else "tab:blue" for v in sl],
                        edgecolors="k", linewidths=0.4, zorder=3,
                        alpha=1.0 if paired else 0.35)
    ax1.axvline(4.0, color="k", lw=1.0, ls="--")
    ax1.text(4.15, 0.80, "plate trailing edge", fontsize=8, rotation=90,
             va="top")
    ax1.set_xlim(0, 25); ax1.set_ylim(-0.03, 0.82)
    ax1.set_xlabel("$x/D$"); ax1.set_ylabel("$t/D$")
    ax1.set_yticks([c[2] for c in CASES])
    ax1.set_title(f"Lobe centres (dots) and sign changes (ticks)\n"
                  f"of POD mode 1 along the cut $y/D$ = {YCUT}", fontsize=10)
    ax1.grid(alpha=0.25)

    ts = [r[1] for r in report]
    hl = [np.mean(np.diff(r[4][:6])) if len(r[4]) > 2 else np.nan
          for r in report]
    x1 = [r[4][0] if len(r[4]) else np.nan for r in report]
    pr = [r[7] for r in report]
    ax2.plot(ts, [2 * v for v in hl], "o-", color="tab:red",
             label=r"wake wavelength $\lambda/D$")
    ax2.plot(ts, x1, "s-", color="tab:blue",
             label="first sign change $x/D$")
    for t, v, p in zip(ts, x1, pr):
        if not p:
            ax2.annotate("", (t, v))
    ax2.set_xlabel("$t/D$"); ax2.set_ylabel("$x/D$")
    ax2.set_title("Only the oscillatory cases\n(mode 1/2 an energy pair) are "
                  "meaningful here", fontsize=10)
    ax2.grid(alpha=0.3); ax2.legend(fontsize=9)
    fig.tight_layout()
    for ext, dpi in (("pdf", 300), ("png", 170)):
        p = os.path.join(ROOT, f"FIG_mode1_lobe_positions.{ext}")
        fig.savefig(p, dpi=dpi); print("wrote", p)
    plt.close(fig)


def main():
    data, report = {}, []
    for lab, case, tD in CASES:
        X, Y, mu, energy = load_mode(case)
        Xg, Yg, Z = to_grid(X, Y, mu)
        Z = fix_sign(Xg, Yg, Z)
        data[case] = (Xg, Yg, Z, energy)

        Zn = envelope_normalise(Xg, Z)
        j = np.argmin(np.abs(Yg[:, 0] - YCUT))
        xs, prof = Xg[j], Zn[j].filled(np.nan)
        xz = zero_crossings(xs, prof, 4.0)
        xl, sl = lobe_extrema(xs, prof, 4.0)
        paired = energy[1] / energy[0] > 0.7
        report.append((lab, tD, energy[0], energy[1], xz, xl, sl, paired))

    make_panel_figure(data, False, "FIG_mode1_all_cases",
                      "First POD mode (streamwise velocity) — common axes, "
                      "true cylinder + plate position")
    make_panel_figure(data, True, "FIG_mode1_all_cases_norm",
                      "First POD mode, amplitude-normalised at each streamwise "
                      "station (shape/lobe positions only)")
    make_lobe_figure(report)

    L = [f"First POD mode — lobe positions along the cut y/D = +{YCUT}",
         "Zero-crossings measured downstream of the plate trailing edge "
         "(x/D > 4) on the envelope-normalised mode.",
         "'paired' = modes 1 and 2 are a near-degenerate energy pair, i.e. mode "
         "1 is one half of a travelling (vortex-shedding) mode; only then do "
         "'lobes' exist and only then is a lobe position physically "
         "meaningful.",
         "",
         f"{'t/D':>6} {'E1[%]':>7} {'E2[%]':>7} {'paired':>7}  "
         f"{'zero-crossings x/D (first six)':<46} {'lambda/D':>9}"]
    for lab, tD, e1, e2, xz, xl, sl, paired in report:
        s = " ".join(f"{v:6.2f}" for v in xz[:6]) if len(xz) else "(none)"
        lam = 2 * np.mean(np.diff(xz[:6])) if len(xz) > 2 else np.nan
        L.append(f"{lab:>6} {e1:7.2f} {e2:7.2f} {str(paired):>7}  {s:<46} "
                 + (f"{lam:9.2f}" if np.isfinite(lam) else "      ---"))
    txt = os.path.join(ROOT, "mode1_lobe_positions.txt")
    open(txt, "w").write("\n".join(L) + "\n")
    print("wrote", txt)
    print()
    print("\n".join(L))


if __name__ == "__main__":
    main()
