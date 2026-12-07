#!/usr/bin/env python3
"""Fig. 2 (draft fig2_wake_grid_forces), revised for JFS.

Same layout: 3 x 3 instantaneous-vorticity grid (unstable | stable | unstable)
over the three force panels.  Changes asked for (and nothing else):
  * omega_z non-dimensional, omega_z D/U_inf.  The draft panels were ParaView
    exports coloured at +/-10 1/s; for the plates (D = 0.1 m, U = 1 m/s) that
    would be +/-1 in omega_z D/U -- but decoding the draft colours of the
    steady h/D = 0.3 panel against the computed field gives full colour at
    |omega_z D/U| = 2.9 (IQR 2.5-3.2), so the draft key did not match its
    panels.  The bare cylinder run also has D = 0.04 m, unlike the plates.
    All nine panels are therefore drawn from the non-dimensional fields of
    ../fields/rigid_*.npz (extract_rigid.py: same runs, snapshot of maximum v
    at x/D = 6 in the last 50 convective units) at one range, +/-3, which
    reproduces the draft's colouring.
  * colour bar moved out of panel (a), below the grid, labelled
    omega_z D/U_inf;
  * force row: bare cylinder as a categorical "Cyl." tick left of h/D = 0
    behind a dotted line, same black circle as the plate cases (no red
    square at h/D = 0);
  * stable band 0.23 <= h/D <= 0.74 (was 0.249-0.735);
  * (j) y range 0.8-1.4.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import jfs_style as js

sys.path.insert(0, P("/home/iman/publication/results_section"))
import plot_force_coefficient_comparison as fc          # noqa: E402  data only
js.apply()

FIELDS = P("/home/iman/publication/paper_figures/fields")
COLUMNS = [("Unstable", [("cyl", None, "Bare cylinder"),
                         ("0.1D", 0.1, r"$h/D = 0.1$"),
                         ("0.2D", 0.2, r"$h/D = 0.2$")]),
           ("Stable", [("0.3D", 0.3, r"$h/D = 0.3$"),
                       ("0.5D", 0.5, r"$h/D = 0.5$"),
                       ("0.6D", 0.6, r"$h/D = 0.6$")]),
           ("Unstable", [("0.7D", 0.7, r"$h/D = 0.7$"),
                         ("0.775D", 0.775, r"$h/D = 0.775$"),
                         ("1.0D", 1.0, r"$h/D = 1$")])]
XL, XR, YB, YT = -0.7, 16.0, -2.0, 2.0
WZ = 3.0

# layout, inches
W = js.W2
ML, MR, MT = 0.40, 0.08, 0.02
WGAP = 0.12
HEAD, CAP = 0.17, 0.16
XLAB = 0.30
CB_GAP, CB_H, CB_LAB = 0.10, 0.07, 0.22
F_LET, F_H, F_XLAB = 0.16, 1.25, 0.33
F_GAP = 0.52


def wake(ax, tag, hD):
    d = np.load(f"{FIELDS}/rigid_{tag}.npz")
    gx, gy, w = d["gx"], d["gy"], d["w_inst"]
    i = (gx >= XL - 0.05) & (gx <= XR + 0.05)
    j = (gy >= YB - 0.05) & (gy <= YT + 0.05)
    ax.pcolormesh(gx[i], gy[j], np.nan_to_num(w[np.ix_(j, i)]), cmap="RdBu_r", vmin=-WZ,
                  vmax=WZ, shading="gouraud", rasterized=True, lw=0)
    js.body(ax, hD)
    ax.set_xlim(XL, XR)
    ax.set_ylim(YB, YT)
    ax.set_aspect("equal")
    ax.set_yticks([])
    ax.set_xticks(np.arange(0, 16.1, 2))
    ax.tick_params(which="both", length=0, top=False, right=False)
    for sp in ax.spines.values():
        sp.set_linewidth(0.5)
        sp.set_color("0.25")


def force_row(axs):
    tD = np.array([r[0] for r in fc.DATA])
    cd = np.array([r[1] for r in fc.DATA])
    cdr = np.array([r[2] for r in fc.DATA])
    clr = np.array([r[3] for r in fc.DATA])
    st = np.array([r[4] for r in fc.DATA])
    mk = dict(ls="none", marker="o", ms=js.MS, color="black", zorder=4)

    def dashed(ax, x, y):
        # dashes only inside one regime, never across a stable/unstable edge
        edges = np.flatnonzero(st[1:] != st[:-1]) + 1
        for seg in np.split(np.arange(len(x)), edges):
            if len(seg) > 1:
                ax.plot(x[seg], y[seg], color="black", lw=0.75,
                        dashes=(4, 2.5), zorder=3)

    def cyl_link(ax, ycyl, y0):
        # bare cylinder (unstable) joined to h/D = 0 (unstable), dashed
        ax.plot([js.CYL_X, tD[0]], [ycyl, y0], color="black", lw=0.75,
                dashes=(4, 2.5), zorder=3)

    # (j) mean drag, band unlabelled as in the draft
    ax = axs[0]
    js.stable_band(ax)
    dashed(ax, tD, cd)
    ax.plot(tD, cd, **mk)
    cyl_link(ax, fc.CYL["Cd"], cd[0])
    ax.plot([js.CYL_X], [fc.CYL["Cd"]], **mk)
    ax.set_ylim(0.8, 1.4)
    ax.set_yticks(np.arange(0.8, 1.41, 0.1))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.1f}"))
    ax.set_yticks(np.arange(0.85, 1.4, 0.1), minor=True)
    ax.set_ylabel(r"$\overline{C_D}$")

    # (k) r.m.s. drag, log; steady cases on the declared floor
    ax = axs[1]
    js.stable_band(ax)
    ax.set_yscale("log")
    y = np.where(st, fc.CD_RMS_FLOOR, cdr)
    dashed(ax, tD, y)
    ax.plot(tD, y, **mk)
    cyl_link(ax, fc.CYL["Cd_rms"], y[0])
    ax.plot([js.CYL_X], [fc.CYL["Cd_rms"]], **mk)
    ax.set_ylim(fc.CD_RMS_BOTTOM, 1e0)
    ax.set_yticks(np.logspace(-7, 0, 8))
    ax.yaxis.set_minor_locator(plt.LogLocator(base=10, subs=np.arange(2, 10) * 0.1,
                                              numticks=100))
    ax.yaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_ylabel(r"$C_{D,\mathrm{rms}}$")

    # (l) r.m.s. lift
    ax = axs[2]
    js.stable_band(ax)
    dashed(ax, tD, clr)
    ax.plot(tD, clr, **mk)
    cyl_link(ax, fc.CYL["Cl_rms"], clr[0])
    ax.plot([js.CYL_X], [fc.CYL["Cl_rms"]], **mk)
    ax.set_ylim(-0.1, 0.6)
    ax.set_yticks(np.arange(-0.1, 0.61, 0.1))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: js.minus(round(v, 1), "{:.1f}")))
    ax.set_yticks(np.arange(-0.05, 0.6, 0.1), minor=True)
    ax.set_ylabel(r"$C_{L,\mathrm{rms}}$")
    for ax in axs:
        js.cyl_axis(ax)


def main():
    pw = (W - ML - MR - 2 * WGAP) / 3
    ph = pw * (YT - YB) / (XR - XL)
    y_grid_end = MT + HEAD + 3 * (CAP + ph)
    y_cb = y_grid_end + XLAB + CB_GAP
    y_f = y_cb + CB_H + CB_LAB + F_LET
    H = y_f + F_H + F_XLAB
    fig = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    # stable column background, behind the axes
    x_st = ML + pw + WGAP - 0.05
    fig.add_artist(Rectangle((x_st / W, 1 - (y_grid_end + XLAB) / H),
                             (pw + 0.10) / W, (y_grid_end + XLAB - MT + 0.01) / H,
                             transform=fig.transFigure, fc=js.SHADE, ec="none",
                             zorder=-10))
    k = 0
    for c, (head, col) in enumerate(COLUMNS):
        x = ML + c * (pw + WGAP)
        fig.text((x + pw / 2) / W, 1 - MT / H, head, ha="center", va="top")
        for r, (tag, hD, cap) in enumerate(col):
            y = MT + HEAD + r * (CAP + ph) + CAP
            ax = fig.add_axes(box(x, y, pw, ph))
            wake(ax, tag, hD)
            if r == 2:
                ax.set_xlabel(r"$x/D$", labelpad=1)
            else:
                ax.set_xticklabels([])
            js.letter(ax, f"({chr(97 + k)})  {cap}", dy=1.5)
            k += 1

    cw = 0.40 * (W - ML - MR)
    js.hbar(fig, box(ML + 0.5 * (W - ML - MR - cw), y_cb, cw, CB_H), "RdBu_r",
            WZ, r"$\omega_z D/U_\infty$", ticks=[-3, -1.5, 0, 1.5, 3])

    fw = (W - ML - MR - 2 * F_GAP) / 3
    faxs = [fig.add_axes(box(ML + i * (fw + F_GAP), y_f, fw, F_H))
            for i in range(3)]
    force_row(faxs)
    for ax in faxs:
        js.letter(ax, f"({chr(97 + k)})", dy=2.0)
        k += 1
    js.save(fig, "fig2_wake_grid_forces")


if __name__ == "__main__":
    main()
