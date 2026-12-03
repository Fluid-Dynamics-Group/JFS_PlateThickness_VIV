#!/usr/bin/env python3
"""Panels (h) and (i) of the composite Fig. 1, re-plotted at their final size.

Re-plotted (instead of cropped from the fig2 PNG) so their axis text and legend
print at the same size as the mesh / vorticity panels: STIXGeneral 14.9 pt at
600 dpi, i.e. the fig2 font at its native scale.

(h) transverse tip displacement u_y, 24-28 s, from data/L*.npz (tip traces of
    run_L1_base / run_L2_mid_re152 / run_L3_double_refined, copied from
    Expansion/ubuntu_system/mesh_convergence_02D_re152).
(i) deviation from L3 (%) of
      y_max : half peak-to-peak u_y over 20-40 s      (computed here)
      f     : zero-crossing frequency of u_y, 20-40 s (computed here)
      C_D   : mean drag coefficient -- NOT in the npz files; the values were
              read off the original fig2 panel (h) marker centres (+/-0.01 %).
    The computed y_max and f reproduce the original panel's markers.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

HERE = os.path.dirname(os.path.abspath(__file__))
DPI = 600
PT = 14.9                                  # fig2 text size (STIXGeneral)
COL = {"L1": "#2a78d6", "L2": "#eb6834", "L3": "#1baf7a"}     # fig2 colours
LS = {"L1": "-", "L2": "--", "L3": "-."}
CELLS = {"L1": 14375, "L2": 32284, "L3": 72384}
CD_DEV = {"L1": -1.47, "L2": -0.94, "L3": 0.0}   # digitised from fig2
WIN = (20.0, 40.0)                         # saturated limit cycle, common to all

# pixel layout, taken from the fig2 (g)/(h) row so spacing looks the same
TOP = 160            # panel-letter row top -> plot frame top
BOTTOM = 297         # plot frame bottom -> bottom of x label
LEFT_H = 420         # left edge -> (h) frame  (y label + tick labels)
LEFT_I = 324         # start of (i) y label -> (i) frame
GAP_HI = 215         # (h) frame right -> start of (i) y label
RIGHT = 60           # overhang of the last x tick label

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": PT,
    "axes.linewidth": 1.0,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 5, "ytick.major.size": 5,
    "xtick.minor.size": 2.5, "ytick.minor.size": 2.5,
    "xtick.major.width": 0.9, "ytick.major.width": 0.9,
    "legend.fontsize": PT,
})


def _freq(t, u):
    u = u - u.mean()
    i = np.where((u[:-1] < 0) & (u[1:] >= 0))[0]
    tc = t[i] - u[i] * (t[i + 1] - t[i]) / (u[i + 1] - u[i])
    return (len(tc) - 1) / (tc[-1] - tc[0])


def load():
    data, stats = {}, {}
    for k in ("L1", "L2", "L3"):
        d = np.load(f"{HERE}/data/{k}.npz")
        t, uy = d["t"], d["uy"]
        data[k] = (t, uy)
        m = (t >= WIN[0]) & (t <= WIN[1])
        stats[k] = (0.5 * np.ptp(uy[m]), _freq(t[m], uy[m]))
    ref = stats["L3"]
    dev = {k: (100 * (stats[k][0] / ref[0] - 1), CD_DEV[k],
               100 * (stats[k][1] / ref[1] - 1)) for k in stats}
    return data, dev


def render(width_px, height_px):
    """Return (rgb array, x of (h) frame, x of (i) frame) at exactly this size."""
    data, dev = load()
    fig = plt.figure(figsize=(width_px / DPI, height_px / DPI), dpi=DPI)
    wplot = width_px - LEFT_H - GAP_HI - LEFT_I - RIGHT
    wh = round(wplot * 1667 / (1667 + 1499))        # fig2 frame-width ratio
    wi = wplot - wh
    xh = LEFT_H
    xi = xh + wh + GAP_HI + LEFT_I
    hb = height_px - TOP - BOTTOM
    ax_h = fig.add_axes([xh / width_px, BOTTOM / height_px,
                         wh / width_px, hb / height_px])
    ax_i = fig.add_axes([xi / width_px, BOTTOM / height_px,
                         wi / width_px, hb / height_px])

    # (h) tip displacement
    for k in ("L1", "L2", "L3"):
        t, uy = data[k]
        m = (t >= 23.9) & (t <= 28.1)
        ax_h.plot(t[m], uy[m] * 1e3, color=COL[k], ls=LS[k], lw=1.6, label=k)
    ax_h.set_xlim(24, 28)
    ax_h.set_ylim(-100, 165)
    ax_h.set_yticks([-80, -40, 0, 40, 80])
    ax_h.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax_h.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax_h.set_xlabel(r"$t$ (s)")
    ax_h.set_ylabel(r"$u_y$ (mm)", labelpad=2)
    ax_h.legend(loc="upper center", ncol=3, frameon=False, handlelength=1.1,
                columnspacing=0.6, handletextpad=0.3, borderaxespad=0.15)

    # (i) deviation from the finest grid
    x = np.arange(3)
    keys = ("L1", "L2", "L3")
    spec = [(0, r"$y_{\max}$", "black", "o", "-"),
            (1, r"$\overline{C}_D$", "#7b3294", "s", "--"),
            (2, r"$f$", "#a6611a", "^", "-.")]
    ax_i.axhline(0, color="#9a9a9a", lw=0.8, zorder=1)
    for j, lab, c, mk, ls in spec:
        ax_i.plot(x, [dev[k][j] for k in keys], color=c, ls=ls, lw=1.4,
                  marker=mk, ms=6, label=lab, zorder=3)
    ax_i.set_xticks(x, [f"{CELLS[k] / 1e3:.1f}" for k in keys])
    ax_i.set_xlim(-0.35, 2.35)
    ax_i.set_ylim(-5.6, 1)
    ax_i.set_yticks([-4, -2, 0])
    ax_i.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax_i.tick_params(axis="x", which="minor", top=False, bottom=False)
    ax_i.set_xlabel(r"Cells ($\times 10^3$)")
    ax_i.set_ylabel("Deviation from L3 (%)", labelpad=2)
    ax_i.legend(loc="lower right", frameon=False, handlelength=1.6,
                handletextpad=0.3, labelspacing=0.15, borderaxespad=0.15)

    fig.canvas.draw()
    rgb = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    print("(i) deviations [y_max, C_D, f] %:",
          {k: tuple(round(v, 3) for v in dev[k]) for k in keys})
    return rgb, xh, xi
