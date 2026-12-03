#!/usr/bin/env python3
"""
Mean and fluctuating (rms) surface pressure coefficient over the cylinder +
splitter plate, for the whole t/D sweep, drawn in the style of Fig. 3 of
Gao et al., Phys. Fluids 31, 057105 (2019) ("Control of circular cylinder
flow via bilateral splitter plates", 057105_1_online.pdf): mean on the left,
fluctuating on the right, side by side; serif type, ticks inward on all four
sides, thin lines carrying open markers, frameless legend across the top.

    (a) mean Cp,  full surface      (b) Cp' (rms), full surface
    (c) mean Cp,  plate zoom        (d) Cp' (rms), plate zoom

Each case is one plain coloured line; upper and lower surfaces are both drawn
solid (they differ by < 0.005 in Cp).  CP_MARKERS=1 restores the reference
style: open markers, solid = upper surface, dotted = lower surface.
CP_SET=slip plots the all-slip-wall sweep (cp_data_slip.npz).

Data: cp_data.npz from extract_cp.py.  Cp' is the rms of Cp about its mean
over the SAME snapshots and window as the mean (whole shedding periods; last
1 s for the steady cases), so the two columns describe one sample.

Critical points on the mean panels come from reattachment.npz
(extract_reattachment.py), exactly as in plot_cp_distribution.py: filled black
circle = reattachment on the plate, open circle = separation on the cylinder.
0.775D carries no reattachment dot (run not yet saturated; see
plot_cp_distribution.py, NO_REATT_DOT).
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator

from plot_cp_distribution import (load, curve, critical_points, NO_REATT_DOT,
                                  S_JOIN, SUFFIX)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, f"cp_mean_rms_distribution{SUFFIX}")

S_TE = 5.0708          # plate trailing edge, s/D (pi/2 + 3.5)
INK = "#000000"

# Revision 2026-09-25: type set at the size the CAPTION prints at, as in
# flexible_final/make_summary_figure.py.  jfm.cls \textwidth = 382.6 pt and a
# caption is \footnotesize = 8.7 bp; this 7.2 in canvas goes on the page at the
# text width, so every size is drawn 7.2 / 5.31 larger than it should print.
# At the old 8 - 11 pt the legend printed at 5.9 pt and the ticks at 7.4 pt.
FIG_W = 7.2
JFM_TEXT_W = 382.6 / 72.0
FS = 8.7 * FIG_W / JFM_TEXT_W         # 11.8 pt drawn -> 8.7 pt printed

ORDER = ["cyl", "thin", "0.1D", "0.2D", "0.3D", "0.4D", "0.5D", "0.6D", "0.7D",
         "0.775D"]
LABEL = {"cyl": "cylinder", "thin": "thin", "0.1D": "0.1", "0.2D": "0.2",
         "0.3D": "0.3", "0.4D": "0.4", "0.5D": "0.5", "0.6D": "0.6",
         "0.7D": "0.7", "0.775D": "0.775"}
# Origin's default series colours, which is what the reference figure uses
# (black, red, blue, magenta, cyan first), extended for ten series
COLOUR = {"cyl": "#000000", "thin": "#ff0000", "0.1D": "#0000ff",
          "0.2D": "#ff00ff", "0.3D": "#00b4d8", "0.4D": "#808000",
          "0.5D": "#000080", "0.6D": "#8000ff", "0.7D": "#ff8000",
          "0.775D": "#008040"}
# open markers, as in the reference; circles are kept free for the critical
# points so a series marker never reads as a separation/reattachment mark
MARKER = {"cyl": "D", "thin": "^", "0.1D": "v", "0.2D": "s", "0.3D": "<",
          "0.4D": ">", "0.5D": "p", "0.6D": "h", "0.7D": "X", "0.775D": "P"}
N_MARK = 11            # markers per curve on a full-surface panel
# CP_MARKERS=1 restores open markers + solid/dotted upper/lower surfaces;
# the default draws each case as one plain coloured line
MARKERS = os.environ.get("CP_MARKERS", "") == "1"


def style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Liberation Serif", "Nimbus Roman", "Times New Roman",
                       "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": FS,
        "axes.linewidth": 0.8, "axes.edgecolor": INK,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 4, "ytick.major.size": 4,
        "xtick.minor.size": 2, "ytick.minor.size": 2,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
    })


def draw(ax, data, key, lo, hi, n_mark):
    """Every case on one axis over lo <= s/D <= hi; returns the y range."""
    ymin, ymax = np.inf, -np.inf
    for name in ORDER:
        if name not in data or key not in data[name]:
            continue
        rec = dict(data[name])
        rec["cp"] = rec[key]            # curve() reads the "cp" field
        for side, ls in ((1, "-"), (-1, ":")):
            s, y = curve(rec, side)
            m = (s >= lo - 1e-9) & (s <= hi + 1e-9)
            if not m.any():
                continue
            s, y = s[m], y[m]
            if MARKERS:
                # markers evenly spaced in s, not in face index (faces are much
                # denser on the cylinder than on the plate); the lower surface is
                # offset by half a spacing so the two sets do not sit on each other
                step = (hi - lo) / n_mark
                off = 0.25 * step if side == 1 else 0.75 * step
                targets = np.arange(lo + off, hi, step)
                idx = np.unique(np.clip(np.searchsorted(s, targets), 0, len(s) - 1))
                ax.plot(s, y, ls, color=COLOUR[name], lw=0.9, zorder=3)
                ax.plot(s[idx], y[idx], MARKER[name], color=COLOUR[name], mfc="white",
                        mec=COLOUR[name], mew=0.8, ms=4.2, ls="none", zorder=4)
            else:
                # colour only: both surfaces solid (they differ by < 0.005 in Cp)
                ax.plot(s, y, "-", color=COLOUR[name], lw=1.1, zorder=3)
            ymin, ymax = min(ymin, y.min()), max(ymax, y.max())
    return ymin, ymax


def crit(ax, pts_by_case, filled, ms):
    for name, pts in pts_by_case.items():
        for s0, c0, _ in pts:
            if filled:
                ax.plot([s0], [c0], "o", color=INK, ms=ms, mec="white", mew=0.5,
                        zorder=6)
            else:
                ax.plot([s0], [c0], "o", mfc="white", mec=INK, mew=0.9, ms=ms,
                        zorder=6)


def body_brackets(ax, spans, y=-0.20):
    """Cylinder / Plate extents under the x axis (as in cp_distribution.png)."""
    tr = ax.get_xaxis_transform()
    for x0, x1, lab in spans:
        ax.annotate("", xy=(x0, y), xytext=(x1, y), xycoords=tr, textcoords=tr,
                    annotation_clip=False,
                    arrowprops=dict(arrowstyle="<->", color=INK, lw=0.6,
                                    shrinkA=0, shrinkB=0))
        ax.text(0.5 * (x0 + x1), y + 0.02, lab, transform=tr, ha="center",
                va="bottom", fontsize=FS, clip_on=False)


def main():
    data = load()
    if not all("cp_rms" in r for r in data.values()):
        raise SystemExit("cp_data.npz has no cp_rms -- rerun extract_cp.py")
    reatt = {k: v for k, v in critical_points(data, "flap", "reattachment").items()
             if k not in NO_REATT_DOT}
    sep = critical_points(data, "cylinder", "separation")

    style()
    fig, axs = plt.subplots(2, 2, figsize=(FIG_W, 7.6), dpi=300)
    fig.subplots_adjust(left=0.10, right=0.985, top=0.855, bottom=0.115,
                        wspace=0.30, hspace=0.45)
    (a, b), (c, d) = axs

    # ---- full surface -----------------------------------------------------
    for ax, key in ((a, "cp"), (b, "cp_rms")):
        draw(ax, data, key, 0.0, S_TE, N_MARK)
        ax.axvline(S_JOIN, color=INK, lw=0.6, ls=(0, (4, 3)), zorder=2)
        ax.set_xlim(0, 5.2)
        ax.set_xlabel("$s/D$", labelpad=1)
        body_brackets(ax, ((0.0, S_JOIN, "Cylinder"), (S_JOIN, S_TE, "Plate")),
                      y=-0.30)
    a.axhline(0.0, color=INK, lw=0.5, zorder=2)
    crit(a, reatt, True, 3.8)
    crit(a, sep, False, 3.8)
    a.set_ylim(-1.5, 1.1)
    a.set_ylabel("Mean Pressure Coefficient")
    b.set_ylim(bottom=0.0)
    b.set_ylabel("Fluctuating Pressure Coefficient")

    # ---- plate zoom -------------------------------------------------------
    for ax, key in ((c, "cp"), (d, "cp_rms")):
        y0, y1 = draw(ax, data, key, S_JOIN, S_TE, 8)
        pad = 0.06 * (y1 - y0)
        ax.set_ylim(y0 - pad if key == "cp" else 0.0, y1 + pad)
        ax.set_xlim(S_JOIN - 0.03, S_TE + 0.03)
        ax.set_xlabel("$s/D$", labelpad=1)
        body_brackets(ax, ((S_JOIN, S_TE, "Plate"),), y=-0.30)
    crit(c, reatt, True, 4.2)
    c.set_ylabel("Mean Pressure Coefficient")
    d.set_ylabel("Fluctuating Pressure Coefficient")

    # panel letters go wherever the panel is empty: upper right on the top row
    # (the stagnation peak fills the upper left of (a)), upper left below
    for ax, lab, x, ha in ((a, "a", 0.97, "right"), (b, "b", 0.97, "right"),
                           (c, "c", 0.03, "left"), (d, "d", 0.03, "left")):
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.text(x, 0.95, f"({lab})", transform=ax.transAxes, va="top", ha=ha,
                fontsize=FS)

    # ---- legend across the top, frameless, as in the reference ------------
    h, l = [], []
    for name in ORDER:
        if name not in data:
            continue
        if MARKERS:
            h.append(Line2D([], [], color=COLOUR[name], lw=0.9, marker=MARKER[name],
                            mfc="white", mec=COLOUR[name], mew=0.8, ms=4.2))
        else:
            h.append(Line2D([], [], color=COLOUR[name], lw=1.6))
        l.append("cylinder" if name == "cyl" else
                 ("thin plate" if name == "thin" else f"$t/D$ = {LABEL[name]}"))
    if MARKERS:
        h += [Line2D([], [], color=INK, lw=0.9, ls="-"),
              Line2D([], [], color=INK, lw=0.9, ls=":")]
        l += ["upper surface", "lower surface"]
    h += [Line2D([], [], color="none", marker="o", mfc=INK, mec="white", ms=4.2),
          Line2D([], [], color="none", marker="o", mfc="white", mec=INK, mew=0.9,
                 ms=4.2)]
    l += ["reattachment", "separation"]
    fig.legend(h, l, loc="upper center", ncol=4, frameon=False, fontsize=FS,
               handlelength=2.0, handletextpad=0.4, columnspacing=0.8,
               labelspacing=0.35, bbox_to_anchor=(0.52, 0.999))

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=300, facecolor="white")
        print("saved:", f"{OUT}.{ext}")


if __name__ == "__main__":
    main()
