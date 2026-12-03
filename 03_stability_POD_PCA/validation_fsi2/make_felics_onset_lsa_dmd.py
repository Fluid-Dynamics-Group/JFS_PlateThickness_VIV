#!/usr/bin/env python3
"""FELiCS validation, 1 x 3 -- onset, St-Re, St-h/D.

    fig_felics_onset_lsa_dmd.pdf / .png

    (a) onset of shedding, the window boxed in (b): every base-flow LSA run
        near onset (Re <= 50; the other series of (b) are left out), the interpolated onset (sigma = 0) as the star, and
        onset values (Re_c, St_c) from the literature (numerical, experiment)
    (b) St vs Re, bare cylinder: LSA about the steady BASE flow and about the
        DNS time-MEAN flow, DMD of the DNS growth window (base-flow counterpart)
        and saturated window (mean-flow counterpart), Williamson (1988) and
        Roshko (1954) fits.  The box marks the window drawn in (a).
    (c) St vs h/D, cylinder + splitter plate -- panel (c) of
        fig_lsa_dmd_comparison, drawn by make_lsa_dmd_comparison.panel_c

Replaces the former third row (e)-(f) of validation_fsi2_felics (now
plot_validation.py draws only the Turek & Hron FSI2 panels).  Style, colours and
type are those of make_lsa_dmd_comparison.py, whose convention now holds for
all three panels: colour + line give the flow (blue dashed = base flow, red
solid = mean flow), the marker the method (circle LSA, square DMD), black the
DNS and the experimental fits.  One legend above the three panels.

Data: as make_lsa_dmd_comparison.py, plus the near-onset FELiCS runs
Re = 45, 46.5, 47.5 and the literature onset values, both as in
plot_validation.py.pre_split_20260930.
"""
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle

import make_lsa_dmd_comparison as L          # style, data, panel_c

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig_felics_onset_lsa_dmd")
BLUE, RED, INK, FS, MS, LW = L.BLUE, L.RED, L.INK, L.FS, L.MS, L.LW
GREY = "#8a8a84"

# ---------------------------------------------------------------------- data
# base-flow sweep + the extra near-onset runs (least-damped mode with
# omega_r > 0.2, St = omega_r / 2 pi), as in plot_validation.py
Re_b, St_b, sig_b = L.Re_b.copy(), L.St_b.copy(), L.sig_b.copy()
EXTRA = os.path.join(L.TA, "cylinder_Re{}", "modal_analysis", "output_dir",
                     "spectrum.csv")
for r_ in ("45", "46.5", "47.5"):
    f_ = EXTRA.format(r_)
    if os.path.isfile(f_):
        sp = np.loadtxt(f_, delimiter=",", skiprows=1)
        sp = sp[sp[:, 0] > 0.2]
        w_ = sp[np.argmax(sp[:, 1])]
        Re_b = np.append(Re_b, float(r_))
        St_b = np.append(St_b, w_[0] / (2 * np.pi))
        sig_b = np.append(sig_b, w_[1])
o = np.argsort(Re_b)
Re_b, St_b, sig_b = Re_b[o], St_b[o], sig_b[o]
k = np.where(np.diff(np.sign(sig_b)) > 0)[0][0]
Re_c = Re_b[k] - sig_b[k] * (Re_b[k + 1] - Re_b[k]) / (sig_b[k + 1] - sig_b[k])
St_c = np.interp(Re_c, Re_b, St_b)
print(f"FELiCS base-flow onset: Re_c = {Re_c:.2f}, St_c = {St_c:.4f}")

# literature onset values (Re_c, St_c), see plot_validation.py.pre_split_20260930
LIT_EXP = [(47.9, 0.122), (47.2, 0.116), (47.4, 0.122)]
LIT_NUM = [(46.2, 0.138), (47.0, 0.132), (46.9, 0.117), (46.6, 0.119),
           (47.0, 0.114), (46.7, 0.113)]

mf, gr, sa = L.mf, L.gr, L.sa
ZX, ZY = (43.5, 50.5), (0.108, 0.142)       # window of (a), box in (b)


# ------------------------------------------------------------------- helpers
def st_re(ax, errbars=True):
    """The St-Re data of (b); (a) draws the same and zooms in."""
    L.experiments(ax)
    ax.plot(Re_b, St_b, "--o", color=BLUE, lw=LW, ms=MS - 1.5, mec=BLUE,
            dashes=(4, 2), zorder=4)
    ax.plot(mf["Re"], mf["St_mean"], "-o", color=RED, lw=LW, ms=MS, mec=RED,
            zorder=4)
    if errbars:
        # 2026-09-30: no bar at Re = 150 (short growth window, wide spread)
        g = gr[gr["Re"] < 150]
        ax.errorbar(g["Re"], g["St"],
                    yerr=[g["St"] - g["St_lo"], g["St_hi"] - g["St"]],
                    fmt="none", ecolor=BLUE, elinewidth=0.8, capsize=2.5,
                    zorder=3)
    ax.plot(gr["Re"], gr["St"], "--s", color=BLUE, lw=LW, ms=MS - 0.6,
            mec=BLUE, dashes=(4, 2), zorder=4)
    ax.plot(sa["Re"], sa["St"], "-s", color=RED, lw=LW, ms=MS - 0.6, mec=RED,
            zorder=4)


# -------------------------------------------------------------------- figure
fig, (a, b, c) = plt.subplots(1, 3, figsize=(L.FIG_W, 3.35))
fig.subplots_adjust(left=0.085, right=0.99, top=0.70, bottom=0.15,
                    wspace=0.42)

# (a) onset: base-flow LSA near onset only, as in the former panel (e)
near = Re_b <= 50.5
a.plot(Re_b[near], St_b[near], "--o", color=BLUE, lw=LW, ms=MS - 1.5, mec=BLUE,
       dashes=(4, 2), zorder=4)
a.plot(*zip(*LIT_NUM), "o", color=GREY, mfc="white", mew=1.0, ms=MS,
       zorder=5)
a.plot(*zip(*LIT_EXP), "s", color=INK, ms=MS - 0.6, zorder=5)
a.plot([Re_c], [St_c], "*", color=BLUE, ms=13, mec=INK, mew=0.6, zorder=6)
a.set_xlim(*ZX)
a.set_ylim(*ZY)
a.set_xticks([44, 46, 48, 50])
a.set_yticks([0.11, 0.12, 0.13, 0.14])
a.set_xlabel(r"$Re$")
a.set_ylabel(r"$St$")
a.minorticks_on()

# (b) St-Re, with the window of (a) boxed
st_re(b)
L.re_axis(b)
b.set_ylim(0.09, 0.20)
b.set_yticks([0.10, 0.12, 0.14, 0.16, 0.18, 0.20])
BOX = dict(color="0.35", lw=0.8)
b.add_patch(Rectangle((ZX[0], ZY[0]), ZX[1] - ZX[0], ZY[1] - ZY[0],
                      fill=False, zorder=6, **BOX))
# zoom lines: top of the box -> top-right of (a), bottom -> bottom-right
for yb, ya in ((ZY[1], 1.0), (ZY[0], 0.0)):
    fig.add_artist(ConnectionPatch(xyA=(ZX[0], yb), coordsA=b.transData,
                                   xyB=(1.0, ya), coordsB=a.transAxes,
                                   zorder=-1, **BOX))
# the lines run under (b): see-through face, white behind its y labels
b.set_facecolor("none")
for t in b.get_yticklabels() + [b.yaxis.label]:
    t.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.6))

# (c) h/D
L.panel_c(c, with_legend=False)

for ax, lab in zip((a, b, c), "abc"):
    ax.text(0.0, 1.015, f"({lab})", transform=ax.transAxes, ha="left",
            va="bottom", fontsize=FS)

# one legend for the three panels, column by column:
# method x flow | DNS + fits | onset (a)
H = [Line2D([], [], ls="-", marker="o", color=RED, lw=LW, ms=MS),
     Line2D([], [], ls="--", marker="o", color=BLUE, lw=LW, ms=MS - 1.5,
            dashes=(4, 2)),
     Line2D([], [], ls="-", marker="s", color=RED, lw=LW, ms=MS - 0.6),
     Line2D([], [], ls="--", marker="s", color=BLUE, lw=LW, ms=MS - 0.6,
            dashes=(4, 2)),
     Line2D([], [], ls="-", marker="o", color=INK, lw=LW, ms=MS + 3.0,
            mfc="none", mew=1.0),
     Line2D([], [], ls="-", color=INK, lw=1.0),
     Line2D([], [], ls=":", color=INK, lw=1.2),
     Line2D([], [], ls="none", marker="*", color=BLUE, ms=13, mec=INK, mew=0.6),
     Line2D([], [], ls="none", marker="o", color=GREY, mfc="white", mew=1.0,
            ms=MS),
     Line2D([], [], ls="none", marker="s", color=INK, ms=MS - 0.6)]
T = ["LSA, mean flow", "LSA, base flow",
     "DMD, mean flow (saturated)", "DMD, base flow (growth)",
     "DNS", "Williamson (1988)", "Roshko (1954)",
     "LSA, onset", "Numerical, onset", "Experiment, onset"]
fig.legend(H, T, loc="upper center", bbox_to_anchor=(0.54, 1.0), ncol=3,
           frameon=False, fontsize=FS, handlelength=2.2, handletextpad=0.4,
           labelspacing=0.15, columnspacing=1.2)

for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}.{ext}", dpi=400 if ext == "png" else None,
                bbox_inches="tight")
    print("wrote", f"{OUT}.{ext}")
