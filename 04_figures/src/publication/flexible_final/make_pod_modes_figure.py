#!/usr/bin/env python3
"""Dominant POD modes of the flexible splitter plate, drawn as Sahu, Furquan &
Mittal (2019, figure 12) draw theirs.

    fig_flexible_pod_modes_percase  ONE PANEL PER STATION -- every U_p* of the
                                    sweep on its own, (a)--(h).  This is the one
                                    that goes in the paper.
    fig_flexible_pod_modes          one row, stations that share mode shapes
                                    merged into three panels
    fig_flexible_pod_modes_grid     two rows, the merged U_p* sweep over the
                                    thickness sweep at U_p* = 25

Each panel: the cylinder as a plain circle, each retained POD mode as one thin
black line leaving the cylinder along the plate, and a numeral at its tip giving
the rank of the mode in decreasing order of energy.  No axes.

What is decomposed
------------------
shapes/<tag>.npz holds the lateral deflection v(s, t) of the plate centreline at
400 instants over the converged tail of each case.  The mean is removed and the
fluctuation is decomposed by SVD; the modes kept are the fewest that carry 90 %
of the fluctuation energy, as in the reference ("account for about 90 % of its
energy content").  Mode shapes are normalised to a common largest excursion
(AMP, in D) -- a POD mode has no amplitude of its own -- and the sign is fixed
so that mode 1 ends above the axis and mode 2 below it, which keeps the two tip
numerals apart.

Grouping
--------
Stations whose retained modes are the SAME shapes share a panel, and the heading
lists every U_p* in it.  "Same" is measured, not assumed: the shape correlation
|<psi_a, psi_b>| of every retained mode must exceed MATCH against the station
drawn, or the build stops.  Across the sweep the modes fall into two families
(correlation ~0.5 between them, >= 0.98 within):

    family A  U_p* = 5, 15, 25, 50, 70, 90 and h/D = 0.2
    family B  U_p* = 30, 35 and h/D = 0.1

Below onset (U_p* <= 25) one mode already carries > 90 %, so only mode 1 is
drawn; above it every station needs two.

How many modes each station needs
---------------------------------
NO station in either sweep needs three.  At the 90 % cut of the reference the
count is 1 below onset and 2 above it, and mode 3 carries under 1 % everywhere
(0.00 % at U_p* = 5 and 15, 0.08 % at 25, 0.14/0.70/0.05/0.08/0.35 % at 30, 35,
50, 70, 100).  The reference's U_p* = 100 panel, which shows a third mode, has
no counterpart here: raising the cut to 99 % changes nothing, since two modes
already reach 99.5-100 % at every oscillating station.
"""
import os

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SH = os.path.join(HERE, "shapes")

D = 0.1
XC = 0.2                              # cylinder centre x [m]
CUT = 0.90                            # energy the retained modes must reach
MATCH = 0.97                          # shape correlation needed to share a panel
AMP = 0.55                            # largest excursion of a drawn mode [D]

# (drawn station, heading, stations the heading stands for)
SWEEP = [
    ("UP15", r"$U_p^{*} = 5,\ 15,\ 25$", ["UP5", "UP15", "UP25"]),
    ("UP30", r"$U_p^{*} = 30,\ 35$", ["UP30", "UP35"]),
    ("UP50", r"$U_p^{*} = 50,\ 70,\ 90$", ["UP50", "UP70", "UP90"]),
]
THICK = [
    ("t01d", r"$h/D = 0.1$", ["t01d"]),
    ("t02d", r"$h/D = 0.2$", ["t02d"]),
    ("UP25", r"$h/D = 0.3$", ["UP25"]),
]

# One panel per station: each draws its own modes, nothing is merged, so the
# reader compares the eight panels directly.  Which of them carry the SAME
# shapes is measured in families() and reported in the caption.
# 2026-09-26: U_p* = 90 replaces 100 (the 100 run stopped at t = 15.4 s, before its limit cycle)
SWEEP_STATIONS = ["UP5", "UP15", "UP25", "UP30", "UP35", "UP50", "UP70", "UP90"]
UPOF = {"UP5": 5, "UP15": 15, "UP25": 25, "UP30": 30,
        "UP35": 35, "UP50": 50, "UP70": 70, "UP90": 90, "UP100": 100}
PERCASE_NCOL = 3


def percase_rows():
    """SWEEP_STATIONS as rows of PERCASE_NCOL panels, each panel its own station."""
    specs = [(t, rf"$U_p^{{*}} = {UPOF[t]}$", [t]) for t in SWEEP_STATIONS]
    return [specs[i:i + PERCASE_NCOL]
            for i in range(0, len(specs), PERCASE_NCOL)]


def families():
    """Group the stations by the shapes of their retained modes.

    Two stations share a family when they keep the same NUMBER of modes and
    every retained mode matches, |<psi_a, psi_b>| >= MATCH.  This is the answer
    to "which cases have the same modes", so it is measured here rather than
    asserted in the caption by hand.
    """
    mods = {t: pod(t)[1] for t in SWEEP_STATIONS}
    fams = []
    for t in SWEEP_STATIONS:
        for f in fams:
            ref = mods[f[0]]
            if len(ref) == len(mods[t]) and min(
                    corr(a, b) for a, b in zip(ref, mods[t])) >= MATCH:
                f.append(t)
                break
        else:
            fams.append([t])
    print("\nMode families over the U_p* sweep "
          f"(same count and |<psi_a,psi_b>| >= {MATCH}):")
    for i, f in enumerate(fams):
        n = len(mods[f[0]])
        print(f"  family {i + 1}: {n} mode(s)  "
              + ", ".join(f"U*={UPOF[t]}" for t in f))
    # cross-family correlation of mode 1, so the caption can say how different
    for i in range(len(fams)):
        for j in range(i + 1, len(fams)):
            c = corr(mods[fams[i][0]][0], mods[fams[j][0]][0])
            print(f"  mode 1 of family {i + 1} vs family {j + 1}: corr {c:.3f}")
    return fams

INK = "#1a1a19"
LW = 0.6
XLIM = (-0.85, 4.6)
YLIM = (-0.95, 0.95)

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "text.color": INK,
    "savefig.facecolor": "white",
})

# type prints at the caption size, as in make_shape_figure.py
JFM_TEXT_W = 382.6 / 72.0
CAPTION_PT = 8.7


def jfm(canvas_w):
    return CAPTION_PT * canvas_w / JFM_TEXT_W


def pod(tag):
    """(x0, modes to 90 %, energy fractions) of the fluctuating deflection."""
    d = np.load(os.path.join(SH, f"{tag}.npz"))
    v = d["v_pod"]
    _, sv, vt = np.linalg.svd(v - v.mean(axis=0), full_matrices=False)
    e = sv ** 2 / (sv ** 2).sum()
    n = int(np.searchsorted(np.cumsum(e), CUT) + 1)
    return d["x0"], vt[:n], e


def corr(a, b):
    return abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b))


def check_group(drawn, named):
    _, m0, _ = pod(drawn)
    for t in named:
        _, m, e = pod(t)
        if len(m) != len(m0):
            raise SystemExit(f"{t} needs {len(m)} modes, {drawn} needs {len(m0)}")
        c = [corr(a, b) for a, b in zip(m, m0)]
        if min(c) < MATCH:
            raise SystemExit(f"{t} modes differ from {drawn}: corr {c}")
        print(f"    {t:6s} E = " + " / ".join(f"{100 * x:.1f}%" for x in e[:len(m)])
              + "   corr vs drawn " + " ".join(f"{x:.3f}" for x in c))


def panel(ax, tag, fs):
    x0, modes, _ = pod(tag)
    x = (x0 - XC) / D
    ax.add_patch(plt.Circle((0, 0), 0.5, fill=False, ec=INK, lw=LW, zorder=3))
    for k, psi in enumerate(modes):
        psi = psi * AMP / np.abs(psi).max()
        want = 1 if k % 2 == 0 else -1         # mode 1 tip up, mode 2 tip down
        if np.sign(psi[-1]) != want:
            psi = -psi
        # the plate leaves the cylinder surface; join the root to it
        xs = np.r_[0.5, x]
        ys = np.r_[0.0, psi]
        ax.plot(xs, ys, "-", lw=LW, color=INK, solid_capstyle="round", zorder=2)
        ax.text(xs[-1] + 0.08, ys[-1], f"{k + 1}", ha="left", va="center",
                fontsize=fs)
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_aspect("equal")
    ax.axis("off")


def build(rows, name, fig_w=7.2):
    fs = jfm(fig_w)
    ncols, nrows = max(len(r) for r in rows), len(rows)
    L, R, B, WSP = 0.012, 0.988, 0.01, 0.04
    cell_w = (R - L) * fig_w / (ncols + (ncols - 1) * WSP)
    art_h = cell_w * (YLIM[1] - YLIM[0]) / (XLIM[1] - XLIM[0])
    head_h = 2.0 * fs / 72.0
    fig_h = nrows * (art_h + head_h) + B * fig_w
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(nrows, ncols, left=L, right=R, wspace=WSP,
                          hspace=head_h / art_h, bottom=(B * fig_w) / fig_h,
                          top=1.0 - head_h / fig_h)
    i = 0
    for r, panels in enumerate(rows):
        for c, (drawn, heading, named) in enumerate(panels):
            print(f"{name} ({chr(97 + i)}) drawn from {drawn}")
            check_group(drawn, named)
            ax = fig.add_subplot(gs[r, c])
            panel(ax, drawn, fs)
            ax.text(0.0, 1.0, rf"({chr(97 + i)})  {heading}",
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=fs)
            i += 1
    for ext in ("pdf", "png"):
        p = os.path.join(HERE, f"{name}.{ext}")
        fig.savefig(p, dpi=400 if ext == "png" else None, bbox_inches="tight")
        print("wrote", p)
    plt.close(fig)


build(percase_rows(), "fig_flexible_pod_modes_percase")
families()
build([SWEEP], "fig_flexible_pod_modes")
build([SWEEP, THICK], "fig_flexible_pod_modes_grid")
