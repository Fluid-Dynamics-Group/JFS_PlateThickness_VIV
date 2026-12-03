#!/usr/bin/env python3
"""Figure 6: the flexible-plate U_p* sweep, one row per case.

  left    plate pattern over one period (fig_flexible_shapes_grid); the POD
          modes that carry 90 % of the deflection energy
          (make_pod_modes_figure.pod()) are named by number beside the tips
  middle  tip displacement Y/D(t) (fig_flexible_shapes_history)
  right   omega_z snapshot (fig_flexible_vorticity), wake-type marks removed

Revision v2 (2026-10-25, user): modes not a separate panel; no E / %; no S or
split marks; U_p* = 90 dropped; f = 0 for U_p* = 5 and 15 (they decay -- the
1.65 / 0.71 Hz of the shapes files is the frequency of the transient only), and
for U_p* = 25 as well (user, 2026-10-25: stable, no shedding -> 0, not a dash).

Every panel is drawn by the source builder's own function, so lines, scales,
amplification factors and fields are the ones of the source figures:
  make_shape_figure.panel()                     (flexible_final, imported)
  pod()  of make_pod_modes_figure.py            (exec'd up to its build calls)
  wake() of make_vorticity_figure.py            (exec'd up to its canvas block)
Each row is ONE case, so a case below onset gets its own fan and its own
amplification (the grid merged U_p* = 5, 15, 25 into the U_p* = 15 fan).

Type: STIX 17 pt on a 13.22 in canvas, as Figs 1-5 -- place at width=\\textwidth.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FF = "/home/iman/publication/flexible_final"
sys.path.insert(0, FF)
os.chdir(FF)                                           # mode_content reads ./
import make_shape_figure as msf                        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig6_flexible_cases")
PT = 17.0
FIG_W = 13.22
SCALE = FIG_W / 7.2                    # the source canvases are 7.2 in wide
D = msf.D
INK = msf.INK
RED = "#c02026"                        # single-station trace of the history fig


def source(name, stop):
    src = open(os.path.join(FF, name)).read()
    ns = {"__file__": os.path.join(FF, name), "__name__": "src"}
    exec(src[:src.index(stop)], ns)
    return ns


POD = source("make_pod_modes_figure.py", "build(percase_rows()")
VOR = source("make_vorticity_figure.py", "# ------------------------------------------------------------------ canvas --")

# line weights of the source figures, scaled to this canvas
msf.LW = 0.6 * SCALE
VOR["SINGLES"], VOR["SPLITS"] = {}, {}   # no wake-type marks in the panels

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": PT,
    "axes.linewidth": 1.0,
    "axes.edgecolor": "black", "axes.labelcolor": "black",
    "text.color": "black", "xtick.color": "black", "ytick.color": "black",
    "savefig.facecolor": "white",
})

# (tag, U_p*, shape-panel kind, wake heading) -- kind as the shapes grid draws
# it: a decayed case is a fan, a limit cycle a family over one period
CASES = [("UP5", 5, "fan"), ("UP15", 15, "fan"), ("UP25", 25, "fan"),
         ("UP30", 30, "cycle"), ("UP35", 35, "cycle"), ("UP50", 50, "cycle"),
         ("UP70", 70, "cycle")]
WAKE = {tag: kind for tag, _, kind in VOR["CASES"]}
NO_FREQ = msf.NO_FREQ                  # U_p* = 25: no identifiable frequency
ZERO_FREQ = {"UP5", "UP15", "UP25"}    # decayed / stable: no sustained motion
ROUND = (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0,
         1.5, 2.0, 3.0)

# layout, inches
ROW_H = 1.60                           # art height of every panel in a row
MARG_L, MARG_R, MARG_T = 0.06, 0.06, 0.06
HEAD = 0.36                            # heading line over each row
FOOT = 0.40                            # history tick numbers under each row
T_LAB = 0.34                           # "t [s]" under the last row
HIST_GAP = 1.16                        # y tick numbers + Y/D label
VORT_GAP = 0.24
CB_TIT, CB_H, CB_LAB = 0.40, 0.17, 0.36
PAT_XLIM = (-0.85, 5.15)               # msf.XLIM + room for the mode numbers
W_PAT = ROW_H * (PAT_XLIM[1] - PAT_XLIM[0]) / (msf.YLIM[1] - msf.YLIM[0])
W_VOR = ROW_H * (VOR["XR"] - VOR["XL"]) / (VOR["YT"] - VOR["YB"])
W_HIS = FIG_W - MARG_L - MARG_R - W_PAT - HIST_GAP - VORT_GAP - W_VOR


def freq(tag):
    if tag in ZERO_FREQ:
        return r"$f = 0$"
    if tag in NO_FREQ:
        return r"$f = $ —"
    f = float(np.load(os.path.join(msf.SH, f"{tag}.npz"))["f_tip"])
    return rf"$f = {f:.2f}$ Hz"


def mode_numbers(ax, tag):
    """Name the retained POD modes (90 % energy cut) beside the plate tips."""
    _, m, _ = POD["pod"](tag)
    ax.set_xlim(*PAT_XLIM)
    tip = max(ln.get_xdata()[-1] for ln in ax.get_lines())
    ax.text(tip + 0.2, 0.0, ", ".join(str(i + 1) for i in range(len(m))),
            ha="left", va="center", fontsize=PT)
    return len(m)


def history(ax, tag, last):
    """Y/D(t) of one station, drawn as the single-station panels of
    fig_flexible_shapes_history: red, solid, not amplified, full record."""
    d = np.load(os.path.join(FF, "histories", f"{tag}.npz"))
    t, y = d["t"], d["uy"] / D
    ax.plot(t, y, "-", lw=0.5 * SCALE, color=RED, solid_capstyle="round",
            zorder=2)
    ax.axhline(0.0, lw=0.4 * SCALE, color="0.6", zorder=0)
    top = np.abs(y).max()
    lim = next((v for v in ROUND if v >= top * 1.12), top * 1.2)
    ax.set_ylim(-1.10 * lim, 1.10 * lim)
    ax.set_yticks([-lim, 0, lim])
    ax.set_yticklabels([f"{-lim:g}".replace("-", "−"), "0", f"{lim:g}"])
    ax.set_xlim(0, t[-1])
    ax.set_ylabel(r"$Y/D$", labelpad=2)
    if last:
        ax.set_xlabel(r"$t$ [s]", labelpad=2)
    ax.tick_params(labelsize=PT, length=4.0, width=0.9, pad=3)
    return lim, top


def main():
    row_pitch = HEAD + ROW_H + FOOT
    fig_h = (MARG_T + len(CASES) * row_pitch + T_LAB + CB_TIT + CB_H + CB_LAB
             + 0.08)
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def box(x, y_top, w, h):
        return [x / FIG_W, (fig_h - y_top - h) / fig_h, w / FIG_W, h / fig_h]

    x_pat = MARG_L
    x_his = x_pat + W_PAT + HIST_GAP
    x_vor = x_his + W_HIS + VORT_GAP
    letters = iter("abcdefghijklmnopqrstuvwx")

    def head(ax, h, text):
        ax.text(0.0, 1.0 + 0.07 / h, f"({next(letters)})  {text}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=PT)

    for r, (tag, up, kind) in enumerate(CASES):
        y = MARG_T + r * row_pitch + HEAD
        ap = fig.add_axes(box(x_pat, y, W_PAT, ROW_H))
        k, n = msf.panel(ap, [tag], kind)
        head(ap, ROW_H, rf"$U_p^{{*}} = {up}$")
        nm = mode_numbers(ap, tag)

        ah = fig.add_axes(box(x_his, y, W_HIS, ROW_H))
        lim, top = history(ah, tag, r == len(CASES) - 1)
        head(ah, ROW_H, freq(tag))

        av = fig.add_axes(box(x_vor, y, W_VOR, ROW_H))
        t = VOR["wake"](av, tag)
        for sp in av.spines.values():
            sp.set_linewidth(1.0)
        head(av, ROW_H, WAKE[tag].format(t=t))
        print(f"U*={up:3d}  {kind:5s} {n:2d} lines x{k:<5d} "
              f"modes {nm}  "
              f"Y/D peak {top:.3g} (axis +-{lim:g})  {freq(tag):18s} "
              f"wake t={t:.2f} s")

    # omega_z key under the vorticity column (the source carried it inside (a))
    y_cb = MARG_T + len(CASES) * row_pitch - FOOT + T_LAB + CB_TIT
    cw = 0.75 * W_VOR
    cax = fig.add_axes(box(x_vor + 0.5 * (W_VOR - cw), y_cb, cw, CB_H))
    wz = VOR["WZ"]
    cax.imshow(np.linspace(-1, 1, 512)[None, :], aspect="auto", cmap="RdBu_r",
               extent=[-wz, wz, 0, 1])
    cax.set_yticks([])
    cax.set_xticks([-wz, 0, wz])
    cax.set_xticklabels([rf"$-{wz:.0f}$", r"$0$", rf"$+{wz:.0f}$"])
    cax.tick_params(axis="x", direction="out", length=5, width=0.9,
                    labelsize=PT, pad=3)
    for sp in cax.spines.values():
        sp.set_linewidth(0.8)
    cax.set_title(r"$\omega_z$", fontsize=PT, pad=5)

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600 if ext == "png" else None)
        print("saved:", f"{OUT}.{ext}")
    print(f"canvas {FIG_W:.2f} x {fig_h:.2f} in; widths pattern {W_PAT:.2f}, "
          f"history {W_HIS:.2f}, vorticity {W_VOR:.2f}")


if __name__ == "__main__":
    main()
