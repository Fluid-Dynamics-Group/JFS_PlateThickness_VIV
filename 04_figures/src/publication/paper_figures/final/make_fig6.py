#!/usr/bin/env python3
"""Fig. 6 (draft fig6_flexible_cases), revised for JFS.

Same three columns, drawn by the same flexible_final builders (plate pattern
make_shape_figure.panel, POD mode count pod(), wake() of
make_vorticity_figure).  Changes asked for:
  * six rows: U_p* = 15 cut (5, 25, 30, 35, 50, 70);
  * time and frequency non-dimensional: tU_inf/D, fD/U_inf (D = 0.1 m,
    U_inf = 1 m/s); vorticity labelled omega_z D/U_inf (the fields already
    are, +/-2);
  * U_p* = 25 row: the h/D = 0.1 (blue) and 0.2 (black) plates at the same
    U_p* added to the h/D = 0.3 trace (red), with their thicknesses and
    frequencies over the panel in the trace colours, as in
    fig_flexible_shapes_history (f_tip of shapes/t01d, t02d);
  * column 1: "1" / "1, 2" -> "mode 1" / "modes 1+2";
  * wake modes in Williamson & Roshko terms: 2S; 2S with split vortices
    ("negative vortex" dropped).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys
import numpy as np
import matplotlib.pyplot as plt

import jfs_style as js

FF = P("/home/iman/publication/flexible_final")
sys.path.insert(0, FF)
_cwd = os.getcwd()
os.chdir(FF)                                    # mode_content reads ./
import make_shape_figure as msf                 # noqa: E402


def source(name, stop):
    src = open(os.path.join(FF, name)).read()
    ns = {"__file__": os.path.join(FF, name), "__name__": "src"}
    exec(src[:src.index(stop)], ns)
    return ns


POD = source("make_pod_modes_figure.py", "build(percase_rows()")
VOR = source("make_vorticity_figure.py",
             "# ------------------------------------------------------------------ canvas --")
os.chdir(_cwd)
js.apply()
msf.LW = 0.6
VOR["SINGLES"], VOR["SPLITS"] = {}, {}
D, U = js.D, js.U
RED, BLUE, INK = "#c02026", "#1f4e9c", "black"

CASES = [("UP5", 5, "fan", "no shedding"),
         ("UP25", 25, "fan", "no shedding"),
         ("UP30", 30, "cycle", "2S"),
         ("UP35", 35, "cycle", "2S"),
         ("UP50", 50, "cycle", "2S with split vortices"),
         ("UP70", 70, "cycle", "wide 2S with split vortices")]
ZERO_FREQ = {"UP5", "UP25"}
# h/D = 0.1, 0.2 at U_p* = 25 drawn with the h/D = 0.3 trace
EXTRA = [("t01d", 0.1, BLUE), ("t02d", 0.2, INK)]
ROUND = (0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0,
         1.5, 2.0, 3.0)

# layout, inches
W = js.W2
ROW_H = 0.86
MT = 0.04
HEAD, HEAD2 = 0.17, 0.30                   # one-line / two-line heading
FOOT = 0.20
T_LAB = 0.17
HIST_GAP, VORT_GAP = 0.56, 0.10
PAT_XLIM = (-0.85, 6.6)                    # room for "modes 1+2"
W_PAT = ROW_H * (PAT_XLIM[1] - PAT_XLIM[0]) / (msf.YLIM[1] - msf.YLIM[0])
W_VOR = ROW_H * (VOR["XR"] - VOR["XL"]) / (VOR["YT"] - VOR["YB"])
W_HIS = W - 0.02 - W_PAT - HIST_GAP - VORT_GAP - W_VOR - 0.02


def f_tip(tag):
    return float(np.load(os.path.join(msf.SH, f"{tag}.npz"))["f_tip"])


def fnd(tag):
    return "0" if tag in ZERO_FREQ else f"{f_tip(tag) * D / U:.3f}"


def modes_label(ax, tag):
    _, m, _ = POD["pod"](tag)
    ax.set_xlim(*PAT_XLIM)
    tip = max(ln.get_xdata()[-1] for ln in ax.get_lines())
    n = len(m)
    ax.text(tip + 0.2, 0.0, "mode 1" if n == 1 else
            "modes " + "+".join(str(i + 1) for i in range(n)),
            ha="left", va="center")
    return n


def trace(tag):
    d = np.load(os.path.join(FF, "histories", f"{tag}.npz"))
    return d["t"] * U / D, d["uy"] / D


def extend(t, y, t_end, ncyc=5):
    """Continue a settled trace to t_end (uniform dt).  A saturated limit cycle
    is repeated from its last ncyc whole cycles (phase-continuous); a trace
    with no oscillation left is held at its final value."""
    dt = t[1] - t[0]
    n_new = int(round((t_end - t[-1]) / dt))
    if n_new <= 0:
        return t, y
    tail = y[int(0.8 * len(y)):]
    m = tail.mean()
    up = np.where((y[:-1] < m) & (y[1:] >= m))[0] + 1
    up = up[up >= int(0.8 * len(y))]
    if np.ptp(tail) < 1e-2 or len(up) < ncyc + 1:      # settled, no cycle
        y_new = np.full(n_new, y[-1])
    else:
        ia, ib = up[-1 - ncyc], up[-1]
        P = ib - ia
        k = np.arange(len(y), len(y) + n_new)
        y_new = y[ia + (k - ib) % P]
    return (np.concatenate([t, t[-1] + dt * np.arange(1, n_new + 1)]),
            np.concatenate([y, y_new]))


def history(ax, tag, last):
    series = [(tag, RED)] + ([(t, c) for t, _, c in EXTRA] if tag == "UP25" else [])
    t_end = max(trace(tg)[0][-1] for tg, _ in series)
    tmax, top = 0.0, 0.0
    for tg, c in series[::-1]:                 # h/D = 0.3 drawn on top
        t, y = trace(tg)
        if len(series) > 1:                    # (e): run all to the longest
            t, y = extend(t, y, t_end)
        ax.plot(t, y, "-", lw=0.6, color=c, solid_capstyle="round", zorder=2)
        tmax, top = max(tmax, t[-1]), max(top, np.abs(y).max())
    ax.axhline(0.0, lw=0.4, color="0.6", zorder=0)
    lim = next((v for v in ROUND if v >= top * 1.12), top * 1.2)
    ax.set_ylim(-1.10 * lim, 1.10 * lim)
    ax.set_yticks([-lim, 0, lim])
    ax.set_yticklabels([js.minus(-lim), "0", f"{lim:g}"])
    ax.set_xlim(0, tmax)
    ax.set_ylabel(r"$Y_\mathrm{tip}/D$", labelpad=1)
    if last:
        ax.set_xlabel(r"$tU_\infty/D$", labelpad=1)
    ax.tick_params(top=False, right=False)
    return lim, top


def coloured_heading(ax, letter, rows):
    """Heading lines of (text, colour) runs above the frame; the panel letter
    leads the first line and the second is indented to match."""
    fig = ax.figure
    r = fig.canvas.get_renderer()

    def put(s, x, dy, c):
        t = ax.annotate(s, (0, 1), xycoords="axes fraction", xytext=(x, dy),
                        textcoords="offset points", ha="left", va="bottom",
                        color=c)
        return x + t.get_window_extent(r).width * 72.0 / fig.dpi

    n = len(rows)
    indent = put(f"{letter}  ", 0.0, 2.0 + (n - 1) * (js.PT + 1.5), INK)
    for k, runs in enumerate(rows):
        x = indent
        for s, c in runs:
            x = put(s, x, 2.0 + (n - 1 - k) * (js.PT + 1.5), c)


def main():
    heads = [HEAD2 if tag == "UP25" else HEAD for tag, *_ in CASES]
    H = MT + sum(h + ROW_H + FOOT for h in heads) + T_LAB + 0.14 + 0.07 + 0.30
    fig = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    x_pat = 0.02
    x_his = x_pat + W_PAT + HIST_GAP
    x_vor = x_his + W_HIS + VORT_GAP
    letters = iter("abcdefghijklmnopqrstuvwx")
    y = MT
    for r, (tag, up, kind, wake_lab) in enumerate(CASES):
        y += heads[r]
        ap = fig.add_axes(box(x_pat, y, W_PAT, ROW_H))
        msf.panel(ap, [tag], kind)
        for ln in ap.get_lines():
            ln.set_linewidth(0.6)
        js.letter(ap, f"({next(letters)})  $U_p^{{*}} = {up}$", dy=2)
        nm = modes_label(ap, tag)

        ah = fig.add_axes(box(x_his, y, W_HIS, ROW_H))
        lim, top = history(ah, tag, r == len(CASES) - 1)
        lt = f"({next(letters)})"
        if tag == "UP25":
            fs = [(fnd(t), c) for t, _, c in EXTRA]
            coloured_heading(ah, lt, [
                [(r"$h/D = $ ", INK), ("0.1", BLUE), (", ", INK), ("0.2", INK),
                 (", ", INK), ("0.3", RED)],
                [(r"$fD/U_\infty = $ ", INK), (fs[0][0], BLUE), (", ", INK),
                 (fs[1][0], INK), (", ", INK), ("0", RED)]])
        else:
            js.letter(ah, f"{lt}  $fD/U_\\infty = {fnd(tag)}$", dy=2)

        av = fig.add_axes(box(x_vor, y, W_VOR, ROW_H))
        VOR["wake"](av, tag)
        for im in av.images:
            im.set_rasterized(True)
        for sp in av.spines.values():
            sp.set_linewidth(0.5)
        for ln in av.get_lines():
            ln.set_linewidth(min(ln.get_linewidth(), 0.6))
        js.letter(av, f"({next(letters)})  {wake_lab}", dy=2)
        print(f"U*={up:3d}  modes {nm}  Y/D peak {top:.3g} (axis +-{lim:g})  "
              f"fD/U {fnd(tag)}")
        y += ROW_H + FOOT

    cw = 0.75 * W_VOR
    y_cb = y - FOOT + T_LAB + 0.14
    js.hbar(fig, box(x_vor + 0.5 * (W_VOR - cw), y_cb, cw, 0.07), "RdBu_r",
            VOR["WZ"], r"$\omega_z D/U_\infty$", ticks=[-2, -1, 0, 1, 2])
    js.save(fig, "fig6_flexible_cases")


if __name__ == "__main__":
    main()
