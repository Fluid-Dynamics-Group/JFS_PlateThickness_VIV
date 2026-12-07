#!/usr/bin/env python3
"""Figure 5: on/off stability map | tip displacement and frequency vs U_p*.

  (a) fig_stability_map_onoff (pronghorn_boundary/make_stability_map_onoff.py):
      the same runs, boundary, colour scale and threshold mark.
  (b) panel (a) of fig_flexible_summary (flexible_final/make_summary_figure.py):
      Y_tip and F against U_p*, with the in-vacuo modes F_n^1..3.
  (c), (d) panels (d), (e) of that figure: C_D,rms and C_L,rms against U_p*
      for h/D = 0.3, plus the other thicknesses of the map (circles, blue ->
      red with h/D, log axis).  (d): the map's own C_L,rms (final cluster
      values, check_case.py: filtered lift, last 5 s), threshold 5e-3 dashed.
      (c): C_D,rms of the boundary runs whose local force record is settled
      (t_end >= 15 s; fig5_src/boundary_loads.py).

Nothing is re-measured here: each source script is executed up to the point
where it starts drawing, so the data (RUNS, ONSET, ... and the converged-tail
statistics M) are exactly the ones those figures plot.  Only the canvas and
the type change: STIX 17 pt on a 13.22 in canvas, as Figs 1-4 -- place at
width=\\textwidth.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import csv
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig5_stability_flex")
MAP_SRC = (P("/media/iman/Expansion/ubuntu_system/pronghorn_boundary/"
           "make_stability_map_onoff.py"))
FLEX_SRC = P("/home/iman/publication/flexible_final/make_summary_figure.py")
PT = 17.0
FIG_W = 13.22


def load(path, stop):
    """Run a builder up to `stop` (where its drawing starts); return its names."""
    src = open(path).read()
    ns = {"__file__": path, "__name__": "fig5_src"}
    exec(compile(src[:src.index(stop)], path, "exec"), ns)
    return ns


MAP = load(MAP_SRC, "fig, ax = plt.subplots(")
FLX = load(FLEX_SRC, "# --------------------------------------------------------------- figure ----")
FLX["CAP_FS"] = PT                      # its helpers read the type size from here

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": PT,
    "axes.linewidth": 1.0,
    "axes.edgecolor": "black", "axes.labelcolor": "black",
    "text.color": "black", "xtick.color": "black", "ytick.color": "black",
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})
INK = "black"
BOUND = "#FF0000"                       # stability boundary

# layout, inches
MARG_L, MARG_T, MARG_B = 0.98, 0.42, 0.86
AX_H = 3.70
MAP_W = 5.55
CB_GAP, CB_W = 0.12, 0.17
GAP = 1.95                               # colour-bar numbers + label | Y_tip
FLX_W = 3.05
ROW_GAP = 1.20                           # x numbers + label of row 1 + letters
LOW_H = 3.00                             # row-2 frame height
LOW_W = 4.60
FIG_H = MARG_T + AX_H + ROW_GAP + LOW_H + MARG_B
S_DOT = 95                               # map marker area (pt^2)


def box(x, w, y_top=MARG_T, h=AX_H):
    return [x / FIG_W, (FIG_H - y_top - h) / FIG_H, w / FIG_W, h / FIG_H]


def letter(ax, s, h=AX_H):
    ax.text(0.0, 1.0 + 0.06 / h, s, transform=ax.transAxes, ha="left",
            va="bottom", fontsize=PT)


def ticks(ax):
    ax.tick_params(which="both", labelsize=PT)
    ax.tick_params(which="major", length=5.0, width=0.9, pad=5.0)
    ax.tick_params(which="minor", length=2.5, width=0.7)


# ------------------------------------------------------------------ (a) map
def panel_map(ax, cax):
    m = MAP
    cmap, norm = m["CMAP"], m["NORM"]
    bl = dict(color=BOUND, lw=2.0, solid_capstyle="butt", zorder=2)
    dl = dict(color=BOUND, lw=1.6, ls=(0, (1, 1.8)), zorder=2)
    hb, ub, okb = map(np.array, zip(*m["ONSET"]))
    H_LO, H_HI = m["H_LO"], m["H_HI"]
    ax.plot([-4, 25], [H_LO, H_LO], **bl)
    ax.plot([25, ub[0]], [H_LO, H_LO], **dl)
    ax.plot([-4, ub[-1]], [H_HI, H_HI], **bl)
    for i in range(len(hb) - 1):
        ax.plot(ub[i:i + 2], hb[i:i + 2],
                **(bl if okb[i] and okb[i + 1] else dl))
    ax.fill_betweenx(hb, -4, ub, color="0.93", lw=0, zorder=0)

    for x, y, t in ((9.0, 0.40, "stable"), (70, 0.60, "unstable"),
                    (60, 0.11, "unstable")):
        ax.text(x, y, t, ha="center", va="center", fontsize=PT, style="italic")

    u, h, c = map(np.array, zip(*m["RUNS"]))
    sc = ax.scatter(u, h, c=c, cmap=cmap, norm=norm, s=S_DOT, edgecolors=INK,
                    linewidths=0.7, zorder=4)
    un, hn = zip(*m["NO_CL_UNSTABLE"])
    ax.scatter(un, hn, c=[norm.vmax] * len(un), cmap=cmap, norm=norm, s=S_DOT,
               edgecolors=INK, linewidths=0.7, zorder=4)
    for uo, ho, co, *_ in m["OPEN"]:
        ax.scatter([uo], [ho], c=[co], cmap=cmap, norm=norm, s=S_DOT,
                   edgecolors=INK, linewidths=0.7, zorder=4)
        ax.scatter([uo], [ho], s=2.9 * S_DOT, facecolors="none",
                   edgecolors=INK, linewidths=0.8, linestyles=(0, (2, 1.5)),
                   zorder=4)
        # (the dashed ring is explained in the caption)

    ax.set_xlim(-4, 105)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
    ax.set_xticklabels(["rigid"] + [str(v) for v in range(10, 101, 10)])
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.1f}"))
    ax.minorticks_on()
    ticks(ax)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.set_xlabel(r"$U_p^{*}$", labelpad=2)
    ax.set_ylabel(r"$h/D$")

    cb = plt.colorbar(sc, cax=cax)
    cb.set_label(r"$C_{L,\mathrm{rms}}$", fontsize=PT, labelpad=4)
    cb.outline.set_linewidth(0.8)
    cb.ax.tick_params(which="both", direction="in", width=0.7, labelsize=PT)
    cb.ax.axhline(m["THRESHOLD"], color=INK, lw=1.0)


# ------------------------------------------------------- (b) flexible plate
def panel_flex(ax):
    f = FLX
    CAT2, M = f["CAT2"], f["M"]
    f["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$", fontsize=PT, labelpad=2)
    f["yscale"](ax, *(-0.4, 1.6, 0.4))
    f["ylabel"](ax, r"$Y_{\mathrm{tip}}$", fontsize=PT, labelpad=4,
                color=f["MARK"], tickcolor=f["MARK"], numcolor=f["NUM_MARK"])
    f["points"](ax, [u for _, u in CAT2], [M[t]["Ay_max"] for t, _ in CAT2])
    tw = f["freq_axis"](ax)
    f["natural_frequencies"](tw)
    sh = [(u, M[t]["F_shed"]) for t, u in CAT2 if M[t]["sheds"]]
    f["points"](tw, [p[0] for p in sh], [p[1] for p in sh], color=f["FREQ"])
    for a in (ax, tw):
        a.tick_params(which="both", labelsize=PT)
        a.tick_params(which="major", length=5.0, width=0.9, pad=5.0)
        a.tick_params(which="minor", length=2.5, width=0.7)
    ax.tick_params(axis="x", top=False, which="both")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.1f}".replace("-", "−")))
    tw.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.2f}"))
    return [(u, M[t]["Ay_max"], M[t]["F_shed"] if M[t]["sheds"] else None)
            for t, u in CAT2]


# thicknesses in (c), (d): circles, coloured blue (thin) -> red (thick) on the
# map's own blue-red scale
THICK = (0.3, 0.5, 0.6, 0.7, 0.775)
LEG_PT = PT                       # legends and in-panel words: same 17 pt as Figs 1-4


def h_colour(h):
    """Evenly spaced along the blue-red scale, thinnest blue, thickest red."""
    return MAP["CMAP"](THICK.index(h) / (len(THICK) - 1))


def rows_cl():
    """Map runs per thickness, flexible only: {h/D: [(U_p*, C_L,rms)]}."""
    out = {}
    for u, h, c in MAP["RUNS"]:
        if u > 0:
            out.setdefault(round(h, 3), []).append((u, c))
    return {h: sorted(v) for h, v in out.items()}


def rows_cd():
    """C_D,rms of exactly the runs whose C_L,rms is in (d): the cluster force
    records (fig5_src/boundary_loads.py, same definition as the summary; its
    C_L,rms reproduces the map's to 0.4 %)."""
    want = {(h, u) for h, v in rows_cl().items() for u, _ in v}
    out = {}
    with open(os.path.join(HERE, "fig5_src", "data", "boundary_loads.csv")) as fh:
        for r in csv.DictReader(fh):
            if (round(float(r["hD"]), 3), float(r["Up"])) in want:
                out.setdefault(round(float(r["hD"]), 3), []).append(
                    (float(r["Up"]), float(r["CD_rms"])))
    return {h: sorted(v) for h, v in out.items()}


def panel_rms(ax, key):
    """C_D,rms or C_L,rms against U_p*: h/D = 0.3 (summary) + other rows."""
    f = FLX
    CAT2, M = f["CAT2"], f["M"]
    f["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$", fontsize=PT, labelpad=2)
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 2e2)                   # top decade holds the key
    ax.set_ylabel({"CD_rms": r"$C_{D,\mathrm{rms}}$",
                   "CL_rms": r"$C_{L,\mathrm{rms}}$"}[key], fontsize=PT,
                  labelpad=4)
    if key == "CL_rms":
        ax.axhline(MAP["THRESHOLD"], color="0.45", lw=1.0, ls=(0, (5, 3)),
                   zorder=1)
        ax.text(125.0, MAP["THRESHOLD"] * 1.25, "stability", ha="right",
                va="bottom", fontsize=LEG_PT, color="0.35")
    rows = rows_cl() if key == "CL_rms" else rows_cd()
    rows[0.3] = [(u, M[t][key]) for t, u in CAT2 if np.isfinite(M[t][key])]
    hs = []
    for h in THICK:
        if h not in rows:
            continue
        pts = rows[h]
        hs.append(ax.plot([q[0] for q in pts], [q[1] for q in pts], "-o",
                          color=h_colour(h), lw=1.2, ms=7, mec=INK, mew=0.5,
                          zorder=5 if h == 0.3 else 4,
                          label=(r"$h/D = 0.3$" if h == 0.3 else f"${h:g}$"))[0])
    ticks(ax)
    ax.tick_params(axis="x", top=False, which="both")
    ax.legend(handles=hs, loc="upper left", fontsize=LEG_PT, frameon=False,
              handlelength=0.9, handletextpad=0.2, borderaxespad=0.2,
              borderpad=0.1, ncol=len(hs), columnspacing=0.35)
    return {h: rows[h] for h in THICK if h in rows}


def panel_load(ax, key):
    """Row 2 of fig_flexible_summary: a load against U_p*, its own limits."""
    f = FLX
    CAT2, M = f["CAT2"], f["M"]
    f["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$", fontsize=PT, labelpad=2)
    lo, hi, step = {"CD_rms": (-0.25, 1.5, 0.25),
                    "CL_rms": (-1.0, 4.0, 1.0)}[key]
    f["yscale"](ax, lo, hi, step)
    f["ylabel"](ax, {"CD_rms": r"$C_{D,\mathrm{rms}}$",
                     "CL_rms": r"$C_{L,\mathrm{rms}}$"}[key],
                fontsize=PT, labelpad=4)
    have = [(u, M[t][key]) for t, u in CAT2 if np.isfinite(M[t][key])]
    f["points"](ax, [q[0] for q in have], [q[1] for q in have],
                color=f["LOAD"])
    ticks(ax)
    ax.tick_params(axis="x", top=False, which="both")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else
        (f"{v:.2f}" if step < 1 else f"{v:.0f}").replace("-", "−")))
    return have


def main():
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax_m = fig.add_axes(box(MARG_L, MAP_W))
    cax = fig.add_axes(box(MARG_L + MAP_W + CB_GAP, CB_W))
    panel_map(ax_m, cax)
    letter(ax_m, "(a)")
    x_f = MARG_L + MAP_W + CB_GAP + CB_W + GAP
    ax_f = fig.add_axes(box(x_f, FLX_W))
    rows = panel_flex(ax_f)
    letter(ax_f, "(b)")
    # row 2: left frame under the map's, right frame ending under (b)'s
    y2 = MARG_T + AX_H + ROW_GAP
    loads = {}
    for i, (key, x) in enumerate((("CD_rms", MARG_L),
                                  ("CL_rms", x_f + FLX_W - LOW_W))):
        ax = fig.add_axes(box(x, LOW_W, y2, LOW_H))
        loads[key] = panel_rms(ax, key)
        letter(ax, f"({'cd'[i]})", LOW_H)
    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white")
        print("saved:", f"{OUT}.{ext}")
    print(f"canvas {FIG_W:.2f} x {FIG_H:.2f} in, right edge of (b) frame "
          f"{x_f + FLX_W:.2f} in")
    print("\n(b)  U_p*   Y_tip    F")
    for u, y, F in rows:
        print(f"     {u:4g}  {y:7.4f}  {'--' if F is None else f'{F:.4f}'}")
    for k, lab in (("CD_rms", "(c)"), ("CL_rms", "(d)")):
        for h, v in loads[k].items():
            print(f"{lab} {k} h/D {h:g}: " +
                  ", ".join(f"{u:g}:{c:.3g}" for u, c in v))


if __name__ == "__main__":
    main()
