#!/usr/bin/env python3
# NOTE (2026-12-03): this later version adds the five L/D = 5 runs of batch 6 (h/D, U_p*) = (0.20, 30), (0.35, 40), (0.45, 40), (0.50, 40), (0.60, 30). The figure in the paper is made by make_fig5.py.
"""Fig. 5 (draft fig5_stability_flex), revised for JFS.

Same sources, executed up to their drawing code exactly as the draft script
did, so (a) is the NEWEST map (pronghorn_boundary/make_stability_map_onoff.py,
2026-10-30) and (b) is the h/D = 0.3 summary.  Changes asked for:
  * (a) the newest map; no black threshold tick on the colour bar;
  * (b) non-dimensional labels: A_y/D (tip amplitude), fD/U_inf;
  * (c)-(e) curves coloured by h/D on rainbow, as in Figs 3 and 4 (the
    draft's blue-red scale cannot separate the eight thicknesses of (e));
  * (c), (d) h/D = 0.2 added, 0.775 removed.  (d): the map's own C_L,rms;
    (c): C_D,rms where a force record exists -- for h/D = 0.2 only the
    U_p* = 25 run (revised_reynolds/0.2D_rampU, same definition as
    fig5_src/boundary_loads.py; its C_L,rms 0.041 equals the map's);
  * (e) new: tip amplitude A_y/D against U_p* for every thickness except
    h/D = 0.3 (which is (b)).  A_y/D is the half peak-to-peak tip excursion
    at the end of each record (pronghorn_boundary/regime_table, A), and for
    h/D = 0.1, 0.2 at U_p* = 25 from the converged tail of
    flexible_final/shapes/t0{1,2}d.npz.  Open symbols: still growing when the
    record ends (regime_table "growing"), so a lower bound.  Runs without a
    tip record (0.35/30-35, 0.45/30, 0.55/20-25, 0.775) cannot be drawn.
"""
import csv
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import jfs_style as js

DRAFT = "/home/iman/publication/first_draft_figures_oct24"
MAP_SRC = ("/media/iman/Expansion/ubuntu_system/pronghorn_boundary/"
           "make_stability_map_onoff.py")
FLEX_SRC = "/home/iman/publication/flexible_final/make_summary_figure.py"
REGIME = ("/media/iman/Expansion/ubuntu_system/pronghorn_boundary/"
          "regime_table/regime_table.csv")
SHAPES = "/home/iman/publication/flexible_final/shapes"
CD_EXTRA = {(0.2, 25.0): 0.0027354868500213607}     # 0.2D_rampU, see docstring


def load(path, stop):
    src = open(path).read()
    ns = {"__file__": path, "__name__": "fig5_src"}
    exec(compile(src[:src.index(stop)], path, "exec"), ns)
    return ns


MAP = load(MAP_SRC, "fig, ax = plt.subplots(")
# 2026-11-09: (a) also shows the L/D = 5 map, drawn exactly like the L/D = 3.5
# one.  Runs + verdicts (LD5) and boundary (ONSET5) from the L/D = 5 map script,
# run up to where it starts drawing its own squares (its figure is closed,
# never saved); colour = last-1 s C_L,rms of each run (stability.txt), the value
# the verdicts are called on -- as in make_stability_map_compare.py.
LD_DIR = "/media/iman/Expansion/ubuntu_system/pronghorn_boundary_LD"
# 2026-11-19: verdicts/boundary from the CURRENT builder (local; the HDD copy is
# the 11-08 version -- HDD full).  Only final runs are drawn (batch 6 running).
LD5 = load("/home/iman/pronghorn_boundary_LD_build/map/make_stability_map_LD5.py",
           "STABLE_C, UNSTABLE_C =")
# batch 5: records not pulled to the (full) HDD -> last-1 s C_L,rms from the
# 2026-11-16 check.sh (t = 20.00 s), as entered in the builder
CL5_CHECK = {(27.5, 0.20): 4.76e-4, (35, 0.35): 4.23e-4, (35, 0.45): 2.71e-4,
             (35, 0.50): 2.69e-4, (25, 0.55): 9.77e-3, (25, 0.60): 1.37e-3,
             (20, 0.70): 1.71e-3,
             # batch 6, 2026-11-24 check.sh (DONE t 20 s, not pulled yet)
             (30, 0.20): 2.61e-4, (40, 0.35): 1.79e-1, (40, 0.45): 6.91e-3,
             (40, 0.50): 1.95e-3, (30, 0.60): 3.18e-3}
plt.close("all")


def cl_ld5(u, h):
    """Last-1 s C_L,rms of an L/D = 5 run; rigid: steady (1e-7), h/D 0.9 sheds."""
    import re
    if u == 0:
        return 2.0e-2 if h > 0.8 else 1e-7
    if (u, round(h, 3)) in CL5_CHECK:
        return CL5_CHECK[(u, round(h, 3))]
    hs = f"{h:.3f}".rstrip("0").replace("0.", "0p")
    hs = hs if len(hs) > 3 else hs + "0"
    up = f"{u:g}".replace(".", "p")
    txt = open(f"{LD_DIR}/cluster_results/h{hs}_UP{up}_LD5/stability.txt").read()
    return float(re.search(r"\[1 s:\s*([-+0-9.eE]+)\]", txt).group(1))


def ld5_runs():
    out = []
    for u, h, st, final in LD5["LD5"]:
        if st not in ("S", "U") or not final:
            continue
        c = cl_ld5(u, h)
        assert (c < MAP["THRESHOLD"]) == (st == "S"), (u, h, c, st)
        out.append((u, h, c))
    return out
FLX = load(FLEX_SRC, "# --------------------------------------------------------------- figure ----")
FLX.update(CAP_FS=js.PT, LW=js.LW, MS=js.MS)
js.apply()
INK, BOUND = "black", "#FF0000"

THICK_CD = (0.2, 0.3, 0.5, 0.6, 0.7)


# every thickness drawn in (c)-(e), spaced evenly along the rainbow so that
# neighbours (0.4 / 0.45 / 0.5) stay distinguishable; same h/D, same colour
# in all three panels
H_ALL = (0.1, 0.2, 0.25, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7)


def h_colour(h):
    """h/D on rainbow, evenly spaced over the cases of (c)-(e)."""
    i = int(np.argmin(np.abs(np.asarray(H_ALL) - h)))
    return js.HD_CMAP(i / (len(H_ALL) - 1))


def ticks(ax):
    ax.tick_params(which="major", length=3.0, width=0.5)
    ax.tick_params(which="minor", length=1.6, width=0.4)


# ------------------------------------------------------------------ (a) map
def panel_map(ax, cax=None, ld5=False):
    """One stability map; L/D = 3.5 (ld5=False) or L/D = 5, same style."""
    m = MAP
    cmap, norm = m["CMAP"], m["NORM"]
    bl = dict(color=BOUND, lw=1.0, solid_capstyle="butt", zorder=2)
    dl = dict(color=BOUND, lw=0.9, ls=(0, (1, 1.5)), zorder=2)
    if ld5:
        hb, ub, okb = map(np.array, zip(*LD5["ONSET5"]))
        H_LO, H_HI = LD5["H5_LO"], LD5["H5_HI"]
        ax.plot([-4, ub[0]], [H_LO, H_LO], **dl)      # h/D = 0 not run at L/D = 5
    else:
        hb, ub, okb = map(np.array, zip(*m["ONSET"]))
        H_LO, H_HI = m["H_LO"], m["H_HI"]
        ax.plot([-4, 25], [H_LO, H_LO], **bl)
        ax.plot([25, ub[0]], [H_LO, H_LO], **dl)
    ax.plot([-4, ub[-1]], [H_HI, H_HI], **bl)
    for i in range(len(hb) - 1):
        ax.plot(ub[i:i + 2], hb[i:i + 2], **(bl if okb[i] and okb[i + 1] else dl))
    ax.fill_betweenx(hb, -4, ub, color="0.93", lw=0, zorder=0)
    for x, y, t in ((13.0, 0.45, "stable"), (72, 0.60, "unstable"),
                    (65, 0.11, "unstable")):
        ax.text(x, y, t, ha="center", va="center", style="italic")
    ax.text(0.94, 0.97, r"$L/D = 5$" if ld5 else r"$L/D = 3.5$",
            transform=ax.transAxes, ha="right", va="top")
    S = 22
    u, h, c = map(np.array, zip(*(ld5_runs() if ld5 else m["RUNS"])))
    sc = ax.scatter(u, h, c=c, cmap=cmap, norm=norm, s=S, edgecolors=INK,
                    linewidths=0.4, zorder=4)
    if not ld5 and m.get("NO_CL_UNSTABLE"):
        un, hn = zip(*m["NO_CL_UNSTABLE"])
        ax.scatter(un, hn, c=[norm.vmax] * len(un), cmap=cmap, norm=norm, s=S,
                   edgecolors=INK, linewidths=0.4, zorder=4)
    for uo, ho, co, *_ in ([] if ld5 else m.get("OPEN", [])):
        ax.scatter([uo], [ho], s=2.9 * S, facecolors="none", edgecolors=INK,
                   linewidths=0.5, linestyles=(0, (2, 1.5)), zorder=4)
    ax.set_xlim(-4, 105)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
    # half-width maps: every other U_p* tick labelled
    ax.set_xticklabels(["rigid"] + [str(v) if v % 20 == 0 else ""
                                    for v in range(10, 101, 10)])
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.1f}"))
    ax.minorticks_on()
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ticks(ax)
    ax.set_xlabel(r"$U_p^{*}$")
    if ld5:
        ax.tick_params(axis="y", labelleft=False)
    else:
        ax.set_ylabel(r"$h/D$")
    if cax is None:
        return
    cb = plt.colorbar(sc, cax=cax)
    cb.set_label(r"$C_{L,\mathrm{rms}}$", labelpad=2)
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(which="both", direction="in", width=0.4, length=2)
    # (the threshold tick of the draft is removed on request)


# ------------------------------------------------------- (b) h/D = 0.3 plate
def panel_flex(ax):
    f = FLX
    CAT2, M = f["CAT2"], f["M"]
    f["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$")
    f["yscale"](ax, -0.4, 1.6, 0.4)
    f["ylabel"](ax, r"$A_y/D$", fontsize=js.PT, labelpad=2,
                color=f["MARK"], tickcolor=f["MARK"], numcolor=f["NUM_MARK"])
    f["points"](ax, [u for _, u in CAT2], [M[t]["Ay_max"] for t, _ in CAT2])
    tw = f["freq_axis"](ax)
    f["natural_frequencies"](tw)
    sh = [(u, M[t]["F_shed"]) for t, u in CAT2 if M[t]["sheds"]]
    f["points"](tw, [p[0] for p in sh], [p[1] for p in sh], color=f["FREQ"])
    tw.set_ylabel(r"$fD/U_\infty$", color=f["FREQ"], labelpad=2)
    for a in (ax, tw):
        a.tick_params(which="both", labelsize=js.PT, pad=2)
        ticks(a)
        for ln in a.get_lines():
            ln.set_linewidth(min(ln.get_linewidth(), js.LW))
        for t in a.texts:
            t.set_fontsize(js.PT)
    ax.tick_params(axis="x", top=False, which="both")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else js.minus(round(v, 1), "{:.1f}")))
    tw.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.2f}"))


# ------------------------------------------------------------- (c), (d)
def rows_cl():
    out = {}
    for u, h, c in MAP["RUNS"]:
        if u > 0:
            out.setdefault(round(h, 3), []).append((u, c))
    return {h: sorted(v) for h, v in out.items()}


def rows_cd():
    want = {(h, u) for h, v in rows_cl().items() for u, _ in v}
    out = {}
    with open(f"{DRAFT}/fig5_src/data/boundary_loads.csv") as fh:
        for r in csv.DictReader(fh):
            k = (round(float(r["hD"]), 3), float(r["Up"]))
            if k in want and np.isfinite(float(r["CD_rms"])):
                out.setdefault(k[0], []).append((k[1], float(r["CD_rms"])))
    for (h, u), v in CD_EXTRA.items():
        out.setdefault(h, []).append((u, v))
    return {h: sorted(v) for h, v in out.items()}


def panel_rms(ax, key):
    f = FLX
    CAT2, M = f["CAT2"], f["M"]
    f["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$")
    ax.set_yscale("log")
    ax.set_ylim(1e-5, 2e2)
    ax.set_ylabel({"CD_rms": r"$C_{D,\mathrm{rms}}$",
                   "CL_rms": r"$C_{L,\mathrm{rms}}$"}[key], labelpad=2)
    if key == "CL_rms":
        ax.axhline(MAP["THRESHOLD"], color="0.45", lw=0.6, ls=(0, (5, 3)),
                   zorder=1)
        ax.text(125.0, MAP["THRESHOLD"] * 1.3, "stability", ha="right",
                va="bottom", color="0.35")
    rows = rows_cl() if key == "CL_rms" else rows_cd()
    rows[0.3] = [(u, M[t][key]) for t, u in CAT2 if np.isfinite(M[t][key])]
    hs = []
    for h in THICK_CD:
        if h not in rows:
            continue
        pts = rows[h]
        hs.append(ax.plot([q[0] for q in pts], [q[1] for q in pts], "-o",
                          color=h_colour(h), lw=js.LW, ms=js.MS - 0.5,
                          mec=INK, mew=0.3, zorder=5 if h == 0.3 else 4,
                          label=(r"$h/D = 0.2$" if h == 0.2 else f"${h:g}$"))[0])
    ticks(ax)
    ax.tick_params(axis="x", top=False, which="both")
    ax.legend(handles=hs, loc="upper left", ncol=len(hs), handlelength=0.9,
              handletextpad=0.2, columnspacing=0.35, borderaxespad=0.2)


# ---------------------------------------------------------------- (e)
def amplitudes():
    """{h/D: [(U_p*, A_y/D, growing)]}, h/D = 0.3 left out."""
    out = {}
    for r in csv.DictReader(open(REGIME)):
        if not r["A"] or abs(float(r["h"]) - 0.3) < 1e-9:
            continue
        out.setdefault(round(float(r["h"]), 3), []).append(
            (float(r["u"]), float(r["A"]), r["reg"].startswith("growing")))
    for tag, h in (("t01d", 0.1), ("t02d", 0.2)):
        s = np.load(f"{SHAPES}/{tag}.npz")
        t, y = s["t_tip"], s["uy_tip"]
        k = t >= t[-1] - 5 * float(s["period"])
        out.setdefault(h, []).append((float(s["up"]),
                                      0.5 * np.ptp(y[k]) / js.D, False))
    return {h: sorted(v) for h, v in sorted(out.items())}


def panel_amp(ax):
    FLX["up_axis"](ax)
    ax.set_xlabel(r"$U_p^{*}$")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 3e1)
    ax.set_ylabel(r"$A_y/D$", labelpad=2)
    hs = []
    for h, pts in amplitudes().items():
        c = h_colour(h)
        u = [p[0] for p in pts]
        a = [p[1] for p in pts]
        ax.plot(u, a, "-", color=c, lw=js.LW, zorder=3)
        for uu, aa, g in pts:
            ax.plot(uu, aa, "o", ms=js.MS - 0.5, mec=c if g else INK, mew=0.6 if g else 0.3,
                    mfc="white" if g else c, zorder=4)
        hs.append(Line2D([], [], color=c, lw=js.LW, marker="o", ms=js.MS - 0.5,
                         mfc=c, mec=INK, mew=0.3,
                         label=(r"$h/D = %g$" % h) if not hs else f"${h:g}$"))
    hs.append(Line2D([], [], ls="none", marker="o", ms=js.MS - 0.5, mfc="white",
                     mec="0.3", mew=0.6, label="growing"))
    ticks(ax)
    ax.tick_params(axis="x", top=False, which="both")
    ax.legend(handles=hs, loc="upper left", ncol=3, handlelength=0.9,
              handletextpad=0.2, columnspacing=0.35, borderaxespad=0.2,
              labelspacing=0.15)


def main():
    W = js.W2
    ML, T = 0.42, 0.16
    AX_H = 2.05
    MAP_W = 3.30
    CB_GAP, CB_W = 0.06, 0.08
    FLX_X = ML + MAP_W + CB_GAP + CB_W + 0.95
    FLX_W = W - FLX_X - 0.45
    ROW = 0.62
    LOW_H = 1.55
    G2 = 0.50
    LOW_W = (W - ML - 0.06 - 2 * G2) / 3
    H = T + AX_H + ROW + LOW_H + 0.36
    fig = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    # (a): L/D = 3.5 | L/D = 5, sharing the map slot and colour bar
    MG = 0.22
    MW = (MAP_W - MG) / 2
    am = fig.add_axes(box(ML, T, MW, AX_H))
    am5 = fig.add_axes(box(ML + MW + MG, T, MW, AX_H))
    cax = fig.add_axes(box(ML + MAP_W + CB_GAP, T, CB_W, AX_H))
    panel_map(am5, ld5=True)
    panel_map(am, cax)
    js.letter(am, "(a)", dy=2)
    af = fig.add_axes(box(FLX_X, T, FLX_W, AX_H))
    panel_flex(af)
    js.letter(af, "(b)", dy=2)
    y2 = T + AX_H + ROW
    axs = [fig.add_axes(box(ML + i * (LOW_W + G2), y2, LOW_W, LOW_H))
           for i in range(3)]
    panel_rms(axs[0], "CD_rms")
    panel_rms(axs[1], "CL_rms")
    panel_amp(axs[2])
    for i, ax in enumerate(axs):
        js.letter(ax, f"({'cde'[i]})", dy=2)
    js.save(fig, "fig5_stability_flex")
    for h, v in amplitudes().items():
        print(f"(e) h/D {h:g}: " + ", ".join(f"{u:g}:{a:.3g}{'+' if g else ''}"
                                            for u, a, g in v))


if __name__ == "__main__":
    main()
