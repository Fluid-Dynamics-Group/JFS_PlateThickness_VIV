#!/usr/bin/env python3
"""Figure 4: leading global mode -- LSA / DMD / DNS -- over omega_z of POD mode 1.

  (a) St vs R(lambda), base-flow LSA, every case of
      FELiCS/.../tools/plot_mode1_frequency_vs_growthrate.py (fig9): same data,
      colours and markers; its h/D key is carried in the legend band on top.
  (b) R(lambda) vs h/D: base-flow LSA and DMD of the linearised (stabilityFoam)
      runs -- left panel of mode1_growth_and_frequency_lsa_dns_dmd (fig10).
  (c) St vs h/D: the right panel of fig10 (base-flow LSA and DMD, frequency of
      every linearly stable case set to 0, DNS) PLUS the mean-flow LSA and the
      DMD of the saturated DNS (right panel of fig_felics_onset_lsa_dmd).
  (d)-(f) omega_z of mode 1 for the thin plate, h/D = 0.3, 0.775: the very
      panels of mode1_vorticity (fig11) -- crops of the Tecplot exports made by
      tools/build_mode1_vorticity_figure.py's own crop_panel(), with its colour
      strip (legend_gradient()) and ticks as the colour bar.

Values checked 2026-10-25 against the raw data (see the report printed at the
end).  DNS St is NOT the hand-typed set of fig10 (thin 0.060, h/D = 1 0.1201,
cylinder 0.189): those disagree with every DNS record on disk.  It is D / T of
the lift, zero-crossings over >= 19 saturated cycles, of the runs the mean-flow
LSA is linearised about (/media/iman/Expansion/thickness_meanflow_sweep, and
/media/iman/data/cylinder_Re_sweep/Re150 for the bare cylinder).

Type: STIX 17 pt on a 13.22 in canvas, as Figs 1-3 -- place at width=\\textwidth.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import csv
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

TA = P("/home/iman/FELICS/FELiCS/workDir/thickness_analysis")
sys.path.insert(0, os.path.join(TA, "tools"))
sys.path.insert(0, P("/home/iman/publication/validation/fsi2"))
import plot_mode1_frequency_vs_growthrate as f9        # noqa: E402  (a)
import plot_leading_mode_vs_thickness as lm            # noqa: E402  LSA base
import plot_leading_mode_lsa_dns_dmd as f10            # noqa: E402  DMD base
import make_lsa_dmd_comparison as fl                   # noqa: E402  mean flow

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fig4_stability_pod")
PT = 17.0
FIG_W = 13.22
SHADE = (240 / 255, 239 / 255, 233 / 255)              # Fig. 2 stable band

# layout, inches
MARG_L, MARG_R, MARG_T, MARG_B = 0.84, 0.10, 0.08, 0.10
LET_H = 0.36                     # (a)(b)(c) line over the frames
TOP_H = 3.95                     # top-row frame height (legends inside)
TOP_GAP = 1.10                   # between top frames (y numbers + label)
TOP_XLAB = 0.78                  # x numbers + label under the top row
CAP_H = 0.37                     # caption line over each POD panel
POD_GAP = 0.26
POD_XLAB = 0.12
CBAR_TIT, CBAR_H, CBAR_W, CBAR_LAB = 0.40, 0.18, 6.0, 0.36

# series styles: colour = method, open = base flow, filled = mean flow
LSA_C, DMD_C, DNS_C = lm.LSA_COLOUR, f10.DMD_COLOUR, lm.DNS_COLOUR
MS_SQ, MS_TRI, MS_DNS = 6.0, 8.0, 10.0
LW = 1.5
DASH = (4, 2)
X_CYL = -0.16                    # plotting slot of the bare cylinder (as Fig. 3)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": PT,
    "axes.linewidth": 1.0,
    "axes.edgecolor": "black", "axes.labelcolor": "black",
    "text.color": "black", "xtick.color": "black", "ytick.color": "black",
    "xtick.direction": "in", "ytick.direction": "in",
})

# ------------------------------------------------------------------- data
# base-flow LSA (leading_modes_lambda.csv): (h/D, R(lambda), St)
plate, cyl_lsa = lm.read_thickness_sweep()
NEUTRAL = lm.neutral_thicknesses(plate)                # 0.226, 0.744
# DMD of the linearised runs: (h/D, R(lambda), St); bare cylinder separately
dmd = f10.read_dmd()
cyl_dmd = f10.read_dmd_cylinder()                      # (R(lambda), St)
# mean flow (Re = 151.5 DNS time mean): (h/D, St, sigma)
lsa_mean = [(h, float(s), float(g)) for h, s, g in fl.th_lsa]
dmd_mean = fl.th_dmd                                   # (h/D, St, sigma)
cyl_lsa_mean = float(fl.mf["St_mean"][fl.mf["Re"] == 150][0])
cyl_dmd_mean = float(fl.sa["St"][fl.sa["Re"] == 150][0])
# DNS: verified St = D / T(lift); steady wakes 0
DNS = [(0.0, 0.14613), (0.1, 0.14421), (0.2, 0.14196), (0.3, 0.0),
       (0.4, 0.0), (0.5, 0.0), (0.6, 0.0), (0.7, 0.0), (0.775, 0.14602),
       (1.0, 0.12834)]
DNS_CYL = 0.18531


# fig11's builder up to its layout block: GEOM, crop_panel(), legend_gradient()
_src = open(os.path.join(TA, "tools", "build_mode1_vorticity_figure.py")).read()
F11 = {}
exec(_src[:_src.index("# One text size")], F11)


# ---------------------------------------------------------------- helpers
def runs(points):
    """Split (x, y, unstable) into runs of one state."""
    out = []
    for x, y, s in points:
        if out and out[-1][0] == s:
            out[-1][1].append(x)
            out[-1][2].append(y)
        else:
            out.append((s, [x], [y]))
    return out


def face(c, filled):
    """filled = mean flow; open = base flow (white); DNS rings are see-through
    so the saturated DMD / mean-flow LSA inside them stay visible."""
    return c if filled is True else ("none" if filled is None else "white")


def line(ax, xs, ys, c, m, ms, filled, dashed=False, mew=1.3, z=3):
    kw = dict(dashes=DASH) if dashed else {}
    ax.plot(xs, ys, "-", color=c, lw=LW, marker=m, ms=ms,
            mfc=face(c, filled), mec=c, mew=mew, zorder=z, **kw)


def point(ax, x, y, c, m, ms, filled, mew=1.3, z=4):
    ax.plot([x], [y], ls="none", color=c, marker=m, ms=ms,
            mfc=face(c, filled), mec=c, mew=mew, zorder=z)


def h_axis(ax):
    ax.set_xlim(-0.24, 1.06)
    ax.set_xticks([X_CYL, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticklabels(["Cyl.", "0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9], minor=True)
    ax.set_xlabel(r"$h/D$", labelpad=2)
    ax.axvline(-0.08, color="0.45", lw=0.8, ls=(0, (1, 2)), zorder=1)
    ax.axvspan(NEUTRAL[0], NEUTRAL[1], color=SHADE, lw=0, zorder=0)


def stable_word(ax, y):
    ax.text(0.5 * sum(NEUTRAL), y, "stable", ha="center", va="center",
            fontsize=PT, transform=ax.get_xaxis_transform(), zorder=6)


def ticks(ax):
    ax.tick_params(which="both", labelsize=PT, pad=4.0, top=True, right=True)
    ax.tick_params(axis="x", which="both", pad=7.0)
    ax.tick_params(which="major", length=5.0, width=0.9)
    ax.tick_params(which="minor", length=2.5, width=0.7)


KEY = {
    "lsa_b": Line2D([], [], color=LSA_C, lw=LW, marker="s", ms=MS_SQ,
                    mfc="white", mew=1.3),
    "dmd_b": Line2D([], [], color=DMD_C, lw=LW, marker="^", ms=MS_TRI,
                    mfc="white", mew=1.3),
    "dns": Line2D([], [], color=DNS_C, lw=LW, marker="o", ms=MS_DNS,
                  mfc="white", mew=1.3),
    "lsa_m": Line2D([], [], color=LSA_C, lw=LW, marker="s", ms=MS_SQ,
                    dashes=DASH),
    "dmd_m": Line2D([], [], color=DMD_C, lw=LW, marker="^", ms=MS_TRI - 1,
                    dashes=DASH),
}
LEG = dict(loc="upper left", fontsize=PT, frameon=False, handlelength=2.0,
           handletextpad=0.35, columnspacing=0.7, labelspacing=0.22,
           borderaxespad=0.25, borderpad=0.2)


# ----------------------------------------------------------------- panels
def panel_a(ax):
    """fig9: St vs R(lambda) of the base-flow LSA, its colours and markers."""
    modes = f9.read_leading_modes()
    ax.axvline(0.0, color="0.35", ls="--", lw=1.0, zorder=1)
    S = 1.30 * f9.MARKER_SIZE                       # this canvas prints smaller
    handles = []
    for i, (case, lab) in enumerate(f9.PLATE_CASES):
        g, st = modes[case]
        m, sc = f9.PLATE_MARKERS[i % len(f9.PLATE_MARKERS)]
        ax.scatter(g, st, s=S * sc, color=f9.PLATE_COLOURS[i], marker=m,
                   edgecolor=f9.MARKER_EDGE_COLOUR, linewidth=0.7, zorder=3)
        handles.append((Line2D([], [], ls="none", marker=m,
                               ms=math.sqrt(S * sc), mfc=f9.PLATE_COLOURS[i],
                               mec=f9.MARKER_EDGE_COLOUR, mew=0.7), lab))
    g, st = modes[f9.REFERENCE_CASE[0]]
    ax.scatter(g, st, s=S * 1.9, color=f9.REFERENCE_COLOUR,
               marker=f9.REFERENCE_MARKER, edgecolor=f9.MARKER_EDGE_COLOUR,
               linewidth=0.7, zorder=4)
    handles.append((Line2D([], [], ls="none", marker=f9.REFERENCE_MARKER,
                           ms=math.sqrt(S * 1.9), mfc=f9.REFERENCE_COLOUR,
                           mec=f9.MARKER_EDGE_COLOUR, mew=0.7), "Cyl."))
    ax.margins(x=0.07)
    ax.set_ylim(0.1015, 0.177)                     # room for the key on top
    ax.xaxis.set_major_locator(MultipleLocator(0.05))
    ax.xaxis.set_minor_locator(MultipleLocator(0.025))
    ax.yaxis.set_major_locator(MultipleLocator(0.01))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.xaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.2f}".replace("-", "−")))
    ax.grid(True, color="0.88", ls=":", lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel(r"$\mathcal{R}(\lambda)$", labelpad=2)
    ax.set_ylabel(r"$St$")
    ax.legend([h for h, _ in handles], [l for _, l in handles], ncol=4,
              loc="upper left", fontsize=PT, frameon=True,
              handletextpad=0.05, columnspacing=0.45, labelspacing=0.22,
              borderaxespad=0.25, handlelength=1.0, borderpad=0.2,
              fancybox=False, framealpha=1.0, edgecolor="none")


def panel_b(ax):
    """fig10 (a): R(lambda) of base-flow LSA and linearised DMD."""
    h_axis(ax)
    ax.axhline(0.0, color="0.35", ls="--", lw=1.0, zorder=1)
    line(ax, [p[0] for p in plate], [p[1] for p in plate], LSA_C, "s", MS_SQ,
         False)
    line(ax, [p[0] for p in dmd], [p[1] for p in dmd], DMD_C, "^", MS_TRI,
         False)
    point(ax, X_CYL, cyl_lsa[1], LSA_C, "s", MS_SQ, False)
    point(ax, X_CYL, cyl_dmd[0], DMD_C, "^", MS_TRI, False)
    ax.set_ylim(-0.125, 0.28)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.2f}".replace("-", "−")))
    ax.set_ylabel(r"$\mathcal{R}(\lambda)$")
    stable_word(ax, 0.45)
    ax.legend([KEY["lsa_b"], KEY["dmd_b"]], ["LSA, base flow", "DMD, base flow"],
              **LEG)


def panel_c(ax):
    """fig10 (b) + mean-flow LSA and saturated-DMD (FELiCS figure (c))."""
    h_axis(ax)
    # base flow: the frequency of a linearly stable mode is set to 0 (fig10)
    for pts, c, m, ms in ((plate, LSA_C, "s", MS_SQ), (dmd, DMD_C, "^", MS_TRI)):
        for _, xs, ys in runs([(p[0], p[2] if p[1] > 0 else 0.0, p[1] > 0)
                               for p in pts]):
            line(ax, xs, ys, c, m, ms, False)
    # DNS: open blue circles as fig10, drawn under the filled mean-flow
    # symbols -- the saturated DMD lands on them
    for _, xs, ys in runs([(h, s, s > 0) for h, s in DNS]):
        line(ax, xs, ys, DNS_C, "o", MS_DNS, False, mew=1.3, z=3)
    # mean flow: only where the DNS sheds (a steady wake's mean IS the base flow)
    for lo, hi in ((0.0, 0.25), (0.7, 1.01)):
        p = [q for q in lsa_mean if lo <= q[0] <= hi]
        line(ax, [q[0] for q in p], [q[1] for q in p], LSA_C, "s", MS_SQ, True,
             dashed=True, z=4)
        p = [q for q in dmd_mean if lo <= q[0] <= hi]
        line(ax, [q[0] for q in p], [q[1] for q in p], DMD_C, "^", MS_TRI - 1,
             True, dashed=True, z=4)
    # bare cylinder, Re = 150
    point(ax, X_CYL, cyl_lsa[2], LSA_C, "s", MS_SQ, False)
    point(ax, X_CYL, cyl_dmd[1], DMD_C, "^", MS_TRI, False)
    point(ax, X_CYL, DNS_CYL, DNS_C, "o", MS_DNS, False, z=3)
    point(ax, X_CYL, cyl_lsa_mean, LSA_C, "s", MS_SQ, True)
    point(ax, X_CYL, cyl_dmd_mean, DMD_C, "^", MS_TRI - 1, True)
    ax.set_ylim(-0.02, 0.29)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else f"{v:.2f}"))
    ax.set_ylabel(r"$St$")
    stable_word(ax, 0.30)
    ax.legend([KEY[k] for k in ("lsa_b", "lsa_m", "dmd_b", "dmd_m", "dns")],
              ["LSA, base", "LSA, mean", "DMD, base", "DMD, mean", "DNS"],
              ncol=2, **{**LEG, "handlelength": 1.2, "handletextpad": 0.2,
                         "columnspacing": 0.3, "borderaxespad": 0.15})


def mode_panel(ax, case):
    """One fig11 panel, untouched: crop_panel() of its builder."""
    ax.imshow(np.asarray(F11["crop_panel"](case)), interpolation="lanczos",
              aspect="auto")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color(np.array(F11["FRAME"]) / 255)
        sp.set_linewidth(0.8)


# ----------------------------------------------------------------- figure
def main():
    span = FIG_W - MARG_L - MARG_R
    tw = (span - 2 * TOP_GAP) / 3
    pw = (span - 2 * POD_GAP) / 3
    ph = pw * F11["PANEL_H"] / F11["PANEL_W"]        # fig11 panel aspect
    fig_h = (MARG_T + LET_H + TOP_H + TOP_XLAB + CAP_H + ph + POD_XLAB
             + CBAR_TIT + CBAR_H + CBAR_LAB + MARG_B)
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def box(x, y_top, w, h):
        return [x / FIG_W, (fig_h - y_top - h) / fig_h, w / FIG_W, h / fig_h]

    y_top = MARG_T + LET_H
    axs = [fig.add_axes(box(MARG_L + i * (tw + TOP_GAP), y_top, tw, TOP_H))
           for i in range(3)]
    panel_a(axs[0])
    panel_b(axs[1])
    panel_c(axs[2])
    for i, ax in enumerate(axs):
        ticks(ax)
        ax.text(0.0, 1.0 + 0.06 / TOP_H, f"({'abc'[i]})", transform=ax.transAxes,
                ha="left", va="bottom", fontsize=PT)

    # mode row: the fig11 panels
    y_pod = y_top + TOP_H + TOP_XLAB + CAP_H
    mods = [("thin", "Thin plate"), ("t0.3D", "$h/D = 0.3$"),
            ("t0.775D", "$h/D = 0.775$")]
    for i, (case, lab) in enumerate(mods):
        ax = fig.add_axes(box(MARG_L + i * (pw + POD_GAP), y_pod, pw, ph))
        mode_panel(ax, case)
        ax.text(0.0, 1.0 + 0.06 / ph, f"({'def'[i]})  {lab}",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=PT)

    # fig11's colour bar: its Tecplot strip, ticks and title
    y_cb = y_pod + ph + POD_XLAB + CBAR_TIT
    cax = fig.add_axes(box(0.5 * (FIG_W + MARG_L - MARG_R) - CBAR_W / 2, y_cb,
                           CBAR_W, CBAR_H))
    strip = F11["legend_gradient"]()[::-1][None, :, :].astype(np.uint8)
    cax.imshow(strip, aspect="auto", extent=[-2, 2, 0, 1],
               interpolation="bilinear")
    cax.set_yticks([])
    cax.set_xticks([-2, -1, 0, 1, 2])
    cax.set_xticklabels([r"$-2$", r"$-1$", r"$0$", r"$1$", r"$2$"])
    cax.tick_params(axis="x", direction="out", length=5, width=0.9,
                    labelsize=PT, pad=3)
    for sp in cax.spines.values():
        sp.set_linewidth(0.8)
    cax.set_title(r"$\omega_z\ (\times 10^{-4})$", fontsize=PT, pad=5)

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white")
        print("saved:", f"{OUT}.{ext}")
    print(f"canvas {FIG_W:.2f} x {fig_h:.2f} in")

    # ------------------------------------------------------------- report
    print("\nh/D    LSA-base R  St     DMD-base R  St     LSA-mean St   "
          "DMD-mean St   DNS St")
    dm = {round(h, 3): (g, s) for h, g, s in dmd}
    lmn = {round(h, 3): s for h, s, _ in lsa_mean}
    dmn = {round(h, 3): s for h, s, _ in dmd_mean}
    dns = dict(DNS)
    for h, g, s in plate:
        if round(h, 3) not in dm:
            continue
        print(f"{h:5.3f}  {g:+.4f}  {s:.4f}   {dm[round(h,3)][0]:+.4f}  "
              f"{dm[round(h,3)][1]:.4f}   {lmn.get(round(h,3), float('nan')):.4f}"
              f"        {dmn.get(round(h,3), float('nan')):.4f}        "
              f"{dns.get(h, float('nan')):.4f}")
    print(f"cyl    {cyl_lsa[1]:+.4f}  {cyl_lsa[2]:.4f}   {cyl_dmd[0]:+.4f}  "
          f"{cyl_dmd[1]:.4f}   {cyl_lsa_mean:.4f}        {cyl_dmd_mean:.4f}"
          f"        {DNS_CYL:.4f}")


if __name__ == "__main__":
    main()
