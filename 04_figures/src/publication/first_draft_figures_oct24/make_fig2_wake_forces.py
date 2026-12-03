#!/usr/bin/env python3
"""Figure 2: 3 x 3 vorticity grid (unstable | stable | unstable) over the
three force-coefficient panels.

  column 1 (unstable): bare cylinder, h/D = 0.1, 0.2
  column 2 (stable)  : h/D = 0.3, 0.5, 0.6
  column 3 (unstable): h/D = 0.7, 0.775, 1          (layout chosen by the user)
  bottom row         : mean C_D, C_D,rms, C_L,rms vs h/D

Reused, not copied:
  * wake panels -- measure / wake_panel / body_outline from
    ../vorticity_final/new_versions/make_vorticity_grid_v2.py: every ParaView
    export is resampled onto one common (x/D, y/D) frame from its own measured
    cylinder, and all are cut to the shortest export's streamwise extent.
  * force row -- DATA, CYL and the frame/series/bounds/connect helpers of
    ../results_section/plot_force_coefficient_comparison.py (same data, limits,
    ticks, shaded band and markers as the twocol_v2 figure).

Type: STIXGeneral at 17 pt on a 13.22 in wide canvas, i.e. ~8.4 pt printed at
\\textwidth = 6.5 in (main.tex: 11pt article, 1 in margins).  Place it at
width=\\textwidth.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

sys.path.insert(0, "/home/iman/publication/vorticity_final/new_versions")
sys.path.insert(0, "/home/iman/publication/results_section")
import make_vorticity_grid_v2 as mv                     # noqa: E402
import plot_force_coefficient_comparison as fc         # noqa: E402

OUT = "/home/iman/publication/first_draft_figures_oct24/fig2_wake_grid_forces"
PT = 17.0                       # all text: prints at ~8.4 pt at \textwidth (6.5 in)
FIG_W = 13.22                   # Fig. 1 canvas width, inches

COLUMNS = [                     # (header, [(export, h/D or None, caption)])
    ("Unstable", [("RE_150.jpeg", None, "Bare cylinder"),
                  ("RE_150_0.1D.jpeg", 0.1, r"$h/D = 0.1$"),
                  ("RE_150_0.2D.jpeg", 0.2, r"$h/D = 0.2$")]),
    ("Stable", [("RE_150_0.3D.jpeg", 0.3, r"$h/D = 0.3$"),
                ("RE_150_0.5D.jpeg", 0.5, r"$h/D = 0.5$"),
                ("RE_150_0.6D.jpeg", 0.6, r"$h/D = 0.6$")]),
    ("Unstable", [("RE_150_0.7D.jpeg", 0.7, r"$h/D = 0.7$"),
                  ("RE_150_0.775D.jpeg", 0.775, r"$h/D = 0.775$"),
                  ("RE_150_D.jpeg", 1.0, r"$h/D = 1$")]),
]

# layout, inches
MARG_L, MARG_R = 1.10, 0.12     # left margin holds the force row's y label
MARG_T, MARG_B = 0.06, 0.70     # bottom holds the force row's x numbers + label
WGAP = 0.26                     # between wake columns
HEAD_H = 0.38                   # column header line
CAP_H = 0.37                    # caption line above each wake panel
WAKE_XLAB = 0.70                # x numbers + x/D under the wake grid
FORCE_TOP = 0.56                # panel letters above the force row
FORCE_H = 1.90                  # force panel frame height
FORCE_WGAP = 1.20               # between force panels (y numbers + y label)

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


def letter(i):
    return f"({chr(ord('a') + i)})"


def colour_key(ax):
    """+/-10 omega_z bar with a white backing, top-right of a wake panel
    (same construction as colour_key() in make_vorticity_grid_v2.py)."""
    fig = ax.figure
    bar = ax.inset_axes([0.70, 0.74, 0.285, 0.07], zorder=6)
    bar.imshow(np.linspace(-1, 1, 512).reshape(1, -1), aspect="auto",
               cmap="RdBu_r", extent=[0, 1, 0, 1])
    bar.set_xticks([])
    bar.set_yticks([])
    for sp in bar.spines.values():
        sp.set_color("0.35")
        sp.set_linewidth(0.7)
    bar.plot([0.5, 0.5], [0, 1], color="0.35", lw=0.7, zorder=3)
    texts = [bar.annotate(t, xy=(f, 0.0), xycoords="axes fraction",
                          xytext=(0, -2.5), textcoords="offset points",
                          ha=ha, va="top", fontsize=PT, zorder=7,
                          annotation_clip=False)
             for f, t, ha in ((0.0, r"$-10$", "left"), (0.5, r"$0$", "center"),
                              (1.0, r"$+10$", "right"))]
    texts.append(bar.annotate(r"$\omega_z$", xy=(0.0, 0.5),
                              xycoords="axes fraction", xytext=(-5, 0),
                              textcoords="offset points", ha="right",
                              va="center", fontsize=PT, zorder=7,
                              annotation_clip=False))
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = [bar.get_window_extent(r)] + [t.get_window_extent(r) for t in texts]
    pad = 3.0 * fig.dpi / 72.0
    x0 = min(b.x0 for b in boxes) - pad
    x1 = max(b.x1 for b in boxes) + pad
    y0 = min(b.y0 for b in boxes) - pad
    y1 = max(b.y1 for b in boxes) + pad
    (ax0, ay0), (ax1, ay1) = ax.transAxes.inverted().transform([(x0, y0),
                                                                 (x1, y1)])
    ax.add_patch(Rectangle((ax0, ay0), ax1 - ax0, ay1 - ay0,
                           transform=ax.transAxes, fc="white", ec="0.75",
                           lw=0.6, alpha=0.90, zorder=5))


def force_row(fig, axs):
    """The three force panels of twocol_v2, same data / limits / ticks."""
    fc.COMPOSITE = True                 # only "stable" written in the band
    fc.LAB_FS = fc.TICK_FS = PT
    fc.MS_SERIES, fc.MS_CYL, fc.MS_BOUND = 6.0, 7.5, 6.0
    _regimes = fc.label_regimes
    fc.label_regimes = lambda ax: _regimes(ax, y=0.90, fs=PT)

    tD = np.array([r[0] for r in fc.DATA])
    cd = np.array([r[1] for r in fc.DATA])
    cd_rms = np.array([r[2] for r in fc.DATA])
    cl_rms = np.array([r[3] for r in fc.DATA])
    steady = np.array([r[4] for r in fc.DATA])

    ax = axs[0]
    fc.frame(ax, None, r"$\overline{C_D}$", band=True)
    ax.set_ylim(0.0, 1.6)
    ax.set_yticks(np.arange(0, 1.61, 0.2))
    fc.series(ax, tD, cd, fc.CYL["Cd"], steady=steady)

    ax = axs[1]
    fc.frame(ax, None, r"$C_{D,\,\mathrm{rms}}$")
    ax.set_yscale("log")
    ax.set_ylim(fc.CD_RMS_BOTTOM, 1e0)
    ax.set_yticks(np.logspace(-7, 0, 8))
    ax.yaxis.set_minor_locator(fc.LogLocator(
        base=10.0, subs=tuple(np.arange(2, 10) * 0.1), numticks=100))
    y_b = np.where(steady, fc.CD_RMS_FLOOR, cd_rms)
    fc.connect(ax, tD, y_b, steady)
    fc.series(ax, tD[~steady], cd_rms[~steady], fc.CYL["Cd_rms"],
              connect_pts=False)
    fc.bounds(ax, tD[steady], fc.CD_RMS_FLOOR)

    ax = axs[2]
    fc.frame(ax, None, r"$C_{L,\,\mathrm{rms}}$")
    ax.set_ylim(-0.1, 0.6)
    ax.set_yticks(np.arange(-0.1, 0.601, 0.1))
    fc.series(ax, tD, cl_rms, fc.CYL["Cl_rms"], steady=steady)

    fc.label_regimes = _regimes
    for ax in axs:                      # tick marks scaled to this canvas
        ax.tick_params(which="both", labelsize=PT, pad=4.0)
        ax.tick_params(axis="x", which="both", pad=8.0)   # clear of y "0.0"
        ax.tick_params(which="major", length=5.0, width=0.9)
        ax.tick_params(which="minor", length=2.5, width=0.7)
        for sp in ax.spines.values():
            sp.set_linewidth(1.0)
        for ln in ax.lines:             # dashed connectors to this canvas
            if ln.get_linestyle() == "--":
                ln.set_linewidth(0.9)


def main():
    # measure every export; cut all of them to the shortest common extent
    cells = [c for _, col in COLUMNS for c in col]
    scans = {f: mv.measure(f) for f, _, _ in cells}
    x_com = min(s[3] for s in scans.values())
    imgs = {f: mv.wake_panel(im, a, geom, x_com)[0]
            for f, (im, a, geom, _) in scans.items()}

    block_w = FIG_W - MARG_L - MARG_R
    pw = (block_w - 2 * WGAP) / 3
    ph = pw * (mv.YT - mv.YB) / (x_com - mv.XL)
    fpw = (block_w - 2 * FORCE_WGAP) / 3
    fig_h = (MARG_T + HEAD_H + 3 * (CAP_H + ph) + WAKE_XLAB + FORCE_TOP
             + FORCE_H + MARG_B)
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def box(x, y_top, w, h):            # inches from top-left -> fig fraction
        return [x / FIG_W, (fig_h - y_top - h) / fig_h, w / FIG_W, h / fig_h]

    mv.OUTLINE_LW = 0.8

    # Regime background: the stable column sits on the same shade as the
    # stable band of the force row; the unstable columns stay white, as their
    # h/D ranges do there.  Drawn on the figure BEHIND the axes, so it frames
    # the header, captions and wakes without covering any of them.
    SH_PAD = 0.08                       # inches beyond the panel frames
    for c, (head, _) in enumerate(COLUMNS):
        if head != "Stable":
            continue
        x = MARG_L + c * (pw + WGAP) - SH_PAD
        y_top = MARG_T - 0.04
        y_bot = MARG_T + HEAD_H + 3 * (CAP_H + ph) + WAKE_XLAB - 0.04
        fig.add_artist(Rectangle(
            (x / FIG_W, 1 - y_bot / fig_h), (pw + 2 * SH_PAD) / FIG_W,
            (y_bot - y_top) / fig_h, transform=fig.transFigure,
            facecolor=fc.SHADE, edgecolor="none", zorder=-10))
    k = 0
    for c, (head, col) in enumerate(COLUMNS):
        x = MARG_L + c * (pw + WGAP)
        fig.text((x + pw / 2) / FIG_W, 1 - MARG_T / fig_h, head,
                 ha="center", va="top", fontsize=PT)
        for r, (f, hD, cap) in enumerate(col):
            y = MARG_T + HEAD_H + r * (CAP_H + ph) + CAP_H
            ax = fig.add_axes(box(x, y, pw, ph))
            ax.imshow(imgs[f], extent=[mv.XL, x_com, mv.YB, mv.YT],
                      origin="upper", aspect="equal", interpolation="lanczos")
            ax.set_xticks(np.arange(0, np.floor(x_com) + 1e-9, 2.0))
            ax.set_yticks([])
            ax.set_xlim(mv.XL, x_com)
            ax.set_ylim(mv.YB, mv.YT)
            ax.tick_params(which="both", length=0.0, labelsize=PT, pad=3.0)
            if r == 2:
                ax.set_xlabel(r"$x/D$", fontsize=PT, labelpad=1)
            else:
                ax.set_xticklabels([])
            for sp in ax.spines.values():
                sp.set_linewidth(0.8)
                sp.set_color("0.25")
            mv.body_outline(ax, hD, scans[f][2][4])
            ax.text(0.0, 1.0, f"{letter(k)}  {cap}", transform=ax.transAxes,
                    ha="left", va="bottom", fontsize=PT)
            if f == mv.KEY_PANEL:
                colour_key(ax)
            k += 1

    # force row: outer frames flush with the wake grid's outer frames
    y_f = (MARG_T + HEAD_H + 3 * (CAP_H + ph) + WAKE_XLAB + FORCE_TOP)
    faxs = [fig.add_axes(box(MARG_L + i * (fpw + FORCE_WGAP), y_f, fpw,
                             FORCE_H)) for i in range(3)]
    force_row(fig, faxs)
    for ax in faxs:
        # lifted clear of the top y tick label, which straddles the frame
        ax.annotate(letter(k), xy=(0.0, 1.0), xycoords="axes fraction",
                    xytext=(0, 9), textcoords="offset points", ha="left",
                    va="bottom", fontsize=PT)
        k += 1

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white",
                    bbox_inches="tight", pad_inches=0.1)   # 0.1 in, as Fig. 1
        print("saved:", f"{OUT}.{ext}", f"({FIG_W:.2f} x {fig_h:.2f} in)")
    print("common x/D window:", mv.XL, "..", round(x_com, 2))


if __name__ == "__main__":
    main()
