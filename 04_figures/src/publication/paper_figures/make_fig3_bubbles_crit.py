#!/usr/bin/env python3
"""Figure 3: circulation definition | 3 x 3 mean-wake bubble grid | R_u, Gamma,
C_p,rms.

  (a)      circulation definition: h/D = 0.4 mean flow (grey streamlines) and
           the two integration contours (red): C_front round the bubble on top
           of the plate, C_rear round the bubble behind its tip.  The contours
           are the psi = 0 dividing streamlines (data/circ_field_0p4D.npz, from
           extract_circ_field_0p4D.py).
  (b)-(j)  mean streamlines over mean vorticity, same cases and column order as
           Fig. 2: unstable (cylinder, 0.1, 0.2) | stable (0.3, 0.5, 0.6) |
           unstable (0.7, 0.775, 1).  Tecplot exports resampled onto one common
           (x/D, y/D) window by ../bubble_streams_final/make_wake_grid.py
           (panel_image, plate_tip, body_outline); only R_u is marked.
  (k)      reattachment location R_u vs h/D  (make_critical_points_plot.py data)
  (l)      Gamma_front / Gamma_rear vs h/D   (= Gamma_upper / Gamma_lower of
           make_circulation_panel.py, renamed)
  (m)      C_p,rms along the plate            (panel (d) of
           cp_mean_rms_distribution_slip, plot_cp_mean_rms.py, CP_SET=slip)

Type: STIXGeneral 17 pt on a 13.22 in canvas, as Fig. 2 (~8.4 pt printed at
\\textwidth = 6.5 in).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

os.environ["CP_SET"] = "slip"
sys.path.insert(0, P("/home/iman/publication"))
sys.path.insert(0, P("/home/iman/publication/bubble_streams_final"))
sys.path.insert(0, P("/home/iman/publication/results_section"))
_argv = sys.argv
sys.argv = [_argv[0], "--noylabels", "--nokey"]
import make_wake_grid as wg                            # noqa: E402
sys.argv = _argv
import plot_cp_mean_rms as pc                          # noqa: E402
import plot_force_coefficient_comparison as fc         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/fig3_bubbles_circulation"
PT = 17.0
FIG_W = 13.22

# ---------------------------------------------------------------- layout, in
MARG_L, MARG_R, MARG_T, MARG_B = 1.10, 0.12, 0.06, 0.70
BLOCK_W = FIG_W - MARG_L - MARG_R
A_X, A_Y = (-0.8, 6.4), (-0.70, 1.02)       # panel (a) window, x/D and y/D
A_CAP = 0.40                                # caption line above (a)
A_XLAB = 0.72                               # x numbers + label under (a)
HEAD_H, CAP_H, WGAP = 0.38, 0.37, 0.26      # grid: header, captions, col gap
GRID_XLAB = 0.70
FORCE_TOP, FORCE_H, FORCE_WGAP = 0.56, 2.00, 1.20

# ---------------------------------------------------------------- grid window
# x/D up to 5.93: the shortest plate export (h/D = 0.4) stops at 5.94, so every
# plate panel is full; the bare-cylinder export stops at 3.56 (its bubble
# closes at 2.66) and the rest of that panel carries the colour key.
wg.XR = 5.93
wg.YB, wg.YT = -1.20, 1.20
wg.TW = int(round((wg.XR - wg.XL) * wg.D_PX))
wg.TH = int(round((wg.YT - wg.YB) * wg.D_PX))
wg.BODY_LW = 1.0
R_COL, R_MK = "#0343DF", "v"                # R_u, as recoloured in the paper

COLUMNS = [
    ("Unstable", [("cylinder", "Bare cylinder"), ("0.1D", r"$h/D = 0.1$"),
                  ("0.2D", r"$h/D = 0.2$")]),
    ("Stable", [("0.3D", r"$h/D = 0.3$"), ("0.5D", r"$h/D = 0.5$"),
                ("0.6D", r"$h/D = 0.6$")]),
    ("Unstable", [("0.7D", r"$h/D = 0.7$"), ("0.775D", r"$h/D = 0.775$"),
                  ("D", r"$h/D = 1$")]),
]

# ---------------------------------------------------------------- data
# R_u, physical x [m] from make_critical_points_plot.py; D = 0.1 m, measured
# from the cylinder centre.  Absent for h/D < 0.4.
RU = [(0.4, 0.330), (0.5, 0.275), (0.6, 0.218), (0.7, 0.164), (0.775, 0.097),
      (1.0, 0.171)]
# (h/D, Gamma_front, Gamma_rear) from make_circulation_panel.py (upper/lower);
# the bare cylinder is drawn separately at h/D = 0, as in Fig. 2.
CIRC_CYL = (0.0, 1.96e-02)
CIRC = [(0.000, 1.182032e-01, 2.50e-03), (0.100, 1.10e-01, 7.05e-03),
        (0.200, 1.05e-01, 1.53e-02), (0.300, 6.62e-02, 5.14e-03),
        (0.400, 4.66e-02, 4.13e-03), (0.500, 3.47e-02, 6.99e-03),
        (0.600, 1.87e-02, 1.24e-02), (0.700, 1.03e-02, 2.19e-02),
        (0.775, 1.53e-03, 1.55e-02), (1.000, 0.00e+00, 2.11e-02)]
C_FRONT, C_REAR = "#762A83", "#111111"

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix", "font.size": PT,
    "axes.linewidth": 1.0, "axes.edgecolor": "black",
    "axes.labelcolor": "black", "text.color": "black",
    "xtick.color": "black", "ytick.color": "black",
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.minor.visible": False, "ytick.minor.visible": False,
    "axes.grid": False,
})


def letter(i):
    return f"({chr(ord('a') + i)})"


def steady(h):
    return fc.BAND[0] <= h <= fc.BAND[1]


def connect(ax, x, y, colour):
    """dashed line through consecutive points of the same regime (as Fig. 2)"""
    x, y = np.asarray(x), np.asarray(y)
    st = np.array([steady(v) for v in x])
    edges = np.flatnonzero(st[1:] != st[:-1]) + 1
    for seg in np.split(np.arange(len(x)), edges):
        if len(seg) > 1:
            ax.plot(x[seg], y[seg], ls="--", color=colour, lw=0.9,
                    dashes=(5, 3), zorder=2)


def plot_frame(ax, ylab, band=True):
    if band:
        ax.axvspan(*fc.BAND, color=fc.SHADE, zorder=0)
        ax.text(0.492, 0.90, "stable", transform=ax.get_xaxis_transform(),
                ha="center", va="center", fontsize=PT, zorder=6)
    ax.set_xlabel(r"$h/D$")
    ax.set_ylabel(ylab)
    ax.set_xlim(*fc.XLIM)
    ax.set_xticks(np.arange(0.0, 1.001, 0.2))
    ax.set_xticks(np.arange(0.1, 0.951, 0.2), minor=True)
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))


def tick_style(ax):
    ax.tick_params(which="both", direction="in", top=True, right=True,
                   labelsize=PT, pad=4.0)
    ax.tick_params(axis="x", which="both", pad=8.0)
    ax.tick_params(which="major", length=5.0, width=0.9)
    ax.tick_params(which="minor", length=2.5, width=0.7)


def body_patch(ax, h, tip=4.0, fc_="white", lw=1.0):
    """cylinder + plate as one closed outline (white fill)"""
    r, t = 0.5, 0.5 * h
    a0 = np.arcsin(min(t / r, 1.0))
    xi = np.sqrt(max(r * r - t * t, 0.0))
    th = np.linspace(a0, 2 * np.pi - a0, 300)
    pts = np.vstack((np.column_stack((r * np.cos(th), r * np.sin(th))),
                     [[xi, -t], [tip, -t], [tip, t], [xi, t]]))
    ax.add_patch(Polygon(pts, closed=True, fc=fc_, ec="black", lw=lw,
                         joinstyle="miter", zorder=5))


# ---------------------------------------------------------------- panel (a)
def panel_a(ax):
    d = np.load(f"{HERE}/data/circ_field_0p4D.npz")
    x, y, u, v, psi, body = (d[k] for k in ("x", "y", "u", "v", "psi", "body"))
    X, Y = np.meshgrid(x, y)
    um, vm = np.where(body, np.nan, u), np.where(body, np.nan, v)
    ax.streamplot(x, y, um, vm, density=(3.4, 2.0), color="0.55",
                  linewidth=0.75, arrowsize=0.9, zorder=1)
    # extra seeds inside the two upper bubbles so their rotation shows
    seeds = np.array([[1.2, 0.30], [1.2, 0.38], [1.2, 0.46], [2.2, 0.27],
                      [4.45, 0.08], [4.45, 0.14], [4.45, 0.19]])
    ax.streamplot(x, y, um, vm, start_points=seeds, color="0.55",
                  linewidth=0.75, arrowsize=0.9, density=10,
                  broken_streamlines=False, zorder=1)
    body_patch(ax, float(d["h"]))
    # integration contours: psi = 0^- in the upper half, i.e. the dividing
    # streamline that closes each bubble on the wall / symmetry line
    cs = ax.contour(X, Y, np.where(Y > 0.0, psi, 1.0), levels=[-2e-4],
                    colors="none")
    loops = [np.asarray(p) for p in cs.allsegs[0] if len(p) > 50]
    cs.remove()
    front = max((p for p in loops if p[:, 0].mean() < 4.0), key=len)
    rear = max((p for p in loops if p[:, 0].mean() > 4.0), key=len)
    for p in (front, rear):
        ax.plot(p[:, 0], p[:, 1], color="red", lw=2.0, zorder=6)
        # arrowhead at the top of each loop, pointing downstream: both upper
        # bubbles turn clockwise (outer edge +x, reverse flow along the wall)
        k = int(np.argmax(p[:, 1]))
        ax.annotate("", xy=(p[k, 0] + 0.12, p[k, 1]),
                    xytext=(p[k, 0] - 0.12, p[k, 1]),
                    arrowprops=dict(arrowstyle="-|>", color="red", lw=2.0,
                                    mutation_scale=16), zorder=7)
    kw = dict(color="red", fontsize=PT, zorder=8, ha="center")
    ax.text(1.75, 0.66, r"$C_{\mathrm{front}}$", va="bottom", **kw)
    ax.text(4.60, 0.33, r"$C_{\mathrm{rear}}$", va="bottom", **kw)
    ax.text(6.30, A_Y[1] - 0.05,
            r"$|\Gamma_{\mathrm{front}}| = \left|\oint_{C_{\mathrm{front}}}"
            r"\mathbf{u}\cdot\mathrm{d}\mathbf{l}\right|$" "\n"
            r"$|\Gamma_{\mathrm{rear}}| = \left|\oint_{C_{\mathrm{rear}}}"
            r"\mathbf{u}\cdot\mathrm{d}\mathbf{l}\right|$",
            ha="right", va="top", fontsize=PT, linespacing=1.6, zorder=8,
            bbox=dict(boxstyle="square,pad=0.3", fc="white", ec="0.6",
                      lw=0.8))
    ax.set_xlim(*A_X)
    ax.set_ylim(*A_Y)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(0, 6.01, 1.0))
    ax.set_yticks([-0.5, 0.0, 0.5, 1.0])
    ax.set_xlabel(r"$x/D$")
    ax.set_ylabel(r"$y/D$")
    tick_style(ax)


# ---------------------------------------------------------------- grid panel
def colour_key(ax, x0, x1, y0, h):
    """+-10 omega_z bar in data coords of a wake panel"""
    bar = ax.inset_axes([x0, y0, x1 - x0, h], transform=ax.transData,
                        zorder=6)
    bar.imshow(np.linspace(-1, 1, 512).reshape(1, -1), aspect="auto",
               cmap="RdBu_r", extent=[0, 1, 0, 1])
    bar.set_xticks([])
    bar.set_yticks([])
    for sp in bar.spines.values():
        sp.set_color("0.35")
        sp.set_linewidth(0.7)
    bar.plot([0.5, 0.5], [0, 1], color="0.35", lw=0.7)
    for f, t, ha in ((0.0, r"$-10$", "left"), (0.5, r"$0$", "center"),
                     (1.0, r"$+10$", "right")):
        bar.annotate(t, xy=(f, 0.0), xycoords="axes fraction",
                     xytext=(0, -2.5), textcoords="offset points", ha=ha,
                     va="top", fontsize=PT, annotation_clip=False)
    bar.annotate(r"$\omega_z$", xy=(0.5, 1.0), xycoords="axes fraction",
                 xytext=(0, 3), textcoords="offset points", ha="center",
                 va="bottom", fontsize=PT, annotation_clip=False)


def wake_panel(ax, tag, last_row):
    rgb, x_edge = wg.panel_image(tag)
    ax.imshow(rgb, extent=[wg.XL, wg.XR, wg.YB, wg.YT], origin="upper",
              aspect="equal", interpolation="lanczos")
    if tag == "cylinder":
        ax.add_patch(Circle((0, 0), 0.5, fc="none", ec="black",
                            lw=wg.BODY_LW, zorder=4))
        ax.axvline(x_edge, color="0.6", lw=0.6, ls=(0, (3, 2)), zorder=3)
        colour_key(ax, x_edge + 0.25, wg.XR - 0.12, -0.15, 0.30)
    else:
        tip = wg.plate_tip(rgb) or wg.TIP_FALLBACK
        wg.body_outline(ax, tag, tip)
    for name, x, y in wg.CRIT.get(tag, ()):
        if name == "R_u":
            ax.plot([x], [y], marker=R_MK, ms=9, color=R_COL, mec="white",
                    mew=0.8, zorder=7)
    ax.set_xlim(wg.XL, wg.XR)
    ax.set_ylim(wg.YB, wg.YT)
    ax.set_xticks(np.arange(0, 5.01, 1.0))
    ax.set_yticks([])
    ax.tick_params(length=0, labelsize=PT, pad=3.0)
    if last_row:
        ax.set_xlabel(r"$x/D$", labelpad=1)
    else:
        ax.set_xticklabels([])
    for sp in ax.spines.values():
        sp.set_linewidth(0.8)
        sp.set_color("0.25")


# ---------------------------------------------------------------- bottom row
def panel_ru(ax):
    h = np.array([r[0] for r in RU])
    xr = np.array([r[1] for r in RU]) / 0.1
    plot_frame(ax, r"$x_{R_u}/D$")
    connect(ax, h, xr, "black")
    ax.plot(h, xr, R_MK, color=R_COL, ms=9, mec=R_COL, ls="none", zorder=3)
    ax.set_ylim(0.0, 4.0)
    ax.set_yticks(np.arange(0, 4.01, 1.0))
    tick_style(ax)


def panel_circ(ax):
    h = np.array([c[0] for c in CIRC])
    gf = np.array([c[1] for c in CIRC])
    gr = np.array([c[2] for c in CIRC])
    plot_frame(ax, r"$|\Gamma|$")
    for g, col, mk, cyl in ((gf, C_FRONT, "o", CIRC_CYL[0]),
                            (gr, C_REAR, "s", CIRC_CYL[1])):
        connect(ax, h, g, col)
        ax.plot(h, g, mk, color=col, ms=6.5, ls="none", zorder=3)
        ax.plot(0.0, cyl, mk, mfc=fc.RED, mec=fc.RED, ms=7.5, ls="none",
                zorder=4)
    ax.set_ylim(-0.005, 0.125)
    ax.set_yticks(np.arange(0.0, 0.121, 0.02))
    hd = [Line2D([], [], color=C_FRONT, marker="o", ms=6.5, ls="--", lw=0.9,
                 dashes=(5, 3), label=r"$\Gamma_{\mathrm{front}}$"),
          Line2D([], [], color=C_REAR, marker="s", ms=6.5, ls="--", lw=0.9,
                 dashes=(5, 3), label=r"$\Gamma_{\mathrm{rear}}$")]
    ax.legend(handles=hd, loc="upper right", frameon=False, fontsize=PT,
              handlelength=1.6, handletextpad=0.4, labelspacing=0.25,
              borderaxespad=0.2)
    tick_style(ax)


def panel_cprms(ax):
    data = pc.load()
    pc.MARKERS = False
    _, y1 = pc.draw(ax, data, "cp_rms", pc.S_JOIN, pc.S_TE, 8)
    for ln in ax.lines:
        ln.set_linewidth(1.4)
    ax.set_xlim(pc.S_JOIN - 0.03, pc.S_TE + 0.03)
    ax.set_ylim(0.0, 0.16)                 # headroom for the case legend
    ax.set_yticks(np.arange(0.0, 0.161, 0.04))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_xlabel(r"$s/D$")
    ax.set_ylabel(r"$C_{p,\,\mathrm{rms}}$")
    hd = [Line2D([], [], color=pc.COLOUR[n], lw=2.0,
                 label=("thin" if n == "thin" else pc.LABEL[n]))
          for n in pc.ORDER if n != "cyl" and n in data]
    ax.legend(handles=hd, loc="upper left", ncol=3, frameon=False,
              fontsize=PT - 2, handlelength=1.0, handletextpad=0.3,
              columnspacing=0.7, labelspacing=0.15, borderaxespad=0.25,
              title=r"$h/D$", title_fontsize=PT - 2)
    tick_style(ax)
    print("C_p,rms max on the plate: %.4f" % y1)


# ---------------------------------------------------------------- main
def main():
    a_h = BLOCK_W * (A_Y[1] - A_Y[0]) / (A_X[1] - A_X[0])
    pw = (BLOCK_W - 2 * WGAP) / 3
    ph = pw * (wg.YT - wg.YB) / (wg.XR - wg.XL)
    fpw = (BLOCK_W - 2 * FORCE_WGAP) / 3
    y_a = MARG_T + A_CAP
    y_grid = y_a + a_h + A_XLAB
    y_force = y_grid + HEAD_H + 3 * (CAP_H + ph) + GRID_XLAB + FORCE_TOP
    fig_h = y_force + FORCE_H + MARG_B
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def box(x, y_top, w, h):
        return [x / FIG_W, (fig_h - y_top - h) / fig_h, w / FIG_W, h / fig_h]

    # (a) -- an equal-aspect axes: its height follows from the block width
    ax = fig.add_axes(box(MARG_L, y_a, BLOCK_W, a_h))
    panel_a(ax)
    ax.text(0.0, 1.0, r"(a)  Circulation of the front and rear bubbles, "
            r"$h/D = 0.4$", transform=ax.transAxes, ha="left", va="bottom",
            fontsize=PT)

    # stable-column background, as Fig. 2
    c_st = [c for c, (hd_, _) in enumerate(COLUMNS) if hd_ == "Stable"][0]
    x_st = MARG_L + c_st * (pw + WGAP) - 0.08
    yt_, yb_ = y_grid - 0.04, y_grid + HEAD_H + 3 * (CAP_H + ph) + GRID_XLAB - 0.04
    fig.add_artist(Rectangle((x_st / FIG_W, 1 - yb_ / fig_h),
                             (pw + 0.16) / FIG_W, (yb_ - yt_) / fig_h,
                             transform=fig.transFigure, fc=fc.SHADE,
                             ec="none", zorder=-10))

    k = 1
    for c, (head, col) in enumerate(COLUMNS):
        x = MARG_L + c * (pw + WGAP)
        fig.text((x + pw / 2) / FIG_W, 1 - y_grid / fig_h, head, ha="center",
                 va="top", fontsize=PT)
        for r, (tag, cap) in enumerate(col):
            y = y_grid + HEAD_H + r * (CAP_H + ph) + CAP_H
            ax = fig.add_axes(box(x, y, pw, ph))
            wake_panel(ax, tag, r == 2)
            ax.text(0.0, 1.0, f"{letter(k)}  {cap}", transform=ax.transAxes,
                    ha="left", va="bottom", fontsize=PT)
            k += 1

    faxs = [fig.add_axes(box(MARG_L + i * (fpw + FORCE_WGAP), y_force, fpw,
                             FORCE_H)) for i in range(3)]
    panel_ru(faxs[0])
    panel_circ(faxs[1])
    panel_cprms(faxs[2])
    for ax in faxs:
        ax.annotate(letter(k), xy=(0.0, 1.0), xycoords="axes fraction",
                    xytext=(0, 9), textcoords="offset points", ha="left",
                    va="bottom", fontsize=PT)
        k += 1

    for ext in ("png", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white",
                    bbox_inches="tight", pad_inches=0.1)
        print("saved:", f"{OUT}.{ext}")


if __name__ == "__main__":
    main()
