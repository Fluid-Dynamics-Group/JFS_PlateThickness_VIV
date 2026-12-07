#!/usr/bin/env python3
"""Fig. 3 (draft fig3_bubbles_circulation), revised for JFS.

Same layout and the same mean-flow bubble panels (crops of
../fig3_panels_a-i_source_tecplot.jpg, as in make_fig3_bubbles.py).  Changes asked for:
  * "Thin plate" -> "Thin";
  * omega_z colour bar labelled omega_z D/U_inf.  The panels are ParaView
    exports keyed "+/-10"; decoding their colours against the computed mean
    fields (../fields/rigid_*.npz, w_mean) gives full colour at
    |omega_z D/U| = 2.6 (median of the thin, 0.4, 0.5, 0.6, 0.7, 0.775 panels,
    IQR 2.5-2.9), so the bar runs +/-2.5;
  * (e) h/D = 0.5: the R_u triangle plus the V_1u and V_2u foci marked and
    named, in the manner of C_front / C_rear on (b);
  * (j) the wake-closure saddle S (red diamonds, as in the source image) drawn
    with R_u;
  * (j), (k) stable band 0.23 <= h/D <= 0.74 (was 0.3-0.775); h/D, not t/D;
  * (l) curves coloured by h/D on rainbow, with a colour bar carrying a black
    line and a coloured name for each case, instead of the 9-colour legend.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator, AutoMinorLocator

import jfs_style as js

PUB = P("/home/iman/publication")
DRAFT = f"{PUB}/paper_figures"
sys.path.insert(0, DRAFT)
sys.path.insert(0, PUB)
os.environ["CP_SET"] = "slip"
import make_fig3_bubbles as f3                       # noqa: E402  crops, loops
import make_fig3_bubbles_crit as v1                    # noqa: E402  CRIT
import plot_cp_mean_rms as pc                        # noqa: E402
from plot_cp_distribution import critical_points, NO_REATT_DOT  # noqa: E402
js.apply()

SRC = f"{PUB}/fig3_panels_a-i_source_tecplot.jpg"
COLUMNS = f3.COLUMNS
LABEL = dict(f3.LABEL, thin="Thin")
PCX, PDX, PCY = f3.PCX, f3.PDX, f3.PCY
OLD_BOX = f3.OLD_BOX
WZ = 2.5
HD_CMAP, HD_NORM = js.HD_CMAP, js.HD_NORM
RU_C, S_C, V1_C, V2_C = "#0243DF", "#E03A3E", "#D95F02", "#1B9E77"

# layout, inches
W = js.W2
ML, MR, MT = 0.06, 0.04, 0.02
WGAP = 0.10
HEAD, CAP = 0.17, 0.15
XAX = 0.30
CB_GAP, CB_H, CB_LAB = 0.08, 0.07, 0.22
B_LET, B_H, B_XLAB = 0.18, 1.55, 0.50


def hd_of(tag):
    return 0.0 if tag == "thin" else (1.0 if tag == "D" else
                                      float(tag.rstrip("D")))


def name_tag(ax, xy_data, at, text, colour):
    """White box label in the far field, tied to its point by a leader."""
    ax.annotate(text, xy=xy_data, xytext=at, ha="center", va="center",
                fontsize=js.PT, zorder=12,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="0.6",
                          lw=0.4),
                arrowprops=dict(arrowstyle="-", color=colour, lw=0.7,
                                shrinkA=0, shrinkB=2))


def bubble_panels(fig, box):
    src = Image.open(SRC).convert("RGB")
    panels = {}
    for k, tag in enumerate(f3.SRC_ORDER):
        (y0, y1), (x0, x1) = f3.SRC_ROWS[k // 2], f3.SRC_COLS[k % 2]
        panels[tag] = np.asarray(src.crop((x0, y0, x1 + 1, y1 + 1)))
    panels["thin"] = np.asarray(Image.open(f"{DRAFT}/{f3.THIN_CLEAN}")
                                .convert("RGB"))
    SH, SW = panels["0.1D"].shape[:2]
    pw = (W - ML - MR - 2 * WGAP) / 3
    ph = pw * SH / SW
    s = pw * 72.0 / SW                   # pt per source pixel

    def to_px(xd, yd):
        return PCX + np.asarray(xd) * PDX, PCY - np.asarray(yd) * PDX

    y_end = MT + HEAD + 3 * (CAP + ph)
    from matplotlib.patches import Rectangle
    x_st = ML + pw + WGAP - 0.045
    fig.add_artist(Rectangle(
        (x_st / W, 1 - (y_end + XAX) / box.H), (pw + 0.09) / W,
        (y_end + XAX - MT + 0.01) / box.H, transform=fig.transFigure,
        fc=js.SHADE, ec="none", zorder=-10))
    loops = f3.circulation_loops()
    k = 0
    for c, (head, tags) in enumerate(COLUMNS):
        x = ML + c * (pw + WGAP)
        fig.text((x + pw / 2) / W, 1 - MT / box.H, head, ha="center", va="top")
        for r, tag in enumerate(tags):
            y = MT + HEAD + r * (CAP + ph) + CAP
            ax = fig.add_axes(box(x, y, pw, ph))
            ax.imshow(panels[tag], interpolation="lanczos", aspect="auto",
                      rasterized=True)
            ax.set_xlim(-0.5, SW - 0.5)
            ax.set_ylim(SH - 0.5, -0.5)
            ax.set_axis_off()
            js.letter(ax, f"({chr(97 + k)})", dy=1.0)
            k += 1
            # case label over (and covering) the old DejaVu box
            t = ax.text(OLD_BOX[0] + 14, OLD_BOX[1] + 10, LABEL[tag],
                        ha="left", va="top", zorder=12)
            fig.canvas.draw()
            bb = t.get_window_extent().transformed(ax.transData.inverted())
            bx1 = max(OLD_BOX[2], bb.x1 + 14)
            by1 = max(OLD_BOX[3], max(bb.y0, bb.y1) + 10)
            ax.add_patch(FancyBboxPatch(
                (OLD_BOX[0], OLD_BOX[1]), bx1 - OLD_BOX[0], by1 - OLD_BOX[1],
                boxstyle="round,pad=0,rounding_size=14", fc="white", ec="0.6",
                lw=0.5, zorder=11))
            crit = {n: (xc, yc) for n, xc, yc in v1.wg.CRIT.get(tag, ())}
            if "R_u" in crit:
                ax.plot(*to_px(*crit["R_u"]), "v", color=RU_C, mew=0,
                        ms=48 * s, zorder=8)
            if tag == f3.CIRC_TAG:
                for q, name, at in zip(
                        loops, (r"$C_{\mathrm{front}}$", r"$C_{\mathrm{rear}}$"),
                        ((2.40, 1.30), (4.85, 1.30))):
                    ax.plot(*to_px(q[:, 0], q[:, 1]), color="red", lw=0.9,
                            zorder=9)
                    top = q[np.argmax(q[:, 1])] if "front" in name else \
                        q[np.argmin(np.abs(q[:, 0] - 4.6) + 10 * (q[:, 1] < 0.1))]
                    ax.annotate(name, xy=to_px(*top), xytext=to_px(*at),
                                color="red", ha="center", va="center",
                                zorder=10, arrowprops=dict(
                                    arrowstyle="-", color="red", lw=0.6,
                                    shrinkA=5, shrinkB=1))
                ax.annotate("stable", xy=to_px(*crit["S"]),
                            xytext=to_px(6.45, 1.30), color=S_C, ha="center",
                            va="center", zorder=10, arrowprops=dict(
                                arrowstyle="-", color=S_C, lw=0.6,
                                shrinkA=5, shrinkB=4))
            if tag == "0.5D":
                # the foci of the shoulder and wake-closure bubbles, and R_u
                ax.plot(*to_px(*crit["V_1u"]), "s", color=V1_C, mec="white",
                        mew=0.4, ms=40 * s, zorder=9)
                ax.plot(*to_px(*crit["V_2u"]), "^", color=V2_C, mec="white",
                        mew=0.4, ms=44 * s, zorder=9)
                for n, at, col, lab in (
                        ("V_1u", (1.70, 1.32), V1_C, r"$V_{1u}$"),
                        ("R_u", (2.95, 1.32), RU_C, r"$R_u$"),
                        ("V_2u", (4.45, 1.32), V2_C, r"$V_{2u}$")):
                    name_tag(ax, to_px(*crit[n]), to_px(*at), lab, col)
        # x/D axis under the column
        xax = fig.add_axes(box(x, y_end, pw, 0.001))
        xax.set_xlim(-PCX / PDX, (SW - PCX) / PDX)
        xax.set_xticks(range(0, 8))
        xax.tick_params(axis="x", length=0, top=False, pad=2)
        xax.set_yticks([])
        for sp in xax.spines.values():
            sp.set_visible(False)
        xax.set_xlabel(r"$x/D$", labelpad=1)
    return y_end + XAX, pw


# ------------------------------------------------------------ bottom row
def regime_lines(ax):
    for xb in js.BAND:
        ax.axvline(xb, color="0.35", lw=0.5, dashes=(4, 2.5), zorder=1)


def thin_tag(ax):
    ax.annotate("thin", xy=(0.0, 0.0), xycoords=ax.get_xaxis_transform(),
                xytext=(0, -12), textcoords="offset points", ha="center",
                va="top", style="italic", color="0.25")


def panel_j(ax):
    src = open(f"{DRAFT}/fig3_src/crit_Ru.py").read()
    ns = {}
    exec(src[:src.index("t_circ =")], ns)          # data block only
    t, stab, reatt = ns["t"], ns["stab"], ns["reatt"]
    t = np.where(t < 0, js.CYL_X, t)
    js.stable_band(ax, y=0.95)
    regime_lines(ax)
    for y, c, m, lab in ((stab, S_C, "D", r"$S$"), (reatt, RU_C, "v", r"$R_u$")):
        p = slice(1, None)                     # plate cases: joined
        ax.plot(t[p], y[p], "-", color=c, lw=js.LW, zorder=3)
        if np.all(np.isfinite(y[:2])):       # Cyl. -> h/D = 0, dashed
            ax.plot(t[:2], y[:2], color=c, lw=js.LW, dashes=(4, 2.4),
                    zorder=3)
        ax.plot(t, y, ls="none", marker=m, ms=js.MS, color=c, mew=0,
                zorder=4, label=lab)
    ax.set_ylim(0, 8)
    ax.yaxis.set_major_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(0.5))
    ax.set_ylabel(r"$x/D$")
    ax.text(0.12, 3.7, r"$Re = 150$", ha="center")
    ax.legend(loc="lower left", frameon=True, fancybox=False,
              edgecolor="black", framealpha=1).get_frame().set_linewidth(0.5)
    js.cyl_axis(ax, majors=(0, 0.2, 0.4, 0.6, 0.8, 1.0), fmt="{:.1f}")
    ax.set_xticklabels(["Cyl.", "0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.xaxis.labelpad = 9
    thin_tag(ax)


def panel_k(ax):
    src = open(f"{DRAFT}/fig3_src/circ_front_rear.py").read()
    ns = {"np": np, "X_CYL": -0.16}
    exec(src[src.index("circ = ["):src.index("mpl.rcParams.update")], ns)
    t, gu, gl = ns["t"], ns["gam_u"], ns["gam_l"]
    t = np.where(t < 0, js.CYL_X, t)
    for x0, x1, fc in ((js.CYL_X - 0.07, js.BAND[0], "#F6DED9"),
                       (js.BAND[0], js.BAND[1], "#D8E6EF"),
                       (js.BAND[1], 1.05, "#F6DED9")):
        ax.axvspan(x0, x1, color=fc, alpha=0.55, lw=0, zorder=0)
    regime_lines(ax)
    hs = []
    for y, c, m, lab in ((gu, "#762A83", "o", r"$\Gamma_{\mathrm{front}}$"),
                         (gl, "#111111", "s", r"$\Gamma_{\mathrm{rear}}$")):
        ax.plot(t[1:], y[1:], "-", color=c, lw=js.LW, zorder=3)
        ax.plot(t[:2], y[:2], color=c, lw=js.LW, dashes=(4, 2.4), zorder=3)
        ax.plot(t, y, ls="none", marker=m, ms=js.MS - 0.5, color=c,
                mec="black", mew=0.4, zorder=4)
        hs.append(Line2D([], [], color=c, lw=js.LW, marker=m, ms=js.MS - 0.5,
                         mec="black", mew=0.4, label=lab))
    ax.set_ylim(-0.006, 0.130)
    ax.yaxis.set_major_locator(MultipleLocator(0.02))
    ax.yaxis.set_minor_locator(MultipleLocator(0.01))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    ax.set_ylabel(r"$\Gamma$")
    ax.text(0.5 * sum(js.BAND), 0.95, "stable", style="italic",
            color="#1F4E5F", ha="center", va="top",
            transform=ax.get_xaxis_transform())
    leg = ax.legend(handles=hs, loc="upper right", bbox_to_anchor=(1.0, 0.84),
                    frameon=True, fancybox=False, edgecolor="black",
                    framealpha=1)
    leg.get_frame().set_linewidth(0.5)
    ax.text(0.80, 0.42, r"$Re = 150$", transform=ax.transAxes, ha="center")
    js.cyl_axis(ax, fmt="{:.1f}")
    ax.set_xticklabels(["Cyl.", "0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.xaxis.labelpad = 9
    thin_tag(ax)


def panel_l(ax):
    pc.COLOUR = {n: HD_CMAP(HD_NORM(hd_of(n))) for n in pc.ORDER if n != "cyl"}
    pc.COLOUR["cyl"] = "black"
    data = pc.load()
    data = {k: v for k, v in data.items() if k != "cyl"}
    reatt = {k: v for k, v in critical_points(data, "flap", "reattachment")
             .items() if k not in NO_REATT_DOT}
    y0, y1 = pc.draw(ax, data, "cp", pc.S_JOIN, pc.S_TE, 8)
    for ln in ax.get_lines():
        ln.set_linewidth(js.LW)
    pad = 0.06 * (y1 - y0)
    ax.set_ylim(y0 - pad, y1 + pad)
    ax.set_xlim(pc.S_JOIN - 0.03, pc.S_TE + 0.03)
    for pts in reatt.values():
        for s0, c0, _ in pts:
            ax.plot([s0], [c0], "o", color="black", mec="white", mew=0.4,
                    ms=js.MS, zorder=6)
    ax.set_xlabel(r"$s/D$", labelpad=0)
    tr = ax.get_xaxis_transform()
    ax.annotate("", xy=(pc.S_JOIN, -0.275), xytext=(pc.S_TE, -0.275),
                xycoords=tr, textcoords=tr, annotation_clip=False,
                arrowprops=dict(arrowstyle="<->", lw=0.5, shrinkA=0,
                                shrinkB=0))
    ax.text(0.5 * (pc.S_JOIN + pc.S_TE), -0.185, "Plate", transform=tr,
            ha="center", va="top")
    ax.set_ylabel("Mean Pressure Coefficient")
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: js.minus(round(v, 1), "{:.1f}")))
    ax.plot([], [], "o", color="black", mec="white", ms=js.MS,
            label="reattachment")
    ax.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.2)
    return [(hd_of(n), "Thin" if n == "thin" else pc.LABEL[n])
            for n in pc.ORDER if n in data]


def main():
    class Box:
        H = 1.0

        def __call__(self, x, y, w, h):
            return [x / W, 1 - (y + h) / self.H, w / W, h / self.H]

    box = Box()
    # height known before drawing: grid + bar + bottom row
    pw = (W - ML - MR - 2 * WGAP) / 3
    SH, SW = 748, 1851
    ph = pw * SH / SW
    y_grid = MT + HEAD + 3 * (CAP + ph) + XAX
    y_cb = y_grid + CB_GAP
    y_b = y_cb + CB_H + CB_LAB + B_LET
    box.H = y_b + B_H + B_XLAB
    fig = plt.figure(figsize=(W, box.H))
    bubble_panels(fig, box)

    # bottom row: (j), (k) frames, (l) frame + h/D bar
    BL, BG, LB = 0.42, 0.50, 0.62           # y-label room, gaps, bar room
    fw = (W - BL - 2 * BG - LB - MR - 0.10) / 3
    xs = [BL + i * (fw + BG) for i in range(3)]
    js.hbar(fig, box(xs[0], y_cb, fw, CB_H), "RdBu_r", WZ,
            r"$\omega_z D/U_\infty$", ticks=[-2.5, -1.25, 0, 1.25, 2.5])
    axj, axk, axl = (fig.add_axes(box(x, y_b, fw, B_H)) for x in xs)
    panel_j(axj)
    panel_k(axk)
    cases = panel_l(axl)
    js.hd_colorbar(fig, box(xs[2] + fw + 0.10, y_b + 0.12, 0.08, B_H - 0.12),
                cases)
    for i, ax in enumerate((axj, axk, axl)):
        js.letter(ax, f"({chr(106 + i)})", dy=2.0)
    js.save(fig, "fig3_bubbles_circulation")


if __name__ == "__main__":
    main()
