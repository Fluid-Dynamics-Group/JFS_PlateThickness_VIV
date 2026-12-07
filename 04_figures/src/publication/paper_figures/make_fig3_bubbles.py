#!/usr/bin/env python3
"""Figure 3 (v3): 3 x 3 bubble panels | R_u, Gamma, mean C_p.

  (a)-(i)  the published bubble panels of ../fig3_panels_a-i_source_tecplot.jpg, pasted
           whole and re-arranged into three columns -- unstable (thin, 0.1,
           0.2) | stable (0.3, 0.5, 0.6) | unstable (0.7, 0.775, 1.0).
           Drawn on top of them, nothing else changed:
             * the case label: a new box in the same place and style (white,
               rounded, grey edge) set in STIX at the figure's type size; it
               covers the old DejaVu box, which was opaque, so no field that
               was visible before is hidden;
             * the blue R_u triangles (source-image colour and size);
             * on h/D = 0.1, the two circulation contours C_front / C_rear:
               the upper psi = 0^- dividing streamline of the time-averaged
               flow (data/circ_field_0p1D.npz, t = 30..35 s), split at the
               saddle between the primary and the tip vortex, x/D = 4.05.
           The x/D axis under each column is drawn here (STIX), in place of
           the source's DejaVu strip.
           The thin-plate panel is fig3_src/thin_panel_nolabels.png (V_1u,
           V_2u and S tags and the built-in omega_z key removed).
  (j)-(l)  R_u / Gamma / mean C_p, drawn by fig3_src/{crit_Ru, circ_front_rear,
           cp_mean_plate}.py at their final size and pasted 1:1.
  One horizontal omega_z bar sits over (j).

Every row spans the same width: the panel grid's outer frames sit on the
left-most and right-most ink of the bottom row.  Type: STIX 17 pt on a
13.22 in canvas, as Figs 1 and 2 -- place at width=\\textwidth.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch

import make_fig3_bubbles_crit as v1      # rcParams (STIX 17 pt), wg, fc

HERE = v1.HERE
OUT = f"{HERE}/fig3_bubbles_circulation"
SRC = P("/home/iman/publication/fig3_panels_a-i_source_tecplot.jpg")
PT, FIG_W = v1.PT, v1.FIG_W
SHADE = v1.fc.SHADE

MARG = 0.10                                     # left / right ink margin
MARG_T, MARG_B = 0.10, 0.10 - 0.123     # bottom: Cp canvas ink sits 0.123 in up
HEAD_H, CAP_H, WGAP = 0.38, 0.33, 0.26
XAX_H = 0.66                                    # x numbers + x/D under grid
CBAR_GAP, CBAR_H, CBAR_LAB = 0.12, 0.16, 0.62
LET_H = 0.36                                    # (j)(k)(l) line over frames

SRC_COLS = [(9, 1859), (1944, 3794)]
SRC_ROWS = [(1180, 1927), (1952, 2700), (2725, 3473), (3498, 4245),
            (4270, 5018)]
SRC_ORDER = ["thin", "0.1D", "0.2D", "0.3D", "0.4D", "0.5D", "0.6D", "0.7D",
             "0.775D", "D"]
LABEL = {"thin": "Thin plate", "0.1D": r"$h/D = 0.1$",
         "0.2D": r"$h/D = 0.2$", "0.3D": r"$h/D = 0.3$",
         "0.5D": r"$h/D = 0.5$", "0.6D": r"$h/D = 0.6$",
         "0.7D": r"$h/D = 0.7$", "0.775D": r"$h/D = 0.775$",
         "D": r"$h/D = 1.0$"}
OLD_BOX = (8, 12, 456, 117)          # covers every source label box, px
THIN_CLEAN = "fig3_src/thin_panel_nolabels.png"

COLUMNS = [("Unstable", ["thin", "0.1D", "0.2D"]),
           ("Stable", ["0.3D", "0.5D", "0.6D"]),
           ("Unstable", ["0.7D", "0.775D", "D"])]

PCX, PDX, PCY = 154.5, 232.0, 373.5  # source-panel frame: centre, px per D
RU_COL, RU_PX = "#0243DF", 48
CIRC_TAG, X_SPLIT = "0.1D", 4.05

# bottom row: (file, dpi, canvas edge -> frame, frame width, ink L, ink R)
BOTTOM = [("fig3_src/crit_Ru.png", 400, 0.75, 3.35, 0.357, 4.107),
          ("fig3_src/circ_front_rear.png", 600, 0.95, 3.15, 0.207, 4.107),
          ("fig3_src/cp_mean_plate.png", 600, 3.25, 3.03, 0.255, 6.287)]
BOTTOM_FT = 1.00 + 2.50                         # canvas bottom -> frame top
CP_ABOVE = 0.45 + 1.00                          # Cp legend over its frame


def letter(i):
    return f"({chr(ord('a') + i)})"


def circulation_loops():
    """C_front and C_rear on the h/D = 0.1 mean flow, in x/D, y/D.

    The upper psi = 0^- line is ONE loop round both bubbles at this
    thickness; it is cut at X_SPLIT and each half is closed along the cut.
    """
    d = np.load(f"{HERE}/data/circ_field_0p1D.npz")
    X, Y = np.meshgrid(d["x"], d["y"])
    fig = plt.figure()
    cs = fig.add_subplot().contour(X, Y, np.where(Y > 0.0, d["psi"], 1.0),
                                   levels=[-2e-4])
    p = max((np.asarray(s) for s in cs.allsegs[0]), key=len)
    plt.close(fig)
    if not np.allclose(p[0], p[-1]):
        p = np.vstack((p, p[:1]))
    loops = []
    for side in (-1, 1):
        inside = side * (p[:, 0] - X_SPLIT) >= 0
        # walk the closed loop from an outside point so each inside run is
        # contiguous, then close it with the straight cut
        start = int(np.argmin(inside))
        q = np.roll(p[:-1], -start, axis=0)
        qi = q[np.roll(inside[:-1], -start)]
        loops.append(np.vstack((qi, qi[:1])))
    return loops


def main():
    src = Image.open(SRC).convert("RGB")
    panels = {}
    for k, tag in enumerate(SRC_ORDER):
        (y0, y1), (x0, x1) = SRC_ROWS[k // 2], SRC_COLS[k % 2]
        panels[tag] = np.asarray(src.crop((x0, y0, x1 + 1, y1 + 1)))
    panels["thin"] = np.asarray(Image.open(f"{HERE}/{THIN_CLEAN}").convert("RGB"))
    SH, SW = panels["0.1D"].shape[:2]

    bottom = []
    for f, dpi, lm, fw, il, ir in BOTTOM:
        a = np.asarray(Image.open(f"{HERE}/{f}").convert("RGB"))
        bottom.append((a, a.shape[1] / dpi, a.shape[0] / dpi, lm, fw, il, ir))

    # horizontal extent: left ink of (j) to right ink of (l)
    L, R = MARG, FIG_W - MARG
    pw = (R - L - 2 * WGAP) / 3
    ph = pw * SH / SW

    y_grid = MARG_T
    y_gend = y_grid + HEAD_H + 3 * (CAP_H + ph)
    y_cbar = y_gend + XAX_H + CBAR_GAP
    y_ft = max(y_gend + XAX_H + 0.05 + CP_ABOVE,
               y_cbar + CBAR_H + CBAR_LAB + LET_H)
    fig_h = y_ft + BOTTOM_FT + MARG_B
    fig = plt.figure(figsize=(FIG_W, fig_h))

    def box(x, y_top, w, h):
        return [x / FIG_W, (fig_h - y_top - h) / fig_h, w / FIG_W, h / fig_h]

    def paste(rgb, x, y_top, w, h):
        ax = fig.add_axes(box(x, y_top, w, h))
        ax.imshow(rgb, interpolation="lanczos", aspect="auto")
        ax.set_xlim(-0.5, rgb.shape[1] - 0.5)
        ax.set_ylim(rgb.shape[0] - 0.5, -0.5)
        ax.set_axis_off()
        return ax

    def to_px(xd, yd):
        return PCX + np.asarray(xd) * PDX, PCY - np.asarray(yd) * PDX

    # stable-column background
    c_st = [c for c, (hd, _) in enumerate(COLUMNS) if hd == "Stable"][0]
    x_st = L + c_st * (pw + WGAP) - 0.08
    fig.add_artist(Rectangle(
        (x_st / FIG_W, 1 - (y_gend + XAX_H) / fig_h), (pw + 0.16) / FIG_W,
        (y_gend + XAX_H - (y_grid - 0.04)) / fig_h, transform=fig.transFigure,
        fc=SHADE, ec="none", zorder=-10))

    loops = circulation_loops()
    k = 0
    for c, (head, tags) in enumerate(COLUMNS):
        x = L + c * (pw + WGAP)
        fig.text((x + pw / 2) / FIG_W, 1 - y_grid / fig_h, head, ha="center",
                 va="top", fontsize=PT)
        for r, tag in enumerate(tags):
            y = y_grid + HEAD_H + r * (CAP_H + ph) + CAP_H
            ax = paste(panels[tag], x, y, pw, ph)
            fig.text(x / FIG_W, 1 - (y - 0.04) / fig_h, letter(k),
                     ha="left", va="bottom", fontsize=PT)
            k += 1
            # case label in STIX, over (and fully covering) the old box
            t = ax.text(OLD_BOX[0] + 14, OLD_BOX[1] + 8, LABEL[tag],
                        ha="left", va="top", fontsize=PT, zorder=12)
            fig.canvas.draw()
            bb = t.get_window_extent().transformed(ax.transData.inverted())
            bx1 = max(OLD_BOX[2], bb.x1 + 14)
            by1 = max(OLD_BOX[3], max(bb.y0, bb.y1) + 8)
            ax.add_patch(FancyBboxPatch(
                (OLD_BOX[0], OLD_BOX[1]), bx1 - OLD_BOX[0], by1 - OLD_BOX[1],
                boxstyle="round,pad=0,rounding_size=14", fc="white",
                ec="0.60", lw=0.9, zorder=11))
            # R_u, as published
            for name, xr, yr in v1.wg.CRIT.get(tag, ()):
                if name == "R_u":
                    ax.plot(*to_px([xr], [yr]), "v", color=RU_COL,
                            mec=RU_COL, mew=0,
                            ms=RU_PX * pw * 72.0 / SW, zorder=8)
            if tag == CIRC_TAG:
                # names up in the pale far field (y/D = 1.3), each tied to
                # the top of its loop by a thin red leader
                for q, name, at in zip(
                        loops, (r"$C_{\mathrm{front}}$", r"$C_{\mathrm{rear}}$"),
                        ((2.40, 1.30), (4.85, 1.30))):
                    ax.plot(*to_px(q[:, 0], q[:, 1]), color="red", lw=1.6,
                            zorder=9)
                    top = q[np.argmax(q[:, 1])] if name.endswith("front}}$") \
                        else q[np.argmin(np.abs(q[:, 0] - 4.6) + 10 * (q[:, 1] < 0.1))]
                    ax.annotate(name, xy=to_px(top[0], top[1]),
                                xytext=to_px(at[0], at[1]), color="red",
                                fontsize=PT, ha="center", va="center",
                                zorder=10,
                                arrowprops=dict(arrowstyle="-", color="red",
                                                lw=0.9, shrinkA=9, shrinkB=1))
                # the stable point: the published red diamond S, named
                xs_, ys_ = [(xc, yc) for nm, xc, yc in v1.wg.CRIT[tag]
                            if nm == "S"][0]
                ax.annotate("stable", xy=to_px(xs_, ys_),
                            xytext=to_px(6.45, 1.30), color="#E03A3E",
                            fontsize=PT, ha="center", va="center", zorder=10,
                            arrowprops=dict(arrowstyle="-", color="#E03A3E",
                                            lw=0.9, shrinkA=9, shrinkB=6))
        # x/D axis under the column, in the panels' own x/D frame
        xax = fig.add_axes(box(x, y_gend, pw, 0.001))
        xax.set_xlim(-PCX / PDX, (SW - PCX) / PDX)
        xax.set_xticks(range(0, 8))
        xax.tick_params(axis="x", length=0, labelsize=PT, pad=4)
        xax.set_yticks([])
        for sp in xax.spines.values():
            sp.set_visible(False)
        xax.set_xlabel(r"$x/D$", fontsize=PT, labelpad=2)

    # bottom row: (j) left ink on L, (l) right ink on R, (k) centred
    xj = L - bottom[0][5]
    xl = R - bottom[2][6]
    fj, fl = xj + bottom[0][3], xl + bottom[2][3]
    fk = 0.5 * (fj + bottom[0][4] + fl) - 0.5 * bottom[1][4]
    xs = [xj, fk - bottom[1][3], xl]
    for i in (2, 1, 0):                  # wide Cp canvas first, under (k)
        rgb, w, h = bottom[i][:3]
        paste(rgb, xs[i], y_ft + BOTTOM_FT - h, w, h)
    for i in range(3):
        fig.text((xs[i] + bottom[i][3]) / FIG_W, 1 - (y_ft - 0.10) / fig_h,
                 letter(k), ha="left", va="bottom", fontsize=PT)
        k += 1

    # omega_z bar over (j)
    cax = fig.add_axes(box(fj, y_cbar, bottom[0][4], CBAR_H))
    cax.imshow(np.linspace(-1, 1, 512).reshape(1, -1), aspect="auto",
               cmap="RdBu_r", extent=[-10, 10, 0, 1])
    cax.set_yticks([])
    cax.set_xticks([-10, -5, 0, 5, 10])
    cax.set_xticklabels([r"$-10$", r"$-5$", r"$0$", r"$5$", r"$10$"])
    cax.tick_params(axis="x", direction="out", length=4, width=0.8,
                    labelsize=PT, pad=3)
    for sp in cax.spines.values():
        sp.set_linewidth(0.8)
    cax.set_xlabel(r"$\omega_z$", fontsize=PT, labelpad=2)

    for ext in ("png", "pdf"):
        # the exact canvas: margins are built in (MARG left/right of the ink);
        # a tight box would also take in the bottom canvases' blank margins
        fig.savefig(f"{OUT}.{ext}", dpi=600, facecolor="white")
        print("saved:", f"{OUT}.{ext}")
    print(f"canvas {FIG_W:.2f} x {fig_h:.2f} in")


if __name__ == "__main__":
    main()
