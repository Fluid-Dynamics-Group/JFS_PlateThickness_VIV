#!/usr/bin/env python3
"""Fig. 1 (draft fig1_schematic_mesh_vorticity_tip), revised for JFS.

Same layout: (a) schematic over (h) tip history and (i) mesh deviation;
(b)-(d) meshes, (e)-(g) vorticity at one instant; colour bar below (b)-(g).
Changes asked for:
  * (a) U_inlet -> U_inf, h_i -> h, outlet condition p = 0;
  * L1/L2/L3 -> M1/M2/M3 everywhere;
  * all axes non-dimensional with D = 0.1 m, U_inf = 1 m/s: x/D, y/D (origin
    at the cylinder centre), tU_inf/D, omega_z D/U_inf, Y_tip/D; the
    frequency in the (i) legend as fD/U_inf.
The mesh and vorticity images are the draft's own (crops of
../../figures/mesh_vorticity_tip_L1L2L3_re152_fig2.png, which has no surviving
builder); they are re-axed, not re-computed.  The pixel -> metre maps are read
off that image's tick labels: meshes 2050 px/m, x = 0.2 m at px 683.5,
y = 0.2 m at row 491 (+878 / +1755 for rows 2 / 3); vorticity 965 px/m in x
(x = 0.5 m at px 2881) and 950 px/m in y (y = 0.2 m at row 491).  Each crop
stays 50 px inside the old frame so the old tick marks are not carried over.
(h), (i) are re-plotted from ../data/L*.npz as make_hi_panels.py does.
"""
import numpy as np
from PIL import Image
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
from matplotlib.ticker import AutoMinorLocator

import jfs_style as js

DRAFT = "/home/iman/publication/first_draft_figures_oct24"
SRC = "/home/iman/publication/figures/mesh_vorticity_tip_L1L2L3_re152_fig2.png"
D, U = js.D, js.U
M = ("M1", "M2", "M3")
SRCKEY = {"M1": "L1", "M2": "L2", "M3": "L3"}
CELLS = {"M1": 14375, "M2": 32284, "M3": 72384}
CD_DEV = {"M1": -1.47, "M2": -0.94, "M3": 0.0}       # digitised (make_hi_panels)
COL = {"M1": "#2a78d6", "M2": "#eb6834", "M3": "#1baf7a"}
LS = {"M1": "-", "M2": "--", "M3": "-."}
WIN = (20.0, 40.0)
ROW_OFF = (0, 878, 1755)
CUT = 50                                             # px inside the old frame
WZ = 3.5                                             # 35 1/s * D / U

# pixel frames of the draft panels (inner edge of the 8 px frame lines)
MESH_C, VOR_C = (446, 2115), (2462, 4131)
ROWS = (257, 721)


def px_to(kind, c, r, row):
    if kind == "mesh":
        x = 0.2 + (c - 683.5) / 2050.0
        y = 0.2 - (r - 491 - ROW_OFF[row]) / 2050.0
    else:
        x = 0.5 + (c - 2881) / 965.0
        y = 0.2 - (r - 491 - ROW_OFF[row]) / 950.0
    return (x - 0.2) / D, (y - 0.2) / D


def crop(src, kind, row):
    c0, c1 = MESH_C if kind == "mesh" else VOR_C
    r0, r1 = ROWS[0] + ROW_OFF[row] + CUT, ROWS[1] + ROW_OFF[row] - CUT
    c0, c1 = c0 + CUT, c1 - CUT
    img = src[r0:r1 + 1, c0:c1 + 1]
    x0, y1 = px_to(kind, c0 - 0.5, r0 - 0.5, row)
    x1, y0 = px_to(kind, c1 + 0.5, r1 + 0.5, row)
    return img, (x0, x1, y0, y1)


# ------------------------------------------------------------- schematic
def schematic(ax):
    lw, fs = 0.6, js.PT
    DX0, DX1, DY0, DY1 = 0.0, 12.0, 0.0, 5.5
    ax.add_patch(Rectangle((DX0, DY0), DX1 - DX0, DY1 - DY0, fill=False,
                           ec="black", lw=lw))
    cx = DX1 * 32.0 / 70.0
    cy, r = 0.5 * DY1, 0.40
    px1, ht = cx + 2.04, 0.10
    ax.add_patch(Rectangle((cx, cy - ht), px1 - cx, 2 * ht, fc="white",
                           ec="black", lw=lw, zorder=3))
    ax.add_patch(Circle((cx, cy), r, fc="white", ec="black", lw=lw, zorder=4))

    def arrow(x0, y0, x1, y1, style="-|>", ls="-", ms=5, w=0.5):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style,
                                     mutation_scale=ms, lw=w, color="black",
                                     shrinkA=0, shrinkB=0, linestyle=ls))

    def dim(x0, y0, x1, y1, dashed=True, ms=4):
        arrow(x0, y0, x1, y1, "<|-|>", "--" if dashed else "-", ms, 0.45)

    def txt(x, y, s, **kw):
        ax.text(x, y, s, fontsize=fs, ha=kw.pop("ha", "center"),
                va=kw.pop("va", "center"), **kw)

    ox, oy, arm = 0.62, 4.10, 0.52
    arrow(ox, oy, ox + arm, oy, ms=4)
    arrow(ox, oy, ox, oy + arm, ms=4)
    txt(ox + arm + 0.28, oy, r"$x$")
    txt(ox, oy + arm + 0.32, r"$y$")
    arrow(-1.85, cy, DX0, cy, ms=6, w=0.7)
    txt(-0.95, cy + 0.45, r"$U_\infty$")
    txt(DX1 + 0.25, cy, r"$p = 0$", ha="left")
    dim(-2.20, DY0, -2.20, DY1)
    txt(-2.55, cy, r"$20D$", rotation=90)
    d_x = cx - r - 0.34
    for s in (1, -1):
        ax.plot([cx - r * 0.55, d_x - 0.06], [cy + s * r] * 2, color="black",
                lw=0.35, zorder=5)
    dim(d_x, cy - r, d_x, cy + r, dashed=False, ms=3)
    txt(d_x - 0.16, cy, r"$D$", ha="right")
    dim(px1 + 0.14, cy - ht, px1 + 0.14, cy + ht, ms=2.5)
    txt(px1 + 0.36, cy, r"$h$", ha="left")
    xj = cx + (r ** 2 - ht ** 2) ** 0.5
    dim(xj, cy - 0.62, px1, cy - 0.62)
    txt((xj + px1) / 2, cy - 1.0, r"$L$")
    txt(2.4, DY1 - 0.42, "Slip")
    txt(2.4, DY0 + 0.42, "Slip")
    txt((cx + px1) / 2, cy + r + 0.32, "No slip")
    yd = -0.62
    ax.plot([cx, cx], [yd - 0.13, DY0], color="black", lw=0.35, ls="--")
    dim(DX0, yd, cx, yd)
    dim(cx, yd, DX1, yd)
    txt(cx / 2, yd - 0.46, r"$32D$")
    txt((cx + DX1) / 2, yd - 0.46, r"$38D$")
    ax.set_xlim(-3.0, 13.9)
    ax.set_ylim(-1.35, 5.75)
    ax.set_aspect("equal")
    ax.axis("off")


# ------------------------------------------------------------ (h), (i)
def freq(t, u):
    u = u - u.mean()
    i = np.where((u[:-1] < 0) & (u[1:] >= 0))[0]
    tc = t[i] - u[i] * (t[i + 1] - t[i]) / (u[i + 1] - u[i])
    return (len(tc) - 1) / (tc[-1] - tc[0])


def load():
    data, st = {}, {}
    for k in M:
        d = np.load(f"{DRAFT}/data/{SRCKEY[k]}.npz")
        t, uy = d["t"], d["uy"]
        data[k] = (t, uy)
        m = (t >= WIN[0]) & (t <= WIN[1])
        st[k] = (0.5 * np.ptp(uy[m]), freq(t[m], uy[m]))
    ref = st["M3"]
    dev = {k: (100 * (st[k][0] / ref[0] - 1), CD_DEV[k],
               100 * (st[k][1] / ref[1] - 1)) for k in M}
    return data, dev


def panel_h(ax, data):
    for k in M:
        t, uy = data[k]
        m = (t >= 23.9) & (t <= 28.1)
        ax.plot(t[m] * U / D, uy[m] / D, color=COL[k], ls=LS[k], lw=js.LW,
                label=k)
    ax.set_xlim(240, 280)
    ax.set_ylim(-1.0, 1.65)
    ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8])
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: js.minus(round(v, 1), "{:g}")))
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_xlabel(r"$tU_\infty/D$")
    ax.set_ylabel(r"$Y_\mathrm{tip}/D$")
    ax.legend(loc="upper center", ncol=3, handlelength=1.3, columnspacing=0.5,
              handletextpad=0.25, borderaxespad=0.15)


def panel_i(ax, dev):
    x = np.arange(3)
    ax.axhline(0, color="0.6", lw=0.5, zorder=1)
    for j, lab, c, mk, ls in ((0, r"$Y_{\mathrm{tip,max}}/D$", "black", "o", "-"),
                              (1, r"$\overline{C}_D$", "#7b3294", "s", "--"),
                              (2, r"$fD/U_\infty$", "#a6611a", "^", "-.")):
        ax.plot(x, [dev[k][j] for k in M], color=c, ls=ls, lw=js.LW,
                marker=mk, ms=js.MS, label=lab, zorder=3)
    ax.set_xticks(x, [f"{k}\n{CELLS[k] / 1e3:.1f}" for k in M])
    ax.set_xlim(-0.35, 2.35)
    ax.set_ylim(-5.6, 4.6)               # headroom above 0 for the legend
    ax.set_yticks([-4, -2, 0])
    ax.yaxis.set_major_formatter(plt.FuncFormatter(
        lambda v, _: js.minus(v, "{:g}")))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(axis="x", which="both", top=False)
    ax.set_xlabel(r"Cells ($\times 10^3$)")
    ax.set_ylabel("Deviation from M3 (%)")
    h, l = ax.get_legend_handles_labels()
    o = [0, 2, 1]                        # columns: (Y_tip, fD/U), (C_D)
    ax.legend([h[k] for k in o], [l[k] for k in o], loc="upper left", ncol=2,
              handlelength=1.2, handletextpad=0.2, columnspacing=0.4,
              labelspacing=0.2, borderaxespad=0.15, borderpad=0.2)


# ---------------------------------------------------------------- figure
def main():
    src = np.asarray(Image.open(SRC).convert("RGB"))
    W = js.W2
    # columns, inches
    LC_W = 3.10                            # left column (schematic, h, i)
    MX, MW = 3.55, 1.72                    # mesh column frame x, width
    VX, VW = 5.68, 1.75                    # vorticity column frame x, width
    T, CAP, XL = 0.04, 0.16, 0.30
    mesh = [crop(src, "mesh", r) for r in range(3)]
    vor = [crop(src, "vor", r) for r in range(3)]
    ex_m, ex_v = mesh[0][1], vor[0][1]
    mh = MW * (ex_m[3] - ex_m[2]) / (ex_m[1] - ex_m[0])
    vh = VW * (ex_v[3] - ex_v[2]) / (ex_v[1] - ex_v[0])
    rh = max(mh, vh)
    sh = LC_W * 7.10 / 16.9                 # schematic height
    HI_H = 1.10                             # (h), (i) frame height
    H = T + CAP + sh + 0.34 + HI_H + 0.42
    # image rows spread over the left column's height, colour bar at the foot
    y_cb = H - 0.30 - 0.07
    y_end = y_cb - 0.06 - XL
    RG = (y_end - T - 3 * (CAP + rh)) / 2
    fig = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    # (a) schematic
    a = fig.add_axes(box(0.0, T + CAP, LC_W, sh))
    schematic(a)
    js.letter(a, "(a)", dy=0)
    # (h), (i)
    data, dev = load()
    y_hi = T + CAP + sh + 0.34
    ah = fig.add_axes(box(0.40, y_hi, 1.22, HI_H))
    ai = fig.add_axes(box(2.12, y_hi, 0.98, HI_H))
    panel_h(ah, data)
    panel_i(ai, dev)
    js.letter(ah, "(h)", dy=2)
    js.letter(ai, "(i)", dy=2)

    for r in range(3):
        y = T + CAP + r * (CAP + rh + RG)
        img, ex = mesh[r]
        am = fig.add_axes(box(MX, y + (rh - mh) / 2, MW, mh))
        am.imshow(img, extent=ex, interpolation="lanczos", aspect="auto",
                  rasterized=True)
        am.set_xlim(ex[0], ex[1])
        am.set_ylim(ex[2], ex[3])
        am.set_xticks([0, 2, 4, 6])
        am.set_yticks([-1, 0, 1])
        am.yaxis.set_major_formatter(plt.FuncFormatter(
            lambda v, _: js.minus(v, "{:g}")))
        am.set_ylabel(r"$y/D$", labelpad=1)
        js.letter(am, f"({'bcd'[r]})  {M[r]}: "
                  f"{CELLS[M[r]]:,}".replace(",", " ") + " cells", dy=1.5)
        img, ex = vor[r]
        av = fig.add_axes(box(VX, y + (rh - vh) / 2, VW, vh))
        av.imshow(img, extent=ex, interpolation="lanczos", aspect="auto",
                  rasterized=True)
        av.set_xlim(ex[0], ex[1])
        av.set_ylim(ex[2], ex[3])
        av.set_xticks([0, 5, 10, 15])
        av.set_yticks([-2, 0, 2])
        av.yaxis.set_major_formatter(plt.FuncFormatter(
            lambda v, _: js.minus(v, "{:g}")))
        av.set_ylabel(r"$y/D$", labelpad=1)
        js.letter(av, f"({'efg'[r]})  {M[r]},  $tU_\\infty/D = 250$", dy=1.5)
        if r == 2:
            am.set_xlabel(r"$x/D$")
            av.set_xlabel(r"$x/D$")
        else:
            am.set_xticklabels([])
            av.set_xticklabels([])

    # colour bar: the draft's own discrete strip, re-labelled
    strip = src[2866:2944, 447:4131]
    cw = VX + VW - MX - 0.10
    js.hbar(fig, box(MX, y_cb, cw, 0.07), None, WZ, r"$\omega_z D/U_\infty$",
            ticks=[-3.5, -1.75, 0, 1.75, 3.5], image=strip)
    js.save(fig, "fig1_schematic_mesh_vorticity_tip")


if __name__ == "__main__":
    main()
