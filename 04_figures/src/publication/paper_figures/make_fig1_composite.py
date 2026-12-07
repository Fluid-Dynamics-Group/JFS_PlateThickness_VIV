#!/usr/bin/env python3
"""Figure 1 composite: schematic | meshes | vorticity | (tip trace, deviation).

Inputs
  schematic_fig1_slip.png          (make_schematic_fig1.py, 600 dpi)
  ../figures/fig1_panels_b-g_source_meshes_vorticity.png   (600 dpi)

Everything is assembled on one 600-dpi pixel canvas at the native scale of the
fig2 PNG, so the fig2 panels are never resampled except the (g)/(h) column.
All columns share the same top (panel-letter row) and bottom edge.

Panels are relabelled column-major:
  (a) schematic, (b)-(d) meshes L1-L3, (e)-(g) vorticity L1-L3,
  (h) tip displacement, (i) deviation from L3.
The old fig2 letters are whited out and redrawn in STIXGeneral (the fig2 font,
14.9 pt, matched from glyph widths).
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

HERE = P("/home/iman/publication/paper_figures")
FIG2 = P("/home/iman/publication/figures/fig1_panels_b-g_source_meshes_vorticity.png")
SCHEM = f"{HERE}/schematic_fig1_slip.png"
DPI = 600
LABEL_PT = 14.9          # fig2 panel-letter size (STIXGeneral)
GAP = 150                # px between columns
MARGIN = 60              # px white margin around the whole figure (0.1 in)
WHITE = 255


def load_rgb(path):
    im = Image.open(path)
    if im.mode == "RGBA":
        bg = Image.new("RGB", im.size, (255, 255, 255))
        bg.paste(im, mask=im.split()[3])
        im = bg
    return np.asarray(im.convert("RGB")).copy()


def autocrop(a, thr=245):
    nw = (a < thr).any(2)
    r, c = np.where(nw.any(1))[0], np.where(nw.any(0))[0]
    return a[r[0]:r[-1] + 1, c[0]:c[-1] + 1]


def resize(a, h):
    w = round(a.shape[1] * h / a.shape[0])
    return np.asarray(Image.fromarray(a).resize((w, h), Image.LANCZOS))


f2 = load_rgb(FIG2)

# ---- top block of fig2: meshes + vorticity + shared colour bar -------------
X0 = 40
top = f2[120:3239, X0:4195].copy()
H = top.shape[0]                              # canvas height
TITLE_TOP = 0                                 # title rows start at y = 120
title_rows = [(120, 229), (998, 1106), (1876, 1984)]
for y0, y1 in title_rows:                     # white out old (a)..(f)
    top[max(0, y0 - 126):y1 - 114, 440 - X0:605 - X0] = WHITE
    top[max(0, y0 - 126):y1 - 114, 2455 - X0:2610 - X0] = WHITE

# ---- left column: schematic on top, (h)/(i) side by side below ------------
# (h)/(i) are re-plotted (make_hi_panels.py) at their final pixel size so their
# text matches the mesh panels; the column width is still set from the fig2
# (g)/(h) strip aspect so the schematic keeps the size it had before
from make_hi_panels import render as render_hi
GH_ASPECT = (5075 - 3318) / (4195 - 40)       # height / width of fig2 strip
sch = autocrop(load_rgb(SCHEM))
BAND = 229 - 120 + 40                         # panel-letter row + clearance
VGAP = 110                                    # schematic -> (h)/(i) row
# one width Wl for both, chosen so BAND + schematic + VGAP + row = H exactly
Wl = round((H - BAND - VGAP) / (sch.shape[0] / sch.shape[1] + GH_ASPECT))
sch = resize(sch, round(Wl * sch.shape[0] / sch.shape[1]))
gh_h = H - BAND - VGAP - sch.shape[0]
ghs, xh_frame, xi_frame = render_hi(Wl, gh_h)
col1 = np.full((H, Wl, 3), WHITE, np.uint8)
col1[BAND:BAND + sch.shape[0], (Wl - sch.shape[1]) // 2:][:, :sch.shape[1]] = sch
gh_top = H - gh_h
col1[gh_top:] = ghs

# ---- assemble ---------------------------------------------------------------
x1 = 0
x2 = x1 + Wl + GAP
W = x2 + top.shape[1]
canvas = np.full((H, W, 3), WHITE, np.uint8)
canvas[:, x1:x1 + Wl] = col1
canvas[:, x2:x2 + top.shape[1]] = top

fig = plt.figure(figsize=((W + 2 * MARGIN) / DPI, (H + 2 * MARGIN) / DPI), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1])
ax.imshow(canvas, extent=(0, W, H, 0), interpolation="none")
ax.set_xlim(-MARGIN, W + MARGIN)
ax.set_ylim(H + MARGIN, -MARGIN)
ax.axis("off")


def label(x, y, s):
    ax.text(x, y, s, fontsize=LABEL_PT, family="STIXGeneral",
            ha="left", va="top")


label(x1 + 10, TITLE_TOP, "(a)")
for (y0, _), lm, lv in zip(title_rows, "bcd", "efg"):
    label(x2 + 447 - X0, y0 - 120, f"({lm})")
    label(x2 + 2464 - X0, y0 - 120, f"({lv})")
label(x1 + xh_frame + 10, gh_top, "(h)")
label(x1 + xi_frame + 10, gh_top, "(i)")

for ext in ("png", "pdf"):
    out = f"{HERE}/fig1_schematic_mesh_vorticity_tip.{ext}"
    fig.savefig(out, dpi=DPI, facecolor="white")
    print("saved:", out, f"({(W + 2 * MARGIN) / DPI:.2f} x {(H + 2 * MARGIN) / DPI:.2f} in)")
