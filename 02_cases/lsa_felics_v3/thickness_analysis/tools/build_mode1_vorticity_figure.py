"""Assemble figures/mode1_vorticity.png from the Tecplot exports.

Nothing is re-plotted here: every panel is a crop of <case>/vorticityz/
vorticity_real_range.jpeg, and the colour bar is the gradient strip lifted out of
the cylinder case's Tecplot legend, turned on its side and re-labelled.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

from PIL import Image, ImageDraw, ImageFont
import numpy as np
import os

BASE = P("/home/iman/FELICS/FELiCS/workDir/thickness_analysis")
OUT = os.path.join(BASE, "figures", "mode1_vorticity.png")
FONT_PATH = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"

# Body centreline, on-screen diameter and nose position, measured per export:
# the Tecplot views are not framed identically, so every panel is cropped and
# rescaled relative to its own body.
GEOM = {
    'cylinder': dict(cy=543.5, D=48, x0=10),
    'thin':     dict(cy=558.0, D=47, x0=11),
    't0.1D':    dict(cy=505.5, D=52, x0=10),
    't0.2D':    dict(cy=667.5, D=48, x0=9),
    't0.3D':    dict(cy=613.5, D=48, x0=8),
    't0.4D':    dict(cy=627.0, D=45, x0=9),
    't0.5D':    dict(cy=699.0, D=49, x0=8),
    't0.6D':    dict(cy=561.5, D=46, x0=19),
    't0.7D':    dict(cy=714.0, D=51, x0=17),
    't0.775D':  dict(cy=524.0, D=49, x0=11),
    't0.8D':    dict(cy=653.0, D=51, x0=10),
    'full_D':   dict(cy=593.5, D=52, x0=13),
}
LABEL = {
    'cylinder': "Bare cylinder",
    'thin':     "Thin plate",
    't0.1D':    "h/D = 0.1",
    't0.2D':    "h/D = 0.2",
    't0.3D':    "h/D = 0.3",
    't0.4D':    "h/D = 0.4",
    't0.5D':    "h/D = 0.5",
    't0.6D':    "h/D = 0.6",
    't0.7D':    "h/D = 0.7",
    't0.775D':  "h/D = 0.775",
    't0.8D':    "h/D = 0.8",
    'full_D':   "h/D = 1.0",
}
COLUMNS = [
    ['cylinder', 'thin', 't0.1D', 't0.2D'],
    ['t0.3D', 't0.4D', 't0.5D', 't0.6D'],
    ['t0.7D', 't0.775D', 't0.8D', 'full_D'],
]

# Colour-bar tick values, exactly the levels Tecplot printed in the cylinder
# legend: the range split into seven equal bands.
CBAR_TICKS = ["\u22122", "\u22121", "0", "1", "2"]
CBAR_TITLE = ("\u03c9", "z", " (\u00d710\u207b\u2074)")   # omega sub z, scaled

D_OUT = 48                      # output pixels per cylinder diameter (native)
HALF_H = 2.5                    # panel half-height, in D
SPAN_X = 19.5                   # panel width downstream of the nose, in D
LEAD = 0.15                     # margin upstream of the nose, in D
PANEL_W = int(round((SPAN_X + LEAD) * D_OUT))
PANEL_H = int(round(2 * HALF_H * D_OUT))

# Text in the figure is sized to match the article's caption type. Measured off
# sample_publication.png: a caption numeral is 10 px tall where the text block is
# 668 px wide, so a numeral must be this fraction of the figure width when the
# figure is included at \textwidth.
CAPTION_DIGIT_PER_WIDTH = 10.0 / 668.0

SOFTEN = 1.00                   # 1.0 = Tecplot colours untouched; < 1 damps them
FIELD_BG = np.array([245, 245, 245])
BG = (255, 255, 255)
FRAME = (120, 120, 120)


def soften(arr):
    """Damp colour intensity towards the background, leaving the black body
    outline and the plain background untouched."""
    out = FIELD_BG + (arr.astype(float) - FIELD_BG) * SOFTEN
    keep = arr.max(2) < 110                      # body outline stays black
    out[keep] = arr[keep]
    return np.clip(out, 0, 255).astype(np.uint8)


def crop_panel(case):
    g = GEOM[case]
    D, cy, x0 = g['D'], g['cy'], g['x0']
    im = Image.open(os.path.join(BASE, case, "vorticityz", "vorticity_real_range.jpeg")).convert("RGB")
    left = x0 - LEAD * D
    right = left + (SPAN_X + LEAD) * D
    if right > 1036:
        left -= right - 1036
        right = 1036
    left = max(left, 7)
    box = (int(round(left)), int(round(cy - HALF_H * D)),
           int(round(right)), int(round(cy + HALF_H * D)))
    im = im.crop(box).resize((PANEL_W, PANEL_H), Image.LANCZOS)
    return Image.fromarray(soften(np.asarray(im)))


def legend_gradient():
    """The colour strip out of the cylinder case's Tecplot legend, top (+2e-4)
    first, as a list of RGB rows."""
    a = np.asarray(Image.open(
        os.path.join(BASE, "cylinder", "vorticityz", "vorticity_real_range.jpeg")
    ).convert("RGB")).astype(int)
    grad = np.median(a[98:287, 18:33], axis=1)

    # Tecplot draws a thin dark rule at every contour level inside the legend;
    # those rows would show up as black stripes once the strip is laid on its
    # side, so they are detected and interpolated over.
    lum = grad.mean(1)
    smooth = np.array([np.median(lum[max(0, i - 5):i + 6]) for i in range(len(lum))])
    bad = lum < smooth - 4
    bad = bad | np.roll(bad, 1) | np.roll(bad, -1) | np.roll(bad, 2) | np.roll(bad, -2)
    good = np.nonzero(~bad)[0]
    idx = np.arange(len(lum))
    return np.stack([np.interp(idx, good, grad[good, c]) for c in range(3)], axis=1)


def digit_height(img):
    """Height in pixels of the numerals inside a cropped Tecplot legend."""
    a = np.asarray(img.convert("L"))
    text = a[6:-6, 60:-9]
    rows = np.nonzero((text < 100).any(1))[0]
    runs, start, prev = [], rows[0], rows[0]
    for r in rows[1:]:
        if r - prev > 2:
            runs.append(prev - start + 1)
            start = r
        prev = r
    runs.append(prev - start + 1)
    return int(np.median(runs))


def font_for_digit_height(target):
    best, best_err = None, 1e9
    for size in range(8, 160):
        f = ImageFont.truetype(FONT_PATH, size)
        box = f.getbbox("0002")
        err = abs((box[3] - box[1]) - target)
        if err < best_err:
            best, best_err = f, err
    return best


# One text size for the whole figure, taken from the Tecplot legend's own
# numerals so that nothing in the figure is typeset larger or smaller.
MARGIN = 30
GAP_X = 28
GAP_Y = 22

# The figure width is set by the panels alone, so the caption-matched text size
# can be resolved before the rest of the layout.
W = 2 * MARGIN + 3 * PANEL_W + 2 * GAP_X
font = font_for_digit_height(CAPTION_DIGIT_PER_WIDTH * W)

LAB_H = font.getbbox("Ag")[3] - font.getbbox("Ag")[1]
LAB_PAD = int(round(0.22 * LAB_H))
LAB_BAND = LAB_H + 2 * LAB_PAD
CELL_W = PANEL_W
CELL_H = PANEL_H + LAB_BAND

BAR_W = 2 * CELL_W + GAP_X
BAR_H = int(round(1.1 * LAB_H))
TICK_LEN = int(round(0.35 * LAB_H))
BAR_TOP_GAP = int(round(0.7 * LAB_H))
BAR_BLOCK_H = LAB_BAND + BAR_H + TICK_LEN + LAB_BAND

H = 2 * MARGIN + 4 * CELL_H + 3 * GAP_Y + BAR_TOP_GAP + BAR_BLOCK_H

fig = Image.new("RGB", (W, H), BG)
draw = ImageDraw.Draw(fig)

for ci, col in enumerate(COLUMNS):
    for ri, case in enumerate(col):
        cx = MARGIN + ci * (CELL_W + GAP_X)
        cyy = MARGIN + ri * (CELL_H + GAP_Y)
        draw.text((cx, cyy + LAB_PAD), LABEL[case], font=font, fill=(0, 0, 0), anchor="lt")
        py = cyy + LAB_BAND
        fig.paste(crop_panel(case), (cx, py))
        draw.rectangle([cx, py, cx + PANEL_W - 1, py + PANEL_H - 1], outline=FRAME, width=1)

# Horizontal colour bar, centred under the grid.
grad = soften(legend_gradient()[::-1][None, :, :].astype(np.uint8))   # -2e-4 on the left
bar = Image.fromarray(grad).resize((BAR_W, BAR_H), Image.LANCZOS)
bar_x = (W - BAR_W) // 2
bar_y = MARGIN + 4 * CELL_H + 3 * GAP_Y + BAR_TOP_GAP + LAB_BAND

# Colour-bar title, set as omega-sub-z rather than the raw Tecplot variable name.
sub_font = ImageFont.truetype(FONT_PATH, max(8, int(round(font.size * 0.68))))
head, sub, tail = CBAR_TITLE
title_w = (draw.textlength(head, font=font)
           + draw.textlength(sub, font=sub_font)
           + draw.textlength(tail, font=font))
tx = W // 2 - title_w / 2
ty = bar_y - int(round(0.45 * LAB_H))
draw.text((tx, ty), head, font=font, fill=(0, 0, 0), anchor="ls")
tx += draw.textlength(head, font=font)
draw.text((tx, ty + 0.22 * LAB_H), sub, font=sub_font, fill=(0, 0, 0), anchor="ls")
tx += draw.textlength(sub, font=sub_font)
draw.text((tx, ty), tail, font=font, fill=(0, 0, 0), anchor="ls")
fig.paste(bar, (bar_x, bar_y))
draw.rectangle([bar_x, bar_y, bar_x + BAR_W - 1, bar_y + BAR_H - 1], outline=(0, 0, 0), width=1)

for i, text in enumerate(CBAR_TICKS):
    tx = bar_x + int(round(i * (BAR_W - 1) / (len(CBAR_TICKS) - 1)))
    draw.line([tx, bar_y + BAR_H, tx, bar_y + BAR_H + TICK_LEN], fill=(0, 0, 0), width=2)
    anchor = "lt" if i == 0 else ("rt" if i == len(CBAR_TICKS) - 1 else "mt")
    draw.text((tx, bar_y + BAR_H + TICK_LEN + LAB_PAD), text, font=font, fill=(0, 0, 0), anchor=anchor)

fig.save(OUT, dpi=(300, 300))
print("wrote", OUT, fig.size, "panel", PANEL_W, "x", PANEL_H, "bar", BAR_W, "x", BAR_H)
