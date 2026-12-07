#!/usr/bin/env python3
"""Thin-plate panel of fig3_panels_a-i_source_tecplot.jpg with the V_1u, V_2u and S name
tags and the built-in omega_z key removed (Fig. 3; the stable point is defined in panel (a) instead).

Only the pixels under those three tags -- the boxed name, its leader and, for
V_1u / V_2u, the marker -- are replaced, by the SAME field: the ParaView export
the panel was built from (bubble_streams_final/thin_vorticity_streamlines.jpeg)
resampled by make_wake_grid.panel_image() onto this panel's own frame.  The
frame was fitted to the published panel (cylinder centre and px/D found by
minimising the mean |difference| over a tag-free strip; residual 5.9/255, the
JPEG noise).  Everything else -- the S diamond, the caption box, the omega_z
key, the outline, the streamlines -- is the published pixels.
Writes thin_panel_nolabels.png (1851 x 748, the source panel's size).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import sys
import numpy as np
from PIL import Image
from scipy import ndimage

sys.path.insert(0, P("/home/iman/publication/bubble_streams_final"))
sys.argv = [sys.argv[0], "--noylabels", "--nokey"]
import make_wake_grid as w                                  # noqa: E402

SRC = P("/home/iman/publication/fig3_panels_a-i_source_tecplot.jpg")
BOX = (9, 1180, 1860, 1928)                  # the thin panel in the source
CX, DPX, CY = 154.5, 232.0, 373.5            # fitted frame (see docstring)
# tags to remove, (x0, x1, y0, y1) in x/D, y/D
TAGS = [(1.33, 2.08, 0.28, 1.52),            # V_1u: box, leader, square
        (3.80, 4.55, 0.06, 0.86),            # V_2u: box, leader, triangle
        (4.78, 5.20, 0.14, 0.86)]            # S: box and leader (diamond kept)

P = np.asarray(Image.open(SRC).convert("RGB").crop(BOX)).astype(float)
H, W = P.shape[:2]
w.D_PX, w.TW, w.TH = DPX, W, H
w.XL, w.XR = -CX / DPX, (W - CX) / DPX
w.YT, w.YB = CY / DPX, -(H - CY) / DPX
clean, _ = w.panel_image("thin")
clean = clean.astype(float)

mask = np.zeros((H, W))
for x0, x1, y0, y1 in TAGS:
    u0, u1 = int(CX + x0 * DPX), int(np.ceil(CX + x1 * DPX))
    v0, v1 = int(CY - y1 * DPX), int(np.ceil(CY - y0 * DPX))
    mask[v0:v1, u0:u1] = 1.0
mask = ndimage.gaussian_filter(mask, 1.5)[..., None]     # 3 px feathered seam
out = (1 - mask) * P + mask * clean

# ---- the built-in omega_z key (Fig. 3 carries one colour bar under the grid)
# Box with its grey border: panel px x 1144..1829, y 11..143 (x/D 4.27..7.21,
# y/D 1.00..1.56).  Up to the export edge (x/D 5.54) the clean export is used.
# Beyond it there is no clean source.  Dividing the key's white backing back out
# of the published pixels (fitted opacity 0.910 over x/D 4.3..5.5, residual
# 0.7/255) shows only smooth far field there -- no streamline crosses the box --
# but amplifies the JPEG noise 11x, so the field is taken instead from the
# far field on the two sides it has: up there (y/D > 1) the field barely
# changes along x, so each row continues the clean export's colour at the
# export edge, and towards the bottom of the box it blends (weight rising as
# the square of depth) into the published pixels just below the box, so it
# joins both neighbours without a step.
KX0, KX1, KY0, KY1 = 1144, 1830, 11, 144
X_EDGE = int(round(CX + 5.54 * DPX))
out[KY0:KY1, KX0:X_EDGE] = clean[KY0:KY1, KX0:X_EDGE]
left = out[KY0:KY1, X_EDGE - 4:X_EDGE].mean(1)          # (rows, 3)
below = P[KY1 + 1:KY1 + 3, X_EDGE:KX1].mean(0)          # (cols, 3)
wgt = (np.linspace(0.0, 1.0, KY1 - KY0) ** 2)[:, None, None]
out[KY0:KY1, X_EDGE:KX1] = (left[:, None, :]
                            + wgt * (below[None] - left[-1][None, None]))
Image.fromarray(np.clip(out, 0, 255).astype(np.uint8)).save(
    P("/home/iman/publication/paper_figures/fig3_src/"
    "thin_panel_nolabels.png"))
print("written: thin_panel_nolabels.png")
