#!/usr/bin/env python3
"""Computational-domain schematic, in the visual style of figure1_desired_format.

Geometry / numbers are unchanged from schematic_VIV_attachhh:  20D x 70D domain,
32D upstream and 38D downstream of the cylinder axis, cylinder + attached
splitter plate drawn oversized so that D, t_i and L stay legible.

Proportions follow the `-1_wide` revision (domain aspect ~2.2:1), not the
narrower first pass.

Revision -- requested changes to the `-1_wide` figure
-----------------------------------------------------
1. L dimension arrow and its label are black; the figure is now fully
   monochrome.
2. The column of inflow arrows is replaced by ONE arrow at mid-height, labelled
   U_inlet.
3. The words `inlet` and `outlet` are gone. The outlet boundary carries its
   actual condition instead, dp/dx = dp/dy = 0, set along the right edge.
4. The long x and y axis arrows are gone, replaced by a small coordinate-system
   indicator inside the top-left corner of the domain.
5. The label C(0.2, 0.2) is removed.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

# ----- global style: Times-like serif for both text and math -----
# STIX, as in the mesh / vorticity panels of the composite figure
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral"],
    "mathtext.fontset": "stix",
    "axes.linewidth": 0.8,
})
# the composite shrinks this schematic by ~0.55; FS / LW enlarge text and lines
# so they print at the size of the neighbouring panels' text and frames
FS = 1.6
LW = 1.7

BLACK = "black"

fig, ax = plt.subplots(figsize=(11.5, 5.4))

# ---------------- domain ----------------
DX0, DX1, DY0, DY1 = 0.0, 12.0, 0.0, 5.5
ax.add_patch(Rectangle((DX0, DY0), DX1 - DX0, DY1 - DY0,
                       fill=False, edgecolor=BLACK, linewidth=1.0 * LW))

# ---------------- body: cylinder + splitter plate ----------------
# the domain is 32D upstream + 38D downstream of the cylinder axis, so the body
# sits at 32/70 of the length and at mid-height
UPSTREAM_D, DOWNSTREAM_D, WIDTH_D = 32.0, 38.0, 20.0
LENGTH_D = UPSTREAM_D + DOWNSTREAM_D
cx = DX0 + (DX1 - DX0) * UPSTREAM_D / LENGTH_D
cy, r = 0.5 * (DY0 + DY1), 0.40
plate_x1, half_t = cx + 2.04, 0.10
# white fill so the circle masks the plate's hidden left edge -> clean outline
ax.add_patch(Rectangle((cx, cy - half_t), plate_x1 - cx, 2 * half_t,
                       facecolor="white", edgecolor=BLACK, linewidth=1.0 * LW,
                       zorder=3))
ax.add_patch(Circle((cx, cy), r, facecolor="white", edgecolor=BLACK,
                    linewidth=1.0 * LW, zorder=4))


# ---------------- helpers ----------------
def single_arrow(x0, y0, x1, y1, color=BLACK, lw=0.9 * LW, scale=8):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                 mutation_scale=scale * LW, lw=lw, color=color, shrinkA=0, shrinkB=0))


def dim_line(x0, y0, x1, y1, color=BLACK, dashed=True, scale=8, lw=0.9 * LW):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="<|-|>",
                 mutation_scale=scale * LW, lw=lw, color=color, shrinkA=0, shrinkB=0,
                 linestyle="--" if dashed else "-"))


def txt(x, y, s, color=BLACK, size=17, ha="center", va="center", rot=0):
    ax.text(x, y, s, color=color, fontsize=size * FS, ha=ha, va=va, rotation=rot)


# ---------------- coordinate-system indicator (inside, top-left) ----------
# replaces the full-length x / y axis arrows of the previous revision
ox, oy, arm = 0.62, 4.10, 0.52
single_arrow(ox, oy, ox + arm, oy, lw=1.0 * LW, scale=7)      # x
single_arrow(ox, oy, ox, oy + arm, lw=1.0 * LW, scale=7)      # y
txt(ox + arm + 0.26, oy, r"$x$", size=17)
txt(ox, oy + arm + 0.32, r"$y$", size=17)

# ---------------- inlet ----------------
# one arrow at mid-height, in place of the former column of arrows
single_arrow(-1.85, cy, DX0, cy, lw=1.3 * LW, scale=11)
txt(-0.95, cy + 0.42, r"$\mathrm{U}_{\mathit{inlet}}$", size=19)

# ---------------- outlet: zero pressure gradient ----------------
# stacked on two lines and set horizontally, as the boundary labels in
# figure1_desired_format are -- not rotated along the edge
ax.text(DX1 + 0.28, cy,
        "$\\partial p/\\partial x = 0$\n$\\partial p/\\partial y = 0$",
        color=BLACK, fontsize=17 * FS, ha="left", va="center", linespacing=1.7)

# ---------------- domain width ----------------
# just clear of the inflow arrow's tail (x = -1.15), so the single arrow does
# not leave a gap between the dimension and the domain
dim_line(-2.20, DY0, -2.20, DY1)
txt(-2.55, cy, r"$20\mathit{D}$", size=18, rot=90)

# ---------------- body labels & dimensions ----------------
# D : cylinder diameter, with thin extension lines off the tangent points
d_x = cx - r - 0.34
for sgn in (+1, -1):
    ax.plot([cx - r * 0.55, d_x - 0.06], [cy + sgn * r, cy + sgn * r],
            color=BLACK, lw=0.6 * LW, zorder=5)
dim_line(d_x, cy - r, d_x, cy + r, dashed=False, scale=6)
txt(d_x - 0.16, cy, r"$\mathit{D}$", size=18, ha="right")

# h_i : plate thickness
dim_line(plate_x1 + 0.14, cy - half_t, plate_x1 + 0.14, cy + half_t, scale=6)
txt(plate_x1 + 0.36, cy, r"$h_i$", size=17, ha="left")

# L : attachment length, from the cylinder/plate junction to the plate tip
x_join = cx + (r ** 2 - half_t ** 2) ** 0.5
y_L = cy - 0.62
dim_line(x_join, y_L, plate_x1, y_L)
txt((x_join + plate_x1) / 2, y_L - 0.44, r"$\mathit{L}$", size=18)

# ---------------- wall conditions ----------------
# top / bottom walls are slip; the cylinder + flap surface is no-slip
txt(2.4, DY1 - 0.42, "Slip", size=17)
txt(2.4, DY0 + 0.42, "Slip", size=17)
txt((cx + plate_x1) / 2, cy + r + 0.30, "No slip", size=17)

# ---------------- streamwise extents (bottom) ----------------
y_dim = -0.62
ax.plot([cx, cx], [y_dim - 0.13, DY0], color=BLACK, lw=0.6 * LW, ls="--", zorder=2)
dim_line(DX0, y_dim, cx, y_dim)
dim_line(cx, y_dim, DX1, y_dim)
txt((DX0 + cx) / 2, y_dim - 0.46, r"$32\mathit{D}$", size=18)
txt((cx + DX1) / 2, y_dim - 0.46, r"$38\mathit{D}$", size=18)

# ---------------- finish ----------------
ax.set_xlim(-3.0, 14.45)
ax.set_ylim(-1.55, 5.95)
ax.set_aspect("equal")
ax.axis("off")
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
for ext in ("png", "pdf"):
    out = f"{P('/home/iman/publication/paper_figures')}/schematic_fig1_slip.{ext}"
    fig.savefig(out, dpi=600, bbox_inches="tight", facecolor="white")
    print("saved:", out)
