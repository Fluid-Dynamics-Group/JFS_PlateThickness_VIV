#!/usr/bin/env python3
"""Thickness-comparison grid of the mean-wake streamline fields.

Every source export is zoomed differently, so the panels cannot simply be
tiled: the cylinder would change size from panel to panel and the plate tips
would not line up.  Instead each image is resampled onto ONE common (x/D, y/D)
window using the per-image calibration in critical_points/geom.json, so the
cylinder has the same diameter and sits at x/D = 0 in every panel, and the
plate tip at x/D ~ 4 falls on the same vertical in all of them.

The no-plate cylinder export is excluded: at the common scale it only reaches
x/D = 3.56, short of the plate tip itself.

Panel (a) on top of the two columns is the x/D-versus-h/D summary of the same
critical points (critical_points_vs_thickness.png).  EVERY wake panel then
carries those points on the field itself, marked with the same symbol, colour
and name as that legend, so any curve in (a) can be read straight onto the
fields it came from and the whole trend is visible twice: as a line and as a
migration across the panels.  Only the upper half is labelled -- the mean wake
is symmetric about y/D = 0, so the lower half carries the mirror images.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys
import json
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
GEOM = json.load(open(os.path.join(HERE, "critical_points", "geom.json")))

# Common window, in cylinder diameters, measured from the cylinder centre.
# The right edge is set by the LAST critical point: the rear stagnation saddle
# S that closes the wake moves downstream with plate thickness (thin 4.97,
# 0.5D 5.33, 0.7D 6.16, 1.0D 7.00), so the frame has to reach past 7.0 for the
# closure of every case to be inside it -- and it must, now that S is marked in
# every panel.  That is past the right edge of several exports; each such panel
# keeps its true scale and is padded to the common frame, with the edge of the
# exported data marked.  No case loses its own closure point this way -- every
# saddle falls inside its own export (the 1.0D export runs to x/D = 7.32).
XL, XR = -0.65, 7.30
# Revision 2026-08-20 (JFM fit): the ordinate window is cut from +-2.00 to
# +-1.60.  Nothing is rescaled by this -- the cylinder stays circular and the
# inches-per-D are untouched; the panels simply stop closer to the wake.  What
# it buys is height: five rows of a 7.95-by-4.00 window are 16.4 in tall next
# to a 12.6 in block, and at that shape LaTeX could only set the figure at 65%
# of the JFM text width, which is where the side margins the user saw came
# from.  At 7.95-by-3.20 the whole page fits the text width.  The upper half
# still carries every critical-point marker (the highest is V_1u at y/D = 0.54)
# and both label bands, and the outermost streamline of the mean wake stays
# below y/D ~ 1.0, so only far-field streamlines are lost.
# Revision 2026-08-23: this pair is no longer a constant.  It is now solved
# for, at the foot of the type-size block below, from the height the page has
# left once panel (a) and the abscissa band have been given the room their
# (caption-size) type needs.  -1.60 .. 1.60 is the widest window the figure
# would ever use; the solver only ever narrows it, and never rescales -- the
# cylinder stays circular and the inches-per-D are untouched.
YT_MAX = 1.60
YB, YT = -YT_MAX, YT_MAX            # provisional; settled below

PAD_RGB = (250, 250, 250)                     # matches the exports' far field

# --ragged: never pad; let each panel stop where its own export stops.
RAGGED = "--ragged" in sys.argv

# --nokey: drop the two explanatory strips under the grid (the colour key and
# the critical-point key) and close up the space they occupied.  For a paper,
# where all of that belongs in the caption rather than inside the artwork.
NOKEY = "--nokey" in sys.argv

# --noylabels: no `y/D` label and no y tick labels on any panel.  The cylinder
# is the same size at x/D = 0 in every panel and sets the scale by itself, so
# the ordinate numbers were a column of digits that told the reader nothing the
# body had not already told them.  This is the build the paper uses, and it
# writes straight into the publication directory under the name the text cites.
NOYL = "--noylabels" in sys.argv
OUT_DIR = P("/home/iman/publication")
OUT_BASE = "wake_thickness_grid_no_ylabels_Ss1"

# --out <stem>: write the paper build somewhere else, under another name.  The
# stem carries no extension -- .pdf, .png and .jpg are all written from it.
if "--out" in sys.argv:
    _stem = os.path.abspath(sys.argv[sys.argv.index("--out") + 1])
    OUT_DIR, OUT_BASE = os.path.split(os.path.splitext(_stem)[0])

D_PX = 240                                    # rendered pixels per diameter

# (tag, panel caption) in order of increasing plate thickness
CASES = [
    ("thin",   "Thin plate"),
    ("0.1D",   r"$h/D = 0.1$"),
    ("0.2D",   r"$h/D = 0.2$"),
    ("0.3D",   r"$h/D = 0.3$"),
    ("0.4D",   r"$h/D = 0.4$"),
    ("0.5D",   r"$h/D = 0.5$"),
    ("0.6D",   r"$h/D = 0.6$"),
    ("0.7D",   r"$h/D = 0.7$"),
    ("0.775D", r"$h/D = 0.775$"),
    ("D",      r"$h/D = 1.0$"),
]
NCOL, NROW = 2, 5


# ---------------------------------------------------------------------------
# Panel (a): the critical-point summary that sits on top of the two columns.
# ---------------------------------------------------------------------------
# The --top-only build of make_critical_points_plot.py: the critical-point
# panel alone, without the circulation panel the text uses.  It is drawn at the
# FULL block width below (TOP_W = block_w), so panel (a) and the two wake
# columns share one pair of edges and nothing has to be rescaled afterwards.
TOP_IMG = (P("/home/iman/publication/vorticity_final/"
           "critical_points_vs_thickness_top.png"))
# Its companion, written by the same run: where panel (a)'s FRAME sits inside
# that raster, in figure fractions.  It is no longer what places the panel --
# see below -- but it is still read, because the two halves of the figure have
# to agree about what the raster contains.
#
# Revision 2026-08-21: panel (a) is placed by its INK, not by its frame.  The
# frame was aligned with the wake columns from 2026-08-20, which put the
# ordinate label and numbers OUTSIDE them, in a strip of their own; the top
# half of the figure therefore started further left than the bottom half and
# read as shifted.  Now the raster is cropped to its ink and pasted across the
# whole page, so `x/D` and the `0 .. 8` sit on the columns' left edge and the
# right end of the abscissa sits on their right edge.  There is no side margin
# left over, which is also why the page is now exactly the block wide.
TOP_FRAME = TOP_IMG.replace(".png", "_frame.json")
TOP_GAP = 0.12                                # inches between (a) and row 1

# ---------------------------------------------------------------------------
# Page geometry and type size.
#
# These are module level because the type sizes are DERIVED from the page
# width, and the panels, the colour key and the critical-point labels all need
# them before main() runs.
#
# The figure is drawn about 13.6 in wide and set in the paper at the JFM text
# width, 382.6 pt = 5.314 in (measured off JFM_first_layout.pdf: the caption of
# figure 2 runs x = 48.0 .. 430.6 on a 493.2 pt page).  Everything therefore
# prints at 0.39x the size it is drawn, which is why the old build's 14 pt
# panel captions came out at 5.5 pt on the page and could not be read.  So the
# sizes below are stated as the size they should have ON THE PAGE and scaled
# up, and they stay right if the drawing width ever changes.
# ---------------------------------------------------------------------------
PANEL_W = 6.15                                # inches, one wake panel
# HGAP 0.15 -> 0.10 on 2026-08-21: the row gap is the cheapest height in the
# figure, and about a third of an inch of it was needed to keep the drawing
# under ASPECT_MAX once panel (a) moved onto the columns.  0.10 in still
# prints as a visible 3 pt channel between the framed rows.
WGAP, HGAP = 0.30, 0.10                       # gaps between panels
BLOCK_W = NCOL * PANEL_W + (NCOL - 1) * WGAP

_FRAME = json.load(open(TOP_FRAME))
FIG_W = BLOCK_W                               # (a)'s ink spans the block
JFM_TEXT_W = 5.3139                           # inches; 382.6 pt
# Tallest the drawing may be, as a multiple of its width, and still set at the
# full text width: a full-page float has about 530 pt of room for artwork above
# a five-line caption, and 530 / 382.6 = 1.385.
ASPECT_MAX = 1.385


def ink_bbox(im, white=250):
    'Box of everything that is not paper, in pixels, as PIL.crop wants it.'
    a = np.asarray(im.convert("RGB")).astype(int).sum(2)
    cols = np.where((a < 3 * white).any(0))[0]
    rows = np.where((a < 3 * white).any(1))[0]
    return int(cols[0]), int(rows[0]), int(cols[-1]) + 1, int(rows[-1]) + 1


def jfm(printed_pt):
    'The size to draw at, so that it prints at `printed_pt` in the paper.'
    return printed_pt * FIG_W / JFM_TEXT_W


# Revision 2026-08-23: nothing in the artwork may print smaller than the
# caption.  jfm.cls sets figure captions in \footnotesize, which it defines as
# 8.7 bp (jfm.cls l.269; the caption package is loaded with
# textfont=footnotesize at l.1837), so 8.7 is the floor and the sizes that
# carry meaning -- panel captions, critical-point names, axis labels -- sit
# above it.  These were 7.4 / 8.0 / 7.4 / 9.3 / 5.8 printed points.
# Revision 2026-08-23b: the user asked for ONE type size throughout, equal to
# the caption rather than merely no smaller than it.  Every piece of type in
# the artwork -- panel captions, critical-point names, the abscissa numbers,
# `x/D`, `end of export` and the colour key -- is now drawn at
# jfm(CAPTION_PT), so the figure sets in the same 8.7 bp the caption under it
# does.  Panel (a) is brought to the same size in make_critical_points_plot.py,
# which is a separate canvas and has its own scale factor.
CAPTION_PT = 8.7                              # jfm.cls \footnotesize
CAP_FS = jfm(CAPTION_PT)                      # panel captions, `h/D = 0.1`
CP_FS = jfm(CAPTION_PT)                       # critical-point names
TICK_FS = jfm(CAPTION_PT)                     # the abscissa numbers
XLAB_FS = jfm(CAPTION_PT)                     # `x/D`
EDGE_FS = jfm(CAPTION_PT)                     # `end of export`
CP_MS = jfm(6.5)                              # critical-point marker size
BODY_LW = jfm(0.9)                            # outline of cylinder and plate
# ---------------------------------------------------------------------------
# The ordinate window, and with it the height of every panel.
#
# The page has a fixed height budget: past ASPECT_MAX LaTeX sets it at less
# than the text width, which shrinks all of the type above back below the
# caption size and undoes this whole block.  Panel (a) and the abscissa band
# are furniture -- they are as tall as their type needs and no taller -- so
# whatever raising the type costs comes out of the five rows of wake, as a
# symmetric crop of the ordinate.  Nothing is rescaled by it.
# ---------------------------------------------------------------------------
TOP_INK = Image.open(TOP_IMG)
TOP_INK = TOP_INK.crop(ink_bbox(TOP_INK))
TOP_H = BLOCK_W * TOP_INK.height / TOP_INK.width          # inches, panel (a)

# Room under the grid for the abscissa: the numbers, the gap and `x/D`.  Was a
# flat 0.72 in, which is 0.09 in short at caption size.  The trailing constant
# was 0.16 in while the abscissa still carried tick marks; with those gone
# (2026-08-23b) it only has to hold the label pad, and the 0.06 in it gives
# back goes into the ordinate window of all five rows.
BOTTOM_BAND = ((1.25 * (TICK_FS + XLAB_FS) / 72.0 + 0.10) if NOKEY else 2.95)
TOP_PAD = 0.06                                # paper above panel (a)

_fixed = BOTTOM_BAND + TOP_GAP + TOP_H + TOP_PAD + (NROW - 1) * HGAP
_panel_h = (ASPECT_MAX * BLOCK_W - _fixed) / NROW
YT = min(YT_MAX, 0.5 * _panel_h * (XR - XL) / PANEL_W)
YB = -YT
print(f"ordinate window +-{YT:.3f} of a possible +-{YT_MAX:.2f}")

TW = int(round((XR - XL) * D_PX))
TH = int(round((YT - YB) * D_PX))

# Padding on the boxed labels, as a fraction of their own type size.  These
# were 0.32 and 0.24; on 2026-08-20 the user asked for smaller badges, and the
# padding is what makes a badge big -- the text inside it is already the size
# they signed off.  Both numbers are used TWICE, once to measure the box for
# collision tests and once to draw it, so they live here rather than inline.
CAP_PAD = 0.20                                # panel captions
CP_PAD = 0.15                                 # critical-point names

# ---------------------------------------------------------------------------
# Critical points of the mean wake, UPPER half only.
#
# Symbol, colour and name are taken verbatim from the legend of panel (a)
# (make_critical_points_plot.py), so the two halves of the figure use one
# vocabulary:
#   S_s   separation point on the cylinder surface
#   V_1u  focus of the primary (near-wake) vortex
#   V_2u  focus of the secondary vortex shed off the plate tip
#   S     saddle on the axis that closes the mean recirculation ("stable point")
#   R_u   reattachment point on the upper face of the plate
#
# x/D is exactly the value plotted in panel (a) -- the marker and the curve are
# the same number, which is the point of showing them together.  y/D is fixed
# by geometry wherever the point sits on a wall (S_s on the cylinder,
# y = sqrt(1/4 - x^2); R_u on the plate face, y = t/2D; S on the axis, y = 0)
# and was read off the calibrated zoom overlays (critical_points/zoom/) for the
# two foci, whose height is not set by any wall.
# ---------------------------------------------------------------------------
CP_STYLE = {                       # name -> (colour, marker) : panel (a) legend
    "S_s":  ("#0072B2", "o"),
    "V_1u": ("#D55E00", "s"),
    "V_2u": ("#009E73", "^"),
    "S":    ("#E03A3E", "D"),      # the stable point: red, as in panel (a)
    "R_u":  ("#E69F00", "v"),
}
CP_TEX = {
    "S_s": r"$S_s$", "V_1u": r"$V_{1u}$", "V_2u": r"$V_{2u}$",
    "S": r"$S$", "R_u": r"$R_u$",
}

# tag -> [(name, x/D, y/D), ...]; every case is marked.  R_u appears only from
# h/D = 0.4 -- below that the shear layer never returns to the plate.  Every
# case now carries an S_s, including h/D = 1.0, which had been left out as
# unmeasured and was restored on 2026-08-20 at x/D = 0.
CRIT = {
    "thin":   [("S_s", 0.166, 0.472), ("V_1u", 1.697, 0.420),
               ("V_2u", 4.189, 0.200), ("S", 4.973, 0.0)],
    "0.1D":   [("S_s", 0.155, 0.475), ("V_1u", 1.770, 0.450),
               ("V_2u", 4.413, 0.220), ("S", 5.570, 0.0)],
    "0.2D":   [("S_s", 0.133, 0.482), ("V_1u", 1.710, 0.480),
               ("V_2u", 4.626, 0.250), ("S", 6.291, 0.0)],
    "0.3D":   [("S_s", 0.147, 0.478), ("V_1u", 1.370, 0.480),
               ("V_2u", 4.570, 0.180), ("S", 5.780, 0.0)],
    "0.4D":   [("S_s", 0.145, 0.478), ("V_1u", 1.182, 0.460),
               ("R_u", 3.300, 0.200), ("V_2u", 4.550, 0.155),
               ("S", 5.360, 0.0)],
    "0.5D":   [("S_s", 0.188, 0.463), ("V_1u", 0.994, 0.485),
               ("R_u", 2.750, 0.250), ("V_2u", 4.510, 0.150),
               ("S", 5.330, 0.0)],
    "0.6D":   [("S_s", 0.150, 0.477), ("V_1u", 0.780, 0.465),
               ("R_u", 2.180, 0.300), ("V_2u", 4.520, 0.160),
               ("S", 5.540, 0.0)],
    "0.7D":   [("S_s", 0.159, 0.474), ("V_1u", 0.596, 0.475),
               ("R_u", 1.640, 0.350), ("V_2u", 4.795, 0.185),
               ("S", 6.159, 0.0)],
    # h/D >= 0.775: the primary cell is a thin corner vortex riding on the
    # plate shoulder, too small to resolve a centre in the export -- its
    # height is taken just off the plate face rather than read.
    "0.775D": [("S_s", 0.235, 0.441), ("V_1u", 0.500, 0.435),
               ("R_u", 0.970, 0.388), ("V_2u", 4.788, 0.235),
               ("S", 6.380, 0.0)],
    # S_s = (0, 0.5) is the crown of the cylinder: by h/D = 1.0 separation has
    # walked all the way forward to the top of the body.  y follows the same
    # wall rule as every other S_s, y = sqrt(1/4 - x^2), which at x = 0 is 0.5.
    "D":      [("S_s", 0.000, 0.500), ("V_1u", 0.410, 0.535),
               ("R_u", 1.710, 0.500),
               ("V_2u", 5.520, 0.300), ("S", 7.000, 0.0)],
}

# Boxed names ride in ONE band along the top of the panel, above the wake.
#
# Revision 2026-08-23c: the three-band scheme is gone.  It let a name that
# could not find room on the top band drop to 0.94 or 0.58, which in both
# reference panels is inside the recirculation -- S_s landed on the cylinder
# itself and V_2u/S on the vortex streamlines, which is the overlap the user
# saw.  Type at caption size cannot be stacked in a panel this short without
# doing that, so the names are no longer stacked: `place_labels` packs them
# left to right along a single band, sliding each one downstream of whatever
# is already there instead of dropping it into the field.  The leader line
# does the rest -- it is what says which point the name belongs to.
#
# The band hangs from the same top edge as the panel caption, LABEL_TOP, so
# caption and names share a top rule; its floor is one box height below that,
# which for the caption-size box is y/D ~ 1.04 -- clear of the outermost
# streamline of the mean recirculation (y/D ~ 1.0) in every panel.
LABEL_TOP = 0.978                  # axes fraction: top edge of caption + names
LABEL_GAP = 0.08                   # data units between neighbouring boxes
LABEL_EDGE = 0.05                  # data units kept clear of the side spines
U_PER_PT = ((XR - XL) / PANEL_W) / 72.0        # data units per typographic pt

# Marking and naming every point in every panel buries the fields under symbols
# and boxes -- and it is redundant, because panel (a) already plots the x/D of
# every point against h/D.  So the FULL set, with names, is shown in two
# reference panels only:
#   thin  -- the no-reattachment end of the sweep
#   0.4D  -- the first case that HAS a reattachment point, so R_u is shown
#            where it first appears
# Every other panel carries the wake-closing saddle S alone, as a bare symbol:
# it is the one point whose migration is worth reading straight off the fields,
# and it stays clear of the streamlines on the axis.
LABEL_PANELS = ("thin", "0.4D")
ONLY_POINT = "S"                   # what the other panels keep
# ... with one exception.  h/D = 1.0 is the case where separation reaches the
# crown of the cylinder, and that is the one migration in this figure that
# panel (a) states but cannot show: on an x/D axis running to 7, S_s arriving
# at 0 is a line lying on the abscissa.  So this panel carries the S_s marker
# as well, bare and in the same blue, where the reader can see where on the
# body it has got to.
EXTRA_POINTS = {"D": ("S_s",)}

# ---------------------------------------------------------------------------
# The colour key rides inside one wake panel instead of on a strip under the
# grid, so it sits with the fields it explains and costs the page no height.
# h/D = 0.5 was measured, not guessed: of the ten panels its top-right corner
# is the furthest from carrying any structure (mean departure from the far
# field 9.2 grey levels, against 13-72 for the other corners), and it is not
# one of the two reference panels, whose upper band is full of critical-point
# names.
# ---------------------------------------------------------------------------
# Revision 2026-08-20: moved from h/D = 0.5 to the first panel of the left
# column, on request.  It still rides under the top frame, in the same corner.
# That panel is one of the two that name their critical points, so the key is
# handed to `place_labels` as an obstacle like the caption -- the names step
# around it instead of being drawn under it.
KEY_PANEL = "thin"
# Revision 2026-08-20: the key is pulled in to about two fifths of the area it
# first had, so it clears the upper shear layer instead of resting on it.  The
# box now covers 0.5% of its footprint in ink (pixels more than 25 grey levels
# off the far field), against 18% before -- measured on the resampled panel,
# not judged by eye.  Its floor is at y/D = 1.14; the outermost streamline of
# this panel's upper half stays below y/D ~ 1.0 over the whole span it covers.
# Revision 2026-08-20 (JFM fit): the numbers on this bar were 9.5 pt drawn,
# which is 2.4 pt printed -- decorative rather than legible.  They are now set
# from the same page-size scale as everything else.  Type that much bigger no
# longer fits a three-storey key (name over bar over numbers) in the strip
# above y/D = 1.0 that the panel has free, so `omega_z` moves from OVER the bar
# to the LEFT of it and the key becomes two storeys.  That keeps the box the
# same height it was while the numbers get two and a half times larger.
# The numbers are set on the bar's ENDS, so each one hangs half its width
# outside the bar: `+10` is 0.080 of the panel wide at this size, so the bar
# has to stop 0.040 short of the backing box, and the box 0.012 short of the
# frame.  Those three numbers are why the bar is shorter than the box.
# Revision 2026-08-24: the key moves from the top of the panel to the bottom.
# Only the ordinates change -- KEY_X0/X1 and BAR_X0/BAR_X1 are untouched, so the
# bar keeps the column it had.  The box is mirrored about mid-panel (its 0.015
# margin from the top edge becomes the same margin from the bottom one), but its
# INSIDE is not mirrored: the bar stays above its number line, so the offsets
# from KEY_Y0 up to the bar and from the bar up to KEY_Y1 are carried across
# unchanged.  The mean wake is symmetric about y/D = 0, so the clearance the top
# corner had over the upper shear layer is the same clearance this has under the
# lower one; and the labelled critical points are all in the upper half, which
# the key no longer has to step around.
KEY_X0, KEY_X1 = 0.620, 0.988       # white backing, axes fraction
KEY_Y0, KEY_Y1 = 0.015, 0.185
BAR_X0, BAR_X1 = 0.745, 0.945
BAR_Y, BAR_H = 0.133, 0.035
KEY_GAP_PT = 3.0                    # bar frame to the numbers below it
KEY_OMEGA_PT = 24.0                 # bar's left end to `omega_z`; clears -10
KEY_FS = jfm(CAPTION_PT)


def colour_key(ax):
    """The one shared colour scale, inside the corner of a wake panel.

    The bar carries its quantity at its left end and the clip of the exports,
    -10 .. +10, on one line underneath -- left end, centre, right end.  There
    is no `spanwise vorticity` caption and no `< 0` / `> 0` either side: the
    name of the quantity is the symbol, and the sign is what the two ends of a
    diverging bar already say.  Both texts hang off the bar by a fixed offset
    in POINTS, so the gaps are set by the type size rather than by a guess in
    this panel's very anisotropic axes fraction.
    """
    ax.add_patch(Rectangle((KEY_X0, KEY_Y0), KEY_X1 - KEY_X0, KEY_Y1 - KEY_Y0,
                           transform=ax.transAxes, fc="white", ec="0.75",
                           lw=0.6, alpha=0.92, zorder=8))
    bar = ax.inset_axes([BAR_X0, BAR_Y, BAR_X1 - BAR_X0, BAR_H], zorder=9)
    bar.imshow(np.linspace(-1, 1, 512).reshape(1, -1), aspect="auto",
               cmap="RdBu_r", extent=[0, 1, 0, 1])
    bar.set_xticks([])
    bar.set_yticks([])
    for sp in bar.spines.values():
        sp.set_color("0.35")
        sp.set_linewidth(0.7)
    for frac, txt in ((0.0, r"$-10$"), (0.5, r"$0$"), (1.0, r"$+10$")):
        bar.annotate(txt, xy=(frac, 0.0), xycoords="axes fraction",
                     xytext=(0, -KEY_GAP_PT), textcoords="offset points",
                     ha="center", va="top", fontsize=KEY_FS, zorder=10,
                     annotation_clip=False)
    bar.annotate(r"$\omega_z$", xy=(0.0, 0.5), xycoords="axes fraction",
                 xytext=(-KEY_OMEGA_PT, 0), textcoords="offset points",
                 ha="right", va="center", fontsize=KEY_FS, zorder=10,
                 annotation_clip=False)
    bar.plot([0.5, 0.5], [0, 1], color="0.35", lw=0.7, zorder=3)


def key_box():
    'The rectangle the colour key occupies in its panel, in data units.'
    return (XL + KEY_X0 * (XR - XL), YB + KEY_Y0 * (YT - YB),
            XL + KEY_X1 * (XR - XL), YB + KEY_Y1 * (YT - YB))


_TEXT_CACHE = {}


def text_size_pt(txt, fontsize):
    'Ink width and height of one string, in points, measured not guessed.'
    key = (txt, round(fontsize, 3))
    if key not in _TEXT_CACHE:
        f = plt.figure(figsize=(2, 1), dpi=100)
        t = f.text(0.5, 0.5, txt, fontsize=fontsize)
        f.canvas.draw()
        bb = t.get_window_extent(f.canvas.get_renderer())
        _TEXT_CACHE[key] = (bb.width * 0.72, bb.height * 0.72)   # px -> pt
        plt.close(f)
    return _TEXT_CACHE[key]


def boxed_size(txt, fontsize, pad_frac):
    'Outer size of a bbox-ed string, in DATA units.'
    w, h = text_size_pt(txt, fontsize)
    pad = 2.0 * pad_frac * fontsize
    return (w + pad) * U_PER_PT, (h + pad) * U_PER_PT


def caption_box(caption):
    'The rectangle the panel caption occupies, in data units.'
    w, h = boxed_size(caption, CAP_FS, CAP_PAD)
    x0 = XL + 0.012 * (XR - XL)
    y1 = YB + LABEL_TOP * (YT - YB)
    return x0, y1 - h, x0 + w, y1


def label_row():
    """Centre line of the single band of boxed names, in data units.

    Measured off the TALLEST name box so that every box in the row hangs from
    LABEL_TOP whatever is in it, and the row has one floor rather than a
    ragged one.
    """
    h = max(boxed_size(t, CP_FS, CP_PAD)[1] for t in CP_TEX.values())
    return YB + LABEL_TOP * (YT - YB) - h / 2.0


def _free_spans(obstacles, lo, hi):
    """The stretches of the label band, left to right, that are still empty.

    Obstacles are widened by LABEL_GAP either side, so a box that lands inside
    a span is automatically clear of whatever bounds it.
    """
    blocked = sorted((b[0] - LABEL_GAP, b[2] + LABEL_GAP) for b in obstacles
                     if not (hi <= b[1] or lo >= b[3]))
    spans, x = [], XL + LABEL_EDGE
    for b0, b1 in blocked:
        if b0 > x:
            spans.append((x, min(b0, XR - LABEL_EDGE)))
        x = max(x, b1)
    if x < XR - LABEL_EDGE:
        spans.append((x, XR - LABEL_EDGE))
    return [(a, b) for a, b in spans if b > a]


def place_labels(tag, cap, blocked=()):
    """name -> (label x/D, label y/D), packed left to right along one band.

    Nothing is ever pushed DOWN into the field: the band along the top of the
    panel is the only place a name may be, and the leader line, not the
    position, is what ties a name to its point.

    The names are taken in upstream order and packed as far left as they will
    go, which is what guarantees the whole set fits between the caption and
    the right spine even in the panel that also carries the colour key.  A
    second pass then slides each one back towards the point it names, as far
    as its right-hand neighbour allows, so that where there IS room the label
    sits over its own abscissa and the leader is vertical.

    Raises if even the tight packing does not fit, rather than quietly
    stacking names back onto the wake.
    """
    row = label_row()
    names = sorted(CRIT[tag], key=lambda e: e[1])
    boxes = [boxed_size(CP_TEX[n], CP_FS, CP_PAD) for n, _x, _y in names]
    hi_h = max(h for _w, h in boxes)
    lo, hi = row - hi_h / 2.0, row + hi_h / 2.0
    spans = _free_spans(([cap] if cap else []) + list(blocked), lo, hi)

    # ---- pass 1: leftmost feasible position for each name, in order --------
    placed, si, cursor = [], 0, -np.inf
    for (name, _x, _y), (w, _h) in zip(names, boxes):
        while si < len(spans):
            a, b = spans[si]
            left = max(a, cursor)
            if b - left >= w:
                placed.append([name, left + w / 2.0, w, si])
                cursor = left + w + LABEL_GAP
                break
            si += 1
            cursor = -np.inf
        else:
            raise ValueError(
                f"{tag}: no room on the label band for {name} -- the names, "
                "the caption and the colour key do not fit across the panel "
                "at this type size")

    # ---- pass 2: let each one drift back over its own point ---------------
    limit = np.inf
    for (name, lx, w, si), (_n, x, _y) in zip(reversed(placed),
                                              reversed(names)):
        room = min(x, spans[si][1] - w / 2.0, limit - LABEL_GAP - w / 2.0)
        lx = max(lx, room) if room > lx else lx
        limit = lx - w / 2.0
        placed[[p[0] for p in placed].index(name)][1] = lx

    return {name: (lx, row) for name, lx, _w, _si in placed}


# Nominal plate thickness of each case, h/D -- the number the case is named by.
# Measuring it off the export is not reliable for the thin plates: the mean
# recirculation core beside them is nearly as white as the body itself.
H_OVER_D = {"thin": 0.0, "0.1D": 0.1, "0.2D": 0.2, "0.3D": 0.3, "0.4D": 0.4,
            "0.5D": 0.5, "0.6D": 0.6, "0.7D": 0.7, "0.775D": 0.775, "D": 1.0}
TIP_FALLBACK = 4.07                # where the thin plate's tip is taken to be
BODY_WHITE = 252                   # the body is white; the far field is ~250


def plate_tip(rgb):
    """How far downstream the white body reaches, read off the panel itself.

    The plate is nominally 3.5 diameters long off a cylinder surface at
    x/D = 0.5, which would put the tip at 4.00, but every export actually
    stops between 4.06 and 4.12 -- so an outline drawn to 4.00 would visibly
    fall short of the silhouette it is supposed to trace.  Reading it back per
    panel keeps the line on the body whatever the calibration does.

    Returns None when nothing but the cylinder is found, which is the
    zero-thickness case: there is no white plate to measure.
    """
    white = rgb.min(axis=2) >= BODY_WHITE
    h, w = white.shape
    row = white[int(round((YT - 0.0) / (YT - YB) * h))]
    i = int(round((0.0 - XL) / (XR - XL) * w))
    if not row[i]:
        return None
    while i < w - 1 and row[i + 1]:
        i += 1
    x = XL + (i + 0.5) * (XR - XL) / w
    return None if x < 1.0 else x


def body_outline(ax, tag, tip):
    """Draw the cylinder and its plate as one black outline.

    One closed path round the OUTSIDE of the two shapes, not a circle plus a
    rectangle: drawn separately, the arc buried inside the plate and the
    plate's buried end would both show as lines across the body.  The join is
    where the plate's faces meet the circle, y = +-h/2 at x = +sqrt(1/4 -
    h^2/4) -- which for h/D = 1.0 is the crown itself, x = 0, and for the thin
    plate is the rear stagnation point, x = 0.5.
    """
    h = H_OVER_D[tag]
    yb, r = h / 2.0, 0.5
    xi = np.sqrt(max(r * r - yb * yb, 0.0))
    a0 = np.arctan2(yb, xi)
    th = np.linspace(a0, 2.0 * np.pi - a0, 400)   # top join, round the front
    xs = np.concatenate([r * np.cos(th), [tip, tip, xi]])
    ys = np.concatenate([r * np.sin(th), [-yb, yb, yb]])
    ax.plot(xs, ys, color="black", lw=BODY_LW, solid_joinstyle="miter",
            zorder=4, clip_on=True)


def panel_image(tag):
    """Resample one export onto the common (x/D, y/D) window.

    Returns (rgb, x_edge): the panel at the common scale, and the x/D at which
    the exported data stops.  x_edge < XR means the panel is padded from there
    to the right edge -- the scale is untouched, there are simply no pixels.
    """
    g = GEOM[tag]
    cx, cy, D = g["cx"], g["cy"], g["D"]
    im = Image.open(os.path.join(HERE, g["file"])).convert("RGB")

    x_edge = min(XR, (im.width - cx) / D)
    if (cx + XL * D < 0 or cy - YT * D < 0 or cy - YB * D > im.height):
        raise ValueError(f"{tag}: common window falls outside the export "
                         "on the left/top/bottom")

    # sub-pixel exact crop of the part that exists, at the common scale
    w = int(round((x_edge - XL) * D_PX))
    box = (cx + XL * D, cy - YT * D, cx + x_edge * D, cy - YB * D)
    sub = im.resize((w, TH), Image.LANCZOS, box=box)

    if w >= TW:
        return np.asarray(sub), XR
    canvas = Image.new("RGB", (TW, TH), PAD_RGB)
    canvas.paste(sub, (0, 0))
    return np.asarray(canvas), x_edge


def shrink_to_fit(fig, txt, x_right=0.985):
    """Step the font down until `txt` ends inside its axes.

    The key blocks are hand-wrapped, and a line that is a few characters too
    long silently spills past the frame instead of wrapping -- which is how the
    caption used to run off the right edge of the strip.  Measuring closes that
    hole whatever the wording ends up being.
    """
    ax = txt.axes
    for _ in range(24):
        fig.canvas.draw()
        bb = ax.transAxes.inverted().transform(
            txt.get_window_extent(fig.canvas.get_renderer()).get_points())
        if bb[1][0] <= x_right or txt.get_fontsize() <= 7.0:
            return txt
        txt.set_fontsize(txt.get_fontsize() - 0.25)
    return txt


def mark_critical_points(ax, tag, caption):
    """Symbols for the critical points of one panel, named only in a few.

    In a reference panel every point is drawn, the symbol repeated inside a
    boxed name, so the box is readable on its own and the leader only has to
    say WHICH point it is; a white halo keeps the leader visible where it
    crosses black streamlines.  Every other panel gets ONLY_POINT, as a bare
    symbol -- the key below the grid says what it is.
    """
    halo = [pe.withStroke(linewidth=2.6, foreground="white")]
    named = tag in LABEL_PANELS
    spots = (place_labels(tag, caption_box(caption),
                          [key_box()] if tag == KEY_PANEL else [])
             if named else {})
    keep = {ONLY_POINT, *EXTRA_POINTS.get(tag, ())}
    for name, x, y in CRIT[tag]:
        if not named and name not in keep:
            continue
        colour, marker = CP_STYLE[name]
        if named:
            lx, ly = spots[name]
            ax.annotate("", xy=(x, y), xytext=(lx, ly),
                        arrowprops=dict(arrowstyle="-", color=colour, lw=1.3,
                                        shrinkA=7.0, shrinkB=3.5,
                                        path_effects=halo),
                        zorder=5, annotation_clip=False)
        ax.plot([x], [y], marker=marker, ms=CP_MS, color=colour, mfc=colour,
                mec=colour, mew=0.0, zorder=7, clip_on=False)
        if named:
            ax.text(lx, ly, CP_TEX[name], fontsize=CP_FS, ha="center",
                    va="center", zorder=8,
                    bbox=dict(boxstyle=f"square,pad={CP_PAD}", fc="white",
                              ec="black", lw=0.9))


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
    })

    panel_w, block_w = PANEL_W, BLOCK_W                  # inches
    panel_h = panel_w * (YT - YB) / (XR - XL)            # equal aspect
    wgap, hgap = WGAP, HGAP
    top = TOP_PAD                           # (a) is ink-cropped: this is paper
    # --nokey now means NO strip at the foot at all: the colour scale went
    # into a panel (colour_key), so `bottom` only has to hold the x label.
    bottom = BOTTOM_BAND
    key_h, key_y = 1.05, 0.10               # key strip, inches from page foot
    cp_h, cp_y = 1.10, 1.28                 # critical-point key, just above it

    # ---- the page is exactly as wide as the wake block ---------------------
    # Panel (a) is cropped to its own ink and pasted across the full width, so
    # its LEFTMOST mark -- the `x/D` label, not the frame -- lands on the left
    # spine of the wake columns, and its rightmost mark lands on their right
    # spine.  Its frame is therefore inset from the columns by the width of its
    # ordinate labels, which is the price of having the two halves of the
    # figure start and end together.  Nothing hangs outside the block any more,
    # so the page needs no side margin at all and LaTeX inherits no blank strip.
    top_im = TOP_INK
    left = 0.0
    figw = block_w
    top_h = TOP_H

    grid_h = NROW * panel_h + (NROW - 1) * hgap
    figh = bottom + grid_h + TOP_GAP + top_h + top

    # The figure sets at \textwidth only while it is short enough to stand in a
    # full-page float; past that LaTeX shrinks it, which brings back both the
    # side margins and the unreadable type (see the note on jfm() above).
    print(f"figure {figw:.2f} x {figh:.2f} in, aspect {figh / figw:.3f} "
          f"(must stay under {ASPECT_MAX})")
    if figh / figw > ASPECT_MAX:
        print("  WARNING: too tall to set at the full text width")

    fig = plt.figure(figsize=(figw, figh))

    # ---- panel (a): critical points vs thickness, spanning both columns ----
    tax = fig.add_axes([0.0, (bottom + grid_h + TOP_GAP) / figh,
                        1.0, top_h / figh])
    tax.imshow(np.asarray(top_im), interpolation="lanczos")
    tax.set_axis_off()

    for k, (tag, caption) in enumerate(CASES):
        r, c = divmod(k, NCOL)
        x0 = (left + c * (panel_w + wgap)) / figw
        y0 = (bottom + (NROW - 1 - r) * (panel_h + hgap)) / figh
        rgb, x_edge = panel_image(tag)
        x_body = plate_tip(rgb)
        pad = XR - x_edge

        # RAGGED: no padding anywhere -- the axes box is only as wide as the
        # data, so panels end at different x/D.  The SCALE is still identical
        # (inches per D is the same in every panel), so the cylinder, the plate
        # and the tick spacing all still match across the grid.
        w_frac = (x_edge - XL) / (XR - XL) if RAGGED else 1.0
        ax = fig.add_axes([x0, y0, panel_w * w_frac / figw, panel_h / figh])

        ax.imshow(rgb, extent=[XL, XR, YB, YT],
                  origin="upper", aspect="equal", interpolation="lanczos")

        # Ticks are set BEFORE the limits and clipped to this panel's own
        # range: a tick beyond the current view pushes the view out to reach
        # it, which silently re-introduced a blank strip on the short panels.
        # Revision 2026-08-23: only the ticks that carry a number are kept as
        # locations at all -- the ordinate has no labels in the paper build
        # (--noylabels), and no row but the bottom one is numbered.
        # Revision 2026-08-23b: and none of them is DRAWN.  See the
        # tick_params call below: the borders carry numbers, not marks.
        last_row = r == NROW - 1
        x_hi = x_edge if RAGGED else XR
        ax.set_xticks(np.arange(0, np.floor(x_hi) + 1e-9, 1.0)
                      if last_row else [])
        ax.set_yticks([])
        ax.set_xlim(XL, x_hi)
        ax.set_ylim(YB, YT)

        if not RAGGED:
            if pad > 0.02:
                ax.axvline(x_edge, color="0.62", lw=0.9, ls=(0, (4, 3)),
                           zorder=3)
            if pad > 0.35:                  # only where there is room to read it
                ax.text(x_edge + 0.10, YB + 0.10, "end of export",
                        fontsize=EDGE_FS, color="0.45", style="italic",
                        rotation=90,
                        ha="left", va="bottom", zorder=3, clip_on=True)

        # Revision 2026-08-23b: no tick MARKS on any border of any panel.  The
        # numbers under the bottom row stay -- they are the whole point of the
        # abscissa -- but nothing protrudes from the four spines any more, so
        # each panel is framed by a plain rule.  `pad` now does the job the
        # tick length was doing of holding the numbers off the spine.
        ax.tick_params(which="both", length=0.0, width=0.0,
                       top=False, right=False, left=False, bottom=False,
                       labelbottom=last_row, labelleft=False,
                       labelsize=TICK_FS, pad=3.5)

        if last_row:
            ax.set_xlabel(r"$x/D$", fontsize=XLAB_FS, labelpad=3)
        if c == 0 and not NOYL:
            ax.set_ylabel(r"$y/D$", fontsize=XLAB_FS, labelpad=2)
        else:
            ax.set_yticklabels([])
        if NOYL:
            ax.set_yticklabels([])

        for s in ax.spines.values():
            s.set_linewidth(1.4)
            s.set_color("0.25")

        body_outline(ax, tag, x_body if x_body else TIP_FALLBACK)
        if tag in CRIT:
            mark_critical_points(ax, tag, caption)
        if tag == KEY_PANEL:
            colour_key(ax)

        # No letter in front of the caption and nothing bold on it: every
        # panel of this figure is named by the case it shows.
        ax.text(0.012, LABEL_TOP, caption,
                transform=ax.transAxes, ha="left", va="top",
                fontsize=CAP_FS, color="black",
                bbox=dict(boxstyle=f"round,pad={CAP_PAD}", fc="white",
                          ec="0.55", lw=0.9, alpha=0.93))

    if not NOKEY:
        # ---- key: what the colours and the common frame mean ---------------
        kx0 = left / figw
        kw = (NCOL * panel_w + (NCOL - 1) * wgap) / figw
        kax = fig.add_axes([kx0, key_y / figh, kw, key_h / figh])
        kax.set_axis_off()
        kax.set_xlim(0, 1)
        kax.set_ylim(0, 1)
        kax.add_patch(Rectangle((0, 0), 1, 1, transform=kax.transAxes,
                                fc="none", ec="0.55", lw=0.8, clip_on=False))

        grad = np.linspace(-1, 1, 256).reshape(1, -1)
        bar = kax.inset_axes([0.035, 0.46, 0.16, 0.25])
        bar.imshow(grad, aspect="auto", cmap="RdBu_r", extent=[0, 1, 0, 1])
        bar.set_xticks([])
        bar.set_yticks([])
        for s in bar.spines.values():
            s.set_color("0.35")
        kax.text(0.035, 0.30, r"$\omega_z < 0$", fontsize=10,
                 ha="left", va="center")
        kax.text(0.195, 0.30, r"$\omega_z > 0$", fontsize=10,
                 ha="right", va="center")
        kax.text(0.115, 0.83, "spanwise vorticity", fontsize=10.5,
                 ha="center", va="center")

        shrink_to_fit(fig, kax.text(
            0.245, 0.50,
            "Streamlines of the mean wake over vorticity contours.  All panels share one "
            "$x/D$–$y/D$ frame at equal scale:\ncylinder centre at $x/D = 0$, "
            "plate tip at $x/D \\approx 4$.  The frame reaches $x/D = 7.3$ so the rear "
            "stagnation saddle $S$\nthat closes the wake is inside every panel; dashed "
            "lines mark where an export runs out of pixels,\nshort of the common frame."
            if not RAGGED else
            "Streamlines of the mean wake over vorticity contours.  All panels share one "
            "scale and one $x/D$–$y/D$\norigin: cylinder centre at $x/D = 0$, "
            "plate tip at $x/D \\approx 4$, identical tick spacing.  Each panel stops "
            "where its\nown export stops, so no region is padded or extrapolated -- every "
            "panel is exported data throughout,\nand each wake closure is inside it.",
            fontsize=10.5, ha="left", va="center", linespacing=1.5))

        # ---- key: the critical points, in the vocabulary of panel (a) -------
        cax = fig.add_axes([kx0, cp_y / figh, kw, cp_h / figh])
        cax.set_axis_off()
        cax.set_xlim(0, 1)
        cax.set_ylim(0, 1)
        cax.add_patch(Rectangle((0, 0), 1, 1, transform=cax.transAxes,
                                fc="none", ec="0.55", lw=0.8, clip_on=False))
        shrink_to_fit(fig, cax.text(
            0.018, 0.72,
            "Critical points of the mean wake, on the UPPER half only -- the mean "
            "field is symmetric about $y/D = 0$.  Symbols and colours are those of "
            "the legend\nin (a), so each curve there can be read straight onto the "
            "fields it came from.  The saddle $S$ that closes the wake is marked "
            "in every panel; the full\nset is shown and named in (b) and (f) only, "
            r"(f) being where $R_u$ first appears ($R_u$ exists only for "
            r"$h/D \geq 0.4$, below that the layer never reattaches).",
            fontsize=10.5, ha="left", va="center", linespacing=1.5))

        entries = [("S_s",  "separation, cylinder surface"),
                   ("V_1u", "focus, primary vortex"),
                   ("V_2u", "focus, secondary vortex"),
                   ("R_u",  "reattachment, plate surface"),
                   ("S",    "saddle closing the mean wake")]
        # Spread by MEASURING each label rather than guessing a per-character
        # width: these entries are long enough that a wrong guess runs off the box.
        # The gap is whatever is left over, so the row always ends inside it.
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        inv = cax.transAxes.inverted()
        probes = [cax.text(0, -5, f"{CP_TEX[n]}  {m}", fontsize=10)
                  for n, m in entries]
        widths = [np.diff(inv.transform(p.get_window_extent(rend).get_points()),
                          axis=0)[0][0] for p in probes]
        for p in probes:
            p.remove()
        sym_w = 0.011                                   # symbol -> text offset
        x, x_end = 0.022, 0.982
        gap = (x_end - x - sum(widths) - len(entries) * sym_w) / (len(entries) - 1)
        for (name, meaning), w in zip(entries, widths):
            colour, marker = CP_STYLE[name]
            cax.plot([x], [0.19], marker=marker, ms=7.5, color=colour, mfc=colour,
                     mec=colour, mew=0.0, clip_on=False)
            cax.text(x + sym_w, 0.19, f"{CP_TEX[name]}  {meaning}", fontsize=10,
                     ha="left", va="center")
            x += sym_w + w + gap

    if NOYL:
        # the paper build, written where the text cites it
        stem = os.path.join(OUT_DIR, OUT_BASE)
    else:
        stem = os.path.join(HERE, "wake_thickness_grid"
                            f"{'_ragged' if RAGGED else ''}"
                            f"{'_nokey' if NOKEY else ''}")
    for ext in ("pdf", "png"):
        out = f"{stem}.{ext}"
        fig.savefig(out, dpi=300 if ext == "png" else None,
                    facecolor="white")
        print("wrote", out)
    plt.close(fig)

    if NOYL:
        # keep the .jpg beside the .png: both names are in circulation
        Image.open(f"{stem}.png").convert("RGB").save(
            f"{stem}.jpg", quality=95, subsampling=0)
        print("wrote", f"{stem}.jpg")


if __name__ == "__main__":
    main()
