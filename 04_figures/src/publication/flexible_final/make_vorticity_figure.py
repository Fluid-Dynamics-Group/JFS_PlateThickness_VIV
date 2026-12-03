#!/usr/bin/env python3
"""Wake of the flexible splitter plate across the U_p* sweep, as one grid.

The layout, the colour map and the colour key are those of the rigid-plate
shedding figure (../vorticity_final/new_versions/make_vorticity_grid_v2.py):
eight wake panels in two columns, read left to right and top to bottom in order
of increasing U_p*, RdBu_r over one fixed range in omega_z D/U, the body as a
black outline, no y axis (the cylinder sets the scale), x/D only under the
bottom row, and one small colour key riding in an empty corner.

The fields come from vort/*.npz, written by export_vorticity.py under pvbatch;
each is omega_z on a common (x/D, y/D) grid measured from the cylinder centre,
at the instant of largest tip excursion in that case's converged tail.  The
body outline is the 0.5 contour of the resample validity mask, so cylinder and
flag are exactly where the deformed mesh had them at that instant.

Reading the figure
------------------
The first four panels are the suppressed state: two steady shear layers that
close far downstream, the flag straight, no street.  U_p* = 30 is the one to
look at twice -- it is drawn at t = 40 s, once its limit cycle has grown, and
its wake is a full street, where the same case in the 11-15 s window of the
flip-book still looks like its suppressed neighbours.  From U_p* = 35 on, the
flapping flag sheds a street whose vortices are formed at the tip rather than at
the cylinder, and the street widens and lengthens as U_p* rises.
"""
import os

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
VORT = os.path.join(HERE, "vort")

D = 0.1
# Colour range in omega_z D / U.  This is set by the WAKE, not by the boundary
# layer: |omega_z| D/U reaches 20-260 at the wall but only 1.4-3.0 in the shed
# vortices past x/D = 6, and it is the wake the figure is about.  At the +-10 of
# the rigid figure -- and even at +-4 -- the street downstream renders as pale
# pink and pale blue and the suppressed cases look empty.  +-2 saturates the
# near-body layers, which carry no information here, and in exchange the shed
# cores and the two suppressed shear layers read all the way to x/D = 18.
WZ = 2.0
XL, XR = -1.2, 18.0              # streamwise window, as in the rigid figure [D]
# Revision 2026-08-26: +-4, the full height of the exported field, not the +-3
# this figure used to carry.  The window is ONE window for all eight panels --
# they are only comparable if they are -- so it is set by the WIDEST street on
# the page, and that is U_p* = 70 by a long way.  Past x/D = 6 its far wake
# still carries |omega_z| D/U = 1.9 at y/D = 2.5 and 1.6 at 3.0, against 0.4 and
# 0.2 for its neighbours at U_p* = 50 and 100, so +-3 cut its vortex cores off
# at the top and bottom edges and the panel read as an empty one.  At +-4 the
# street is whole; the profile is down to 0.5 there, which is the export's own
# edge, so this is as much of it as vort/ holds.
YB, YT = -4.0, 4.0

# (tag, U_p*, wake type).  Revision 2026-09-17: the heading now names the WAKE
# TYPE as well as the station, as the reference's figure 13 discussion does, so
# the plate can be read without going to the caption for the classification.
# The type is read off THIS instant of each case -- the full flow fields are no
# longer on disk, so no phase sequence is available to confirm it.
#
#   5, 15, 25  no street at all: two steady shear layers that close far
#              downstream, the plate straight.  These are the suppressed
#              stations, and they are here so the onset is visible on one plate.
#   30, 35     2S -- one vortex per half cycle, a narrow single-file street
#   50         2S with a split vortex: the negative vortex breaks into a
#              same-sign pair stacked across the wake (x/D ~ 9.5)
#   70         wide 2S -- cores thrown out to |y/D| ~ 3 and split
#   90         (2026-09-26, replaces 100) heading shows the plotted instant; read its
#              wake type off the panel once the run has reached t = 40 s
CASES = [("UP5", 5, "no shedding"), ("UP15", 15, "no shedding"),
         ("UP25", 25, "no shedding"), ("UP30", 30, "2S"),
         ("UP35", 35, "2S"),
         ("UP50", 50, r"2S, negative vortex split"),
         ("UP70", 70, "wide 2S, both vortices split"),
         ("UP90", 90, "flutter ($t = {t:.1f}$ s)")]

# Revision 2026-09-22: the cores that carry the classification are marked in the
# panel.  "S" labels a single vortex; a dashed ring encloses a SAME-SIGN pair
# (a split vortex), labelled with its sign.  Positions (x/D, y/D) are the local
# |omega_z| D/U maxima (> 0.8) of vort/*.npz past x/D = 5.5.  No panel holds an
# opposite-sign pair within ~2D -- the nearest red/blue neighbours are 2.7-4.6D
# apart -- so there is no P, hence no P+S or 2P, anywhere on the plate.
SINGLES = {
    "UP30": [(7.7, -0.32), (10.3, 0.41), (13.0, -0.37), (15.8, 0.43)],
    "UP35": [(7.4, 0.65), (10.4, -0.67), (13.5, 0.58), (16.7, -0.62)],
    "UP50": [(13.6, 0.19), (17.7, -0.19)],
}
# tag: [((x1, y1), (x2, y2), sign, (label x, label y, ha, va)), ...]
# Each label is placed by hand in empty field, clear of every core and ring.
SPLITS = {
    "UP50": [((9.57, -0.59), (9.80, 1.27), "-", (9.7, -2.1, "center", "top"))],
    "UP70": [((9.3, 2.78), (10.8, -0.86), "-", (7.9, 3.3, "right", "center")),
             ((15.8, 1.10), (14.8, -3.14), "+", (13.3, -3.4, "right", "center"))],
}

KEY_PANEL = 0                    # (a): its shear layers hug the axis, the top
                                 # third of the panel is empty at this window

INK = "#1a1a19"

# --------------------------------------------------------------- type size --
# Revision 2026-08-24: every piece of type in the artwork is set at the size the
# CAPTION under it prints at.  jfm.cls has \textwidth = 382.6 pt (measured off
# JFM_first_layout.pdf) and sets a figure caption in \footnotesize = 8.7 bp, so
# a canvas that goes on the page at a width of `print_w` inches has to be drawn
# in 8.7 * canvas_w / print_w points to print at that size.  The two figures
# this file writes go on the page at DIFFERENT widths (see the caption files
# beside it: the sweep at \textwidth, the thickness figure at 0.5\textwidth),
# which is why the size is worked out per figure rather than set once.
JFM_TEXT_W = 382.6 / 72.0             # \textwidth, inches
CAPTION_PT = 8.7                      # jfm.cls \footnotesize


def jfm(canvas_w, page_frac=1.0, printed_pt=CAPTION_PT):
    """Drawn size that prints at `printed_pt` for a canvas set `page_frac` wide."""
    return printed_pt * canvas_w / (page_frac * JFM_TEXT_W)


CAP_FS = jfm(7.2)                     # the canvas width below


mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": CAP_FS,
    "axes.linewidth": 0.8,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK,
    "xtick.direction": "out",
    "savefig.facecolor": "white",
})


def wake(ax, tag):
    """One wake panel: the field, the body outline, and nothing else."""
    d = np.load(os.path.join(VORT, f"{tag}.npz"))
    x0, x1, y0, y1 = d["extent"]
    wz = d["wz"] * D                          # omega_z D / U
    ok = d["mask"].astype(float)
    x = np.linspace(x0, x1, wz.shape[1])
    y = np.linspace(y0, y1, wz.shape[0])

    ax.imshow(np.where(ok > 0, wz, np.nan), origin="lower", aspect="equal",
              extent=[x0, x1, y0, y1], cmap="RdBu_r", vmin=-WZ, vmax=WZ,
              interpolation="bilinear", zorder=1)
    # the body: filled white so the field does not bleed through the outline
    ax.contourf(x, y, ok, levels=[-0.5, 0.5], colors="white", zorder=2)
    ax.contour(x, y, ok, levels=[0.5], colors=INK, linewidths=0.8, zorder=3)

    ax.set_xlim(XL, XR)
    ax.set_ylim(YB, YT)
    # No ticks on either axis and no numbers (revision 2026-08-26).  The panels
    # are contour plates, not graphs: the cylinder is a circle of diameter D in
    # every one of them and it is the only scale the reader needs, which is how
    # the reference figures set theirs.  The frame stays, so the window is still
    # bounded and the eight panels are visibly the same window.
    ax.set_xticks([])
    ax.set_yticks([])
    marks(ax, tag)
    return float(d["t"])


def marks(ax, tag):
    """Wake-type marks: "S" beside each single core, a dashed ring round each
    same-sign split pair."""
    fs = 0.85 * CAP_FS
    for xc, yc in SINGLES.get(tag, []):
        # label on the outer side of the core, away from the street axis
        dy = 0.95 if yc >= 0 else -0.95
        ax.text(xc, yc + dy, "S", fontsize=fs, ha="center",
                va="bottom" if yc >= 0 else "top", zorder=6)
    for (xa, ya), (xb, yb), sgn, (xl, yl, ha, va) in SPLITS.get(tag, []):
        xm, ym = 0.5 * (xa + xb), 0.5 * (ya + yb)
        span = np.hypot(xb - xa, yb - ya)
        ang = np.degrees(np.arctan2(yb - ya, xb - xa))
        ax.add_patch(Ellipse((xm, ym), span + 1.9, 1.9, angle=ang,
                             fill=False, ec=INK, lw=0.7, ls=(0, (3, 2)),
                             zorder=6))
        ax.text(xl, yl, rf"split (${sgn}$)", fontsize=fs, ha=ha, va=va,
                zorder=6)


def colour_key(ax):
    """The +-WZ bar, in the empty TOP-RIGHT corner of panel (a).

    It rides in the first panel now rather than the third: the key belongs where
    the reader meets the first plate, not three panels in.  The corner is chosen
    over the old bottom-right one because at the +-4 window the top of (a) is the
    emptiest region on the page -- its two shear layers stay inside |y/D| = 1.2.

    The bar's HEIGHT is a smaller fraction of the axes than it was, because the
    axes are taller now: 0.056 x 8D is the same 0.45D of ink the old 0.075 x 6D
    drew, so the key did not grow when the window did.
    """
    ax.add_patch(Rectangle((0.615, 0.670), 0.365, 0.320, transform=ax.transAxes,
                           fc="white", ec="0.75", lw=0.6, alpha=0.9, zorder=5))
    bar = ax.inset_axes([0.665, 0.800, 0.265, 0.056], zorder=6)
    bar.imshow(np.linspace(-1, 1, 512).reshape(1, -1), aspect="auto",
               cmap="RdBu_r", extent=[0, 1, 0, 1])
    bar.set_xticks([])
    bar.set_yticks([])
    for sp in bar.spines.values():
        sp.set_color("0.35")
        sp.set_linewidth(0.7)
    for frac, txt in ((0.0, rf"$-{WZ:.0f}$"), (0.5, r"$0$"), (1.0, rf"$+{WZ:.0f}$")):
        bar.annotate(txt, xy=(frac, 0.0), xycoords="axes fraction",
                     xytext=(0, -2.5), textcoords="offset points",
                     ha="center", va="top", fontsize=CAP_FS, zorder=7,
                     annotation_clip=False)
    # `omega_z` alone: the numbers under the bar are the nondimensional ones and
    # the caption says so, so the D / U_inf on the label was doing no work.
    bar.annotate(r"$\omega_z$", xy=(0.5, 1.0),
                 xycoords="axes fraction", xytext=(0, 2.5),
                 textcoords="offset points", ha="center", va="bottom",
                 fontsize=CAP_FS, zorder=7, annotation_clip=False)


# ------------------------------------------------------------------ canvas --
# The height is computed, not chosen.  Every panel is drawn at equal aspect over
# a fixed window, so once the row width is known the artwork's height follows;
# the only other thing on the page is one line of heading over each panel.  It
# is worked out here because BOTH of the things it depends on changed in the
# 2026-08-26 revision -- the window went from 6D to 8D tall and the band of tick
# numbers under the bottom row went away -- and a hand-set 5.4 in would have
# squeezed the panels rather than let the canvas follow them.
FIG_W = 7.2
L, R, WSP = 0.012, 0.988, 0.045
NROWS, NCOLS = 4, 2

cell_w = (R - L) * FIG_W / (NCOLS + (NCOLS - 1) * WSP)
art_h = cell_w * (YT - YB) / (XR - XL)
head_h = 1.55 * CAP_FS / 72.0             # one line of heading and its pad
foot_h = 0.04                             # a hair of white under the last frame
fig_h = NROWS * art_h + NROWS * head_h + foot_h

fig = plt.figure(figsize=(FIG_W, fig_h))
gs = fig.add_gridspec(NROWS, NCOLS, left=L, right=R, wspace=WSP,
                      top=1.0 - head_h / fig_h, bottom=foot_h / fig_h,
                      hspace=head_h / art_h)

for i, (tag, up, kind) in enumerate(CASES):
    ax = fig.add_subplot(gs[i // 2, i % 2])
    t = wake(ax, tag)
    kind = kind.format(t=t)       # headings may carry the plotted instant
    ax.set_title(rf"({chr(97 + i)})  $U_p^{{*}} = {up}$:  {kind}",
                 fontsize=CAP_FS, pad=3.5, loc="left")
    if i == KEY_PANEL:
        colour_key(ax)
    print(f"({chr(97 + i)}) {tag:6s} U_p*={up:4d}  t={t:6.2f} s  {kind}")

print(f"\ncanvas {FIG_W:.2f} x {fig_h:.2f} in, panel {cell_w:.2f} x {art_h:.2f} in"
      f"  window x/D {XL} .. {XR}, y/D {YB} .. {YT}, colour +-{WZ:g}"
      f"  (one window and one range for all {len(CASES)} panels)")

for ext in ("pdf", "png"):
    p = os.path.join(HERE, f"fig_flexible_vorticity.{ext}")
    fig.savefig(p, dpi=400 if ext == "png" else None, bbox_inches="tight")
    print("wrote", p)
plt.close(fig)
