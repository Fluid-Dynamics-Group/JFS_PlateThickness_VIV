#!/usr/bin/env python3
"""Deformed shape of the flexible splitter plate, for both sweeps.

Two figures, built from the same panel and the same scale so they can be read
side by side:

    fig_flexible_shapes            category 2 -- h/D = 0.3, U_p* from 5 to 100
    fig_flexible_shapes_thickness  category 1 -- U_p* = 25, h/D = 0.1, 0.2, 0.3

Their last stations are the same run: U_p* = 25 at h/D = 0.3 closes the
reduced-velocity sweep and closes the thickness sweep, and it appears in both.

Every panel is drawn the way Sahu, Furquan & Mittal (2019, figure 11) draw
theirs: the cylinder as a plain circle, the plate as its centreline, one thin
black line per instant, no axes, and one common scale for every panel so the
panels can be compared with each other by eye.

Layout (revision 2026-08-26)
----------------------------
Both figures are now ONE ROW of three panels, in the arrangement of the
reference figure rather than the eight-panel grid this file used to write.  The
row is grouped by BEHAVIOUR, not by station, so each panel answers one question:

    fig_flexible_shapes            (a) below onset      U_p* = 5, 15, 25
                                   (b) modes 1 + 2      U_p* = 30, 35
                                   (c) first-mode flap  U_p* = 50, 70, 100
    fig_flexible_shapes_thickness  (a) h/D = 0.1        modes 1 + 2
                                   (b) h/D = 0.2        mode 1
                                   (c) h/D = 0.3        mode 1

What is drawn in each panel
---------------------------
Two kinds of panel, and which one a case gets follows from what the case does:

FAN -- a case that has DECAYED has no swing to sweep out.  It is drawn as three
deflection positions: its shape at the largest excursion left in the converged
tail, the reflection of that shape, and the flat undeformed centreline between
them.  The reflection is drawn because the configuration is symmetric about the
plate axis: which side the residual deflection ends up on is set by the
perturbation, not by the flow, so the mirrored shape is the equally admissible
partner state and the pair of them is the envelope the response has decayed
into.  See the caveat on h/D = 0.2 below.

CYCLE -- a case that has reached a limit cycle carries lines equally spaced over
one dominant period at the end of its record, so the family covers the whole
swing.  A panel that carries ONE case draws N_SINGLE of the sixteen stored instants; a
panel that MERGES several draws N_MERGED of each, so a three-case panel is no
denser than the single-case panels it sits beside.

Caveat on h/D = 0.2
-------------------
That case is not a decayed oscillation about the axis: it settles to a one-sided
droop of y_tip/D = -0.154 and then ripples by only 0.009D about it.  Drawing it
as a fan therefore shows the reflection-symmetric PARTNER of the state the run
found, not a position the run itself visits.  That is a statement about the
symmetry of the configuration and the caption has to say so; it is drawn this
way at the author's request, to read alongside the other mode-1 panels.

Amplification
-------------
The response below onset is three orders of magnitude smaller than the response
above it (Y_tip = 4e-4 at U_p* = 25 against 1.5 at U_p* = 70), so a single scale
cannot show both.  The LATERAL deflection is therefore multiplied by a round
factor, chosen per panel to bring the largest excursion to about 0.8D; the
reference figure does the same (x5 for its U_p* = 5 case).  The factor is NOT
written in the panel -- it is reported in the caption and printed by this
script -- so the panels stay as clean as the reference figure.  Only the lateral
component is amplified.  Scaling u_x as well would shorten the plate on the page
-- the axial displacement of a bent beam is the foreshortening that keeps its
arclength constant, so multiplying it by 2000 draws a plate two thirds of its
real length.  A panel with no factor printed is at true scale and carries the
deformed shape exactly as computed, u_x included.

A merged panel takes ONE factor for every line in it, measured over all of them
together, so the cases in a panel stay comparable with each other.  Panel (a) of
the sweep figure is the one place where that would fail: U_p* = 5, 15 and 25
need x200, x100 and x2000 to be visible, a spread of twenty, so a common factor
would draw two of the three flat on the axis.  They are all the same first
cantilever mode at different residual amplitudes, so the panel draws that shape
ONCE, from the station that needs the least amplification (U_p* = 15), and the
heading names all three.

Modal content
-------------
The label under each heading comes from mode_content.py: the deflection field
over the converged tail is projected onto the Euler-Bernoulli cantilever modes,
and the panel is labelled by the mode that carries the energy (or by the two
modes that share it).  A merged panel is only allowed to exist if every station
in it carries the SAME label -- that is what makes the grouping a grouping -- so
the label is read back from the data and the build fails if they disagree.

A caveat on U_p* = 30, worth keeping in mind when reading this next to the
summary figure: its record now runs to t = 40 s, far beyond the 22 s available
when series/ was extracted, and the response that looked marginal at 22 s has
since grown into a limit cycle with Y_tip ~ 0.71.  The shape drawn here is that
limit cycle.
"""
import os

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

from mode_content import analyse, label

HERE = os.path.dirname(os.path.abspath(__file__))
SH = os.path.join(HERE, "shapes")

D = 0.1
XC, YC = 0.2, 0.2                     # cylinder centre [m]

# Panels: (drawn tags, kind, heading, tags the heading stands for).
# `drawn` and `named` differ only in (a) of the sweep -- see Amplification.
SWEEP = [
    (["UP15"], "fan", r"$U_p^{*} = 5,\ 15,\ 25$", ["UP5", "UP15", "UP25"]),
    (["UP30", "UP35"], "cycle", r"$U_p^{*} = 30,\ 35$", None),
    (["UP50", "UP70", "UP100"], "cycle", r"$U_p^{*} = 50,\ 70,\ 100$", None),
]
THICK = [
    (["t01d"], "cycle", r"$h/D = 0.1$", None),
    (["t02d"], "fan",   r"$h/D = 0.2$", None),
    (["UP25"], "fan",   r"$h/D = 0.3$", None),
]

# Revision 2026-09-24: each panel names the frequency its stations oscillate
# at, one value per station and in the order the heading lists them.  It is
# f_tip from shapes/*.npz -- the dominant frequency of the tip over the same
# converged tail the lines are drawn from.  U_p* = 25 at h/D = 0.3 has no
# identifiable response frequency (its tail is noise at 1e-4 D; results table
# prints '---'), so it is written as a dash rather than quoting the noise peak.
NO_FREQ = {"UP25"}


def freq_line(tags):
    vals = ["\u2014" if t in NO_FREQ else
            f"{float(np.load(os.path.join(SH, f'{t}.npz'))['f_tip']):.2f}"
            for t in tags]
    unit = "" if all(t in NO_FREQ for t in tags) else " Hz"
    return r"$f$ = " + ", ".join(vals) + unit


TARGET = 0.8                          # amplified excursion, in D
NICE = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
# Revision 2026-09-17: fewer lines.  At the old 16 / 8 a merged three-case panel
# carried 24 centrelines and read as a solid band rather than a family of
# shapes; 8 for a panel that holds one station and 4 from each of several
# already close the envelope at the size these panels print at.
N_SINGLE = 8                          # instants when the panel holds one case
N_MERGED = 4                          # instants per case in a merged panel

INK = "#1a1a19"
LW = 0.6                              # the thin plate line
XLIM = (-0.85, 4.25)
YLIM = (-1.62, 1.62)

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "text.color": INK,
    "savefig.facecolor": "white",
})


# --------------------------------------------------------------- type size --
# Revision 2026-08-24: every piece of type in the artwork is set at the size the
# CAPTION under it prints at.  jfm.cls has a text width of 382.6 pt (measured
# off JFM_first_layout.pdf) and sets a figure caption in \footnotesize = 8.7 bp,
# so a canvas that goes on the page at a width of `print_w` inches has to be
# drawn in 8.7 * canvas_w / print_w points to print at that size.  Both figures
# are now set at the full text width (revision 2026-08-26: the thickness figure
# became a row of three like the sweep, so it is no longer a half-width
# column), which is why they come out at the same size and the same inches per D.
JFM_TEXT_W = 382.6 / 72.0             # text width, inches
CAPTION_PT = 8.7                      # jfm.cls \footnotesize


def jfm(canvas_w, page_frac=1.0, printed_pt=CAPTION_PT):
    """Drawn size that prints at `printed_pt` for a canvas set `page_frac` wide."""
    return printed_pt * canvas_w / (page_frac * JFM_TEXT_W)


def amplification(peak):
    """Round factor that brings a largest excursion of `peak` D to ~TARGET."""
    if peak >= 0.5:
        return 1
    return min(NICE, key=lambda k: abs(k * peak - TARGET))


def thinned(d, n):
    """`n` instants spread evenly over the stored period (all of them if fewer)."""
    m = d["xs"].shape[0]
    if m <= n:
        idx = range(m)
    else:
        idx = np.round(np.linspace(0, m, n, endpoint=False)).astype(int)
    return [(d["xs"][i], d["ys"][i]) for i in idx]


def extreme(d):
    """The stored instant whose TIP is furthest off the undeformed line."""
    j = int(np.argmax(np.abs(d["ys"][:, -1] - d["y0"][-1])))
    return d["xs"][j], d["ys"][j]


def panel(ax, tags, kind):
    """Draw one panel; returns (amplification, number of lines drawn)."""
    data = [np.load(os.path.join(SH, f"{t}.npz")) for t in tags]
    y0 = data[0]["y0"]

    if kind == "fan":
        curves = [extreme(d) for d in data]
    else:
        n = N_SINGLE if len(tags) == 1 else N_MERGED
        curves = [c for d in data for c in thinned(d, n)]

    # ONE factor for the whole panel, off the largest excursion in it.
    k = amplification(max(np.abs(ys - y0).max() for _, ys in curves) / D)

    ax.add_patch(plt.Circle((0, 0), 0.5, fill=False, ec=INK, lw=LW, zorder=3))

    def line(xs, dy):
        ax.plot((xs - XC) / D, dy / D, "-", lw=LW, color=INK,
                solid_capstyle="round", zorder=2)

    drawn = 0
    for xs, ys in curves:
        dy = k * (ys - y0)
        line(xs, dy)
        drawn += 1
        if kind == "fan":
            line(xs, -dy)                     # the partner state
            drawn += 1
    if kind == "fan":
        # The undeformed centreline, between the two: the position the response
        # has decayed onto, and the axis the pair is symmetric about.
        line(data[0]["x0"], np.zeros_like(y0))
        drawn += 1

    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_aspect("equal")
    ax.axis("off")
    return k, drawn


def modal_label(tags):
    """The one mode label the stations in a panel share; refuse if they differ."""
    got = sorted({label(analyse(t)) for t in tags})
    if len(got) != 1:
        raise SystemExit(f"panel {tags} groups stations that do not share a "
                         f"modal label: {got}")
    return got[0]


def build(rows, name, fig_w=7.2, page_frac=1.0):
    """One figure: `rows` is a list of rows, each a list of panel specs.

    A single row gives the sweep or the thickness figure on its own; two rows
    stack them into one plate, the sweep over the thickness sweep, with the
    panel letters running straight through from (a).

    The canvas height is not a guess.  Every panel is drawn at equal aspect over
    a fixed data window, so the artwork's height follows from the width the row
    leaves each panel; the band above each row is two lines of type plus a line
    of air.  Every figure here calls this with the same fig_w and the same
    number of columns, so all of them come out at the same inches per D and stay
    comparable with each other on the page.
    """
    fs = jfm(fig_w, page_frac)
    ncols = max(len(r) for r in rows)
    nrows = len(rows)
    L, R, B, WSP = 0.012, 0.988, 0.02, 0.02

    cell_w = (R - L) * fig_w / (ncols + (ncols - 1) * WSP)
    art_h = cell_w * (YLIM[1] - YLIM[0]) / (XLIM[1] - XLIM[0])
    head_h = 3.0 * fs / 72.0                  # two lines of type and some air
    fig_h = nrows * (art_h + head_h) + B * fig_w   # B is a fraction of the WIDTH

    fig = plt.figure(figsize=(fig_w, fig_h))
    # hspace carries the next row's heading band, so it is the SAME band of air
    # that top leaves over the first row -- the rows are evenly set, not merely
    # far enough apart to miss each other.
    gs = fig.add_gridspec(nrows, ncols, left=L, right=R, wspace=WSP,
                          hspace=head_h / art_h,
                          bottom=(B * fig_w) / fig_h,
                          top=1.0 - head_h / fig_h)

    i = 0
    for r, panels in enumerate(rows):
        for c, (tags, kind, heading, named) in enumerate(panels):
            ax = fig.add_subplot(gs[r, c])
            k, drawn = panel(ax, tags, kind)
            lab = modal_label(named or tags)

            # Revision 2026-09-16: the mode label is no longer printed -- the
            # modal content now has its own figure (make_pod_modes_figure.py).
            # It is still computed, so the grouping check above still holds.
            ax.text(0.0, 1.02 + 1.3 * fs / 72.0 / art_h, rf"({chr(97 + i)})  {heading}",
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=fs)
            ax.text(0.0, 1.02, freq_line(named or tags),
                    transform=ax.transAxes, ha="left", va="bottom", fontsize=fs)
            print(f"{name:28s} ({chr(97 + i)}) {'+'.join(tags):22s} {kind:5s} "
                  f"{drawn:3d} lines  x{k:<5d} {lab}")
            i += 1

    for ext in ("pdf", "png"):
        p = os.path.join(HERE, f"{name}.{ext}")
        fig.savefig(p, dpi=400 if ext == "png" else None, bbox_inches="tight")
        print("wrote", p)
    plt.close(fig)
    print(f"{name:28s} canvas {fig_w:.2f} x {fig_h:.2f} in, "
          f"{cell_w / (XLIM[1] - XLIM[0]) * page_frac * JFM_TEXT_W / fig_w:.3f}"
          f" printed in per D, type {fs:.1f} pt drawn [{CAPTION_PT} printed]")


# The two sweeps on one plate, three columns by two rows: the reduced-velocity
# sweep over the thickness sweep, letters (a)--(f).  This is the one that goes in
# the paper.  The two single-row figures are still written beside it -- they cost
# one render each and they are what the two existing captions and \ref labels
# point at -- so nothing downstream breaks while the change is being read.
if __name__ == "__main__":             # make_shape_history_figure imports panel()
    build([SWEEP, THICK], "fig_flexible_shapes_grid")
    build([SWEEP], "fig_flexible_shapes")
    build([THICK], "fig_flexible_shapes_thickness")
