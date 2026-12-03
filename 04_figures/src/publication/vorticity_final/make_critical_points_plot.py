#!/usr/bin/env python3
"""
(a) x/D of the near-wake critical points versus splitter-plate thickness h/D.
(b) circulation of the upper and lower recirculation bubbles versus h/D.
Both panels are shaded by wake state: unstable / stable / unstable.

Raw coordinates supplied are physical x [m] for D = 0.1 m, so x/D = 10*x.
The bare cylinder (no plate) is a reference case: it is drawn at the far left
and joined to the plate cases by a dashed segment.

Circulation data (supplied 2026-08-11, two columns: left = upper bubble,
right = lower bubble).  Two decisions baked in, both confirmed by the user:
  * the h/D = 0 row is the BARE CYLINDER and the h/D = 0.001 row is the THIN
    plate, which makes the 12-row table match the 11 cases of panel (a) once
    the h/D = 0.8 row is dropped;
  * the h/D = 0.8 row is dropped on request -- panel (a) has no 0.8 case.
The values are plotted exactly as supplied; the normalisation of Gamma was not
stated, so the axis is labelled with a bare symbol.

Regime bands follow layout.tex, sec:res:map -- lower unstable branch, steady
(stable) window, upper unstable branch -- but use the boundaries the user
specified, h/D = 0.3 and 0.775, rather than the text's 0.249 / 0.735.

Style follows Sahu, Furquan & Mittal (2019), JFM 880, figure 9.
"""

import sys

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from matplotlib.transforms import blended_transform_factory

D = 0.1                      # cylinder diameter used in the simulations [m]
X_CYL = -0.16                # plotting slot for the bare-cylinder reference
X_MIN, X_MAX = -0.24, 1.06   # shared h/D limits

T_STABLE_LO, T_STABLE_HI = 0.300, 0.775   # steady-window edges

# ----------------------------------------------------------------------------
# raw data: physical x [m]  (None = critical point absent in that case)
# ----------------------------------------------------------------------------
#            h/D      Ss       V1u      V2u      S       Ru
cases = [
    (X_CYL,   0.0174, 0.124,   None,   0.266,   None),   # bare cylinder
    (0.000,   0.0166, 0.1697, 0.4189, 0.4973,   None),   # thin plate
    (0.100,   0.0155, 0.1770, 0.4413, 0.5570,   None),
    (0.200,   0.01329, 0.1710, 0.4626, 0.6291,  None),
    (0.300,   0.0147, 0.1370, 0.4570, 0.5780,   None),
    (0.400,   0.0145, 0.1182, 0.4550, 0.5360,  0.330),
    (0.500,   0.0188, 0.0994, 0.4510, 0.5330,  0.275),
    (0.600,   0.0150, 0.0780, 0.4520, 0.5540,  0.218),
    (0.700,   0.0159, 0.0596, 0.4795, 0.6159,  0.164),
    (0.775,   0.0235, 0.0500, 0.4788, 0.6380,  0.097),
    # S_s = 0 for this case: at h/D = 1.0 separation has walked all the way
    # forward to the crown of the cylinder, x/D = 0.  Restored 2026-08-20 from
    # the earlier build of this figure (wake_thickness_grid_..._Ss1_prev),
    # whose inset plots the point on the 0.0 line; it had been dropped as
    # `not yet measured`.
    (1.000,   0.0,    0.0410, 0.5520, 0.7000,  0.171),
]

# ----------------------------------------------------------------------------
# circulation: (h/D slot, upper bubble, lower bubble); same case order as above
# ----------------------------------------------------------------------------
circ = [
    (X_CYL,   0.00e+00, 1.96e-02),   # table row h/D = 0      -> bare cylinder
    (0.000,   1.182032e-01, 2.50e-03),   # table row h/D = 0.001  -> thin plate
    (0.100,   1.10e-01, 7.05e-03),
    (0.200,   1.05e-01, 1.53e-02),
    (0.300,   6.62e-02, 5.14e-03),
    (0.400,   4.66e-02, 4.13e-03),
    (0.500,   3.47e-02, 6.99e-03),
    (0.600,   1.87e-02, 1.24e-02),
    (0.700,   1.03e-02, 2.19e-02),
    (0.775,   1.53e-03, 1.55e-02),
    # table row h/D = 0.8 (2.57e-03, 3.41e-02) deliberately omitted
    (1.000,   0.00e+00, 2.11e-02),
]

t = np.array([c[0] for c in cases])
raw = np.array([[np.nan if v is None else v for v in c[1:]] for c in cases])
xD = raw / D                                   # -> x/D
sep, f1, f2, stab, reatt = (xD[:, i] for i in range(5))
_ALL_SERIES = (sep, f1, f2, stab, reatt)

def series_range(a, b, ys):
    'Lowest and highest x/D these curves reach over h/D in [a, b].'
    # The interior case points are included, not just the ends: a curve can
    # turn inside the interval -- R_u bottoms out at h/D = 0.775 and climbs
    # again -- and sampling only the ends would miss it.
    xs = np.array([a] + [v for v in t if a < v < b] + [b])
    lo, hi = np.inf, -np.inf
    for y in ys:
        m = np.isfinite(y)
        if m.sum() < 2:
            continue                           # nothing to interpolate along
        v = np.interp(xs, t[m], y[m], left=np.nan, right=np.nan)
        v = v[np.isfinite(v)]                  # outside its own span: no curve
        if v.size:
            lo, hi = min(lo, v.min()), max(hi, v.max())
    return lo, hi


def series_peak(a, b):
    'The highest x/D any curve reaches over h/D in [a, b].'
    return series_range(a, b, _ALL_SERIES)[1]


t_circ = np.array([c[0] for c in circ])
gam_u = np.array([c[1] for c in circ])
gam_l = np.array([c[2] for c in circ])
assert np.allclose(t_circ, t), 'circulation cases must line up with panel (a)'

# ----------------------------------------------------------------------------
# Type size for the --top-only build.
#
# That build is panel (a) of the wake grid: make_wake_grid.py crops this canvas
# to its INK and pastes it across the full block width, and LaTeX then sets the
# whole page at the JFM text width.  A size drawn here therefore prints at
#     drawn_pt * JFM_TEXT_W / TOP_INK_W
# and nothing about the wake grid's own scale enters it -- this canvas has its
# own.  TOP_INK_W is measured off the saved raster (ink_bbox of
# critical_points_vs_thickness_top.png at 400 dpi); it moves a little when the
# type does, because the type is what sets the width of the furniture bands, so
# it is re-measured after a size change and the number below updated.
#
# Revision 2026-08-23b: the user asked for one type size across the whole
# figure, EQUAL to the caption.  jfm.cls sets captions in \footnotesize = 8.7 bp
# (jfm.cls l.269, caption package loaded textfont=footnotesize at l.1837), so
# everything in this panel -- tick numbers, `x/D`, `h/D`, the regime words,
# `Re=150`, the legend, `thin` and both sets of inset numbers -- is drawn at
# TOP_FS and prints at 8.7.  It was 12.1/15.7/11.5/10.6 drawn, which printed at
# 9.95/12.9/9.5/8.7.  The non---top-only build (the two-panel figure with the
# circulation) is not pasted into anything and keeps its own sizes.
# ----------------------------------------------------------------------------
TOP_ONLY = '--top-only' in sys.argv

JFM_TEXT_W = 5.3139                            # inches; 32 pc
TOP_INK_W = 6.378                              # inches, measured (see above)
CAPTION_PT = 8.7                               # jfm.cls \footnotesize
TOP_FS = CAPTION_PT * TOP_INK_W / JFM_TEXT_W   # draw at this, print at 8.7

FS_BODY = TOP_FS if TOP_ONLY else 12.1         # tick numbers, legend, `Re=150`
FS_LAB = TOP_FS if TOP_ONLY else 15.7          # `x/D`, `h/D`
FS_REGIME = TOP_FS if TOP_ONLY else 11.5       # `unstable` / `stable`, `thin`
FS_INSET = TOP_FS if TOP_ONLY else 10.6        # both sets of inset numbers

# ----------------------------------------------------------------------------
# JFM-like rcParams
# ----------------------------------------------------------------------------
mpl.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    # Type size.  This panel is pasted into the wake grid at the full block
    # width and the whole page is then set at \textwidth, so what a size
    # prints at is  drawn_pt * PAGE_W / (ink width of this canvas)  --  about
    # 0.83 at the old 6.6 in width.  10 pt therefore printed at 8.3 pt, under
    # the caption size (jfm.cls sets captions in \footnotesize = 8.7 bp), and
    # the inset numbers printed at 5.8.  Everything here is scaled by TYPE_K
    # and the canvas bands below are widened to match, so nothing in the panel
    # -- the legend least of all -- prints smaller than the caption.
    'font.size': FS_BODY,
    'axes.linewidth': 1.1,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 5.4, 'ytick.major.size': 5.4,
    'xtick.minor.size': 3.0, 'ytick.minor.size': 3.0,
    'xtick.major.width': 1.1, 'ytick.major.width': 1.1,
    'legend.fancybox': False, 'legend.edgecolor': 'black',
    'legend.framealpha': 1.0, 'legend.borderpad': 0.45,
    'savefig.bbox': 'tight',
})

series = [
    (sep,   '#0072B2', 'o', r'$S_s$'),
    (f1,    '#D55E00', 's', r'$V_{1u}$'),
    (f2,    '#009E73', '^', r'$V_{2u}$'),
    (stab,  '#E03A3E', 'D', r'$S$'),
    (reatt, '#E69F00', 'v', r'$R_u$'),
]

# circulation series: colours deliberately outside the panel-(a) palette
circ_series = [
    (gam_u, '#762A83', 'o', r'$\Gamma_{\mathrm{upper}}$'),
    (gam_l, '#111111', 's', r'$\Gamma_{\mathrm{lower}}$'),
]

# Revision 2026-08-20: the same neutral band the shedding-mode figure uses.
# ONE region is shaded -- the steady window -- and the two unstable branches
# are left white, so the shading marks the exception rather than colouring the
# whole abscissa.  The words still name all three regimes.
C_STABLE = (240 / 255, 239 / 255, 233 / 255)
C_UNSTABLE = None                              # unshaded
T_UNSTABLE = T_STABLE = 'black'                # kept: regime words are black


def draw(ax, y, colour, marker, label, ms=6.6, lw=1.45, legend=True):
    """solid line through the plate cases, dashed link to the cylinder case."""
    plate = slice(1, None)
    ax.plot(t[plate], y[plate], '-', color=colour, lw=lw, zorder=3)
    if np.isfinite(y[0]):                      # dashed: bare-cylinder link
        ax.plot(t[:2], y[:2], '--', color=colour, lw=lw, dashes=(4, 2.4), zorder=3)
    ax.plot(t, y, linestyle='none', marker=marker, ms=ms, color=colour,
            mfc=colour, mec=colour, mew=0.0, zorder=4,
            label=label if legend else None)


# Revision 2026-08-20 (JFM fit): the --top-only build is no longer saved with a
# tight bounding box.  The wake grid has to line panel (a)'s FRAME up with the
# outer spines of its two wake columns, and a tight box only says where the ink
# ends, not where the frame is.  So this build lays the axes out at a rect that
# is fixed here, saves the whole canvas, and writes that rect to a sidecar JSON
# the grid script reads.  The two numbers that matter downstream:
#   TOP_AXES[0]  -- the ordinate labels hang in this strip, and it becomes the
#                   figure's left margin, the only margin the page really needs
#   TOP_AXES[2]  -- the frame width, which is scaled up to the wake block width
# The canvas is HALF the height it used to be (4.30 -> 2.35 in at the same
# width), which is what the user asked for: with the ordinate stopping just
# above the highest point instead of at 11, the panel no longer needs the room.
# Revision 2026-08-21: 2.35 -> 2.11 in, and the DATA AREA carries all of the
# cut (see TOP_AXES).  Panel (a) is now placed on the page by its ink rather
# than by its frame, so its ordinate labels sit on the wake columns instead of
# in a margin beside them; that made the page 8 per cent narrower without
# making it any shorter, and the drawing has to stay under ASPECT_MAX (1.385)
# or it no longer sets at the full text width.  The margins around the frame
# are unchanged in inches -- only the plot itself is flatter.
TOP_FIGSIZE = (6.681, 2.273)
# The bottom fraction is deliberately tight: whatever slack is left under the
# `h/D` label is dead space in the finished page, sitting between panel (a) and
# the first row of wake panels, and the user asked for that gap closed.  0.185
# of 2.35 in is 0.435 in, against about 0.39 in of tick numbers, `thin` and the
# axis label -- so a hair of clearance and no more.
# The left fraction is set so that, once `x/D` and the tick numbers are drawn
# into it, the blank left on the page matches the blank past the frame on the
# right -- measured at 77 px against 39 px before this was trimmed.
# 0.206 and 0.627 of 2.11 in are the same 0.435 in of furniture underneath and
# 0.352 in of legend above that 0.185 and 0.665 bought on the taller canvas.
# Revision 2026-08-23: the three furniture bands (ordinate labels on the left,
# tick numbers + `thin` + `h/D` underneath, legend above) are each 1.21x wider
# than they were, because the type in them is.  The DATA rect is unchanged in
# inches -- 6.105 x 1.323 -- so only the margins moved:
#   left   0.392 -> 0.473 in      bottom 0.435 -> 0.525 in
#   top    0.352 -> 0.425 in      right  0.103 in, unchanged
TOP_AXES = [0.0708, 0.2310, 0.9138, 0.5821]    # frame rect, figure fractions

if TOP_ONLY:
    # One panel, in the aspect the wake grid wants above its columns.
    fig = plt.figure(figsize=TOP_FIGSIZE)
    ax = fig.add_axes(TOP_AXES)
    axg = None
else:
    fig = plt.figure(figsize=(6.6, 6.9))
    gs = fig.add_gridspec(2, 1, height_ratios=[2.55, 1.20], hspace=0.10)
    ax = fig.add_subplot(gs[0])                # critical-point locations
    axg = fig.add_subplot(gs[1], sharex=ax)    # bubble circulation

panels = [a for a in (ax, axg) if a is not None]
xax = axg if axg is not None else ax           # whichever carries the abscissa

# --- stable / unstable bands, identical in both data panels ------------------
regimes = [(X_MIN,       T_STABLE_LO, 'unstable', C_UNSTABLE, T_UNSTABLE),
           (T_STABLE_LO, T_STABLE_HI, 'stable',   C_STABLE,   T_STABLE),
           (T_STABLE_HI, X_MAX,       'unstable', C_UNSTABLE, T_UNSTABLE)]

for a in panels:
    for x0, x1, _, fc, _ in regimes:
        if fc is None:
            continue
        a.axvspan(x0, x1, color=fc, lw=0, zorder=0)
    a.axvline(-0.08, color='0.45', lw=0.8, ls=(0, (1, 2)), zorder=1)
    for xb in (T_STABLE_LO, T_STABLE_HI):      # stable-window boundaries
        a.axvline(xb, color='0.35', lw=0.8, ls=(0, (5, 3)), zorder=1)

# ---------------------------------------------------------------- panel (a) --
for y, colour, marker, label in series:
    draw(ax, y, colour, marker, label)

ax.set_xlim(X_MIN, X_MAX)
# Revision 2026-08-20: 11 left a third of the panel empty over the topmost
# curve.  The highest point plotted is S at h/D = 1.0, x/D = 7.00, so the
# ordinate stops just over it and the space above the data is used by the
# regime words rather than left blank.
#
# Second pass, same day: 7.8 turned out to be half a word too tight.  S climbs
# to 7.00 under the right-hand `unstable`, so at 7.8 the only place that word
# fitted was jammed against the top spine -- which is what the user saw.  8.0
# buys the 0.2 of headroom that lets all three words sit clear of both the
# spine and the curve.  The gap is still the words' own; none of it is blank.
ax.set_ylim(0.0, 8.0)
# labelpad 1, not the default 4: `x/D` sat further out than it needed to, and
# on the composite page that gap is trebled and shows as a slack left margin.
ax.set_ylabel(r'$x/D$', fontsize=FS_LAB, labelpad=1)
ax.yaxis.set_major_locator(MultipleLocator(1.0))
ax.yaxis.set_minor_locator(MultipleLocator(0.5))
if axg is not None:
    ax.tick_params(labelbottom=False)

REGIME_FS = FS_REGIME
REGIME_TOP_PT = 6.0            # word top, this far below the top spine
REGIME_CLEAR_PT = 3.0          # word bottom, this far above any curve under it


def regime_x(x0, x1, w, floor):
    """Where in a band to put its name: the middle, unless a curve is there.

    The right-hand band is the awkward one -- S rises across it to 7.00 -- so
    the name is stepped outwards from the middle and the first position whose
    span is clear of every curve wins.  That keeps the words centred wherever
    the data lets them be, and moves only the one that has to move.
    """
    lo, hi = x0 + w / 2.0 + 0.01, x1 - w / 2.0 - 0.01
    mid = 0.5 * (x0 + x1)
    if hi <= lo:                               # band narrower than the word
        return mid
    mid = min(max(mid, lo), hi)
    for k in range(41):
        for c in (mid - k * (mid - lo) / 40.0, mid + k * (hi - mid) / 40.0):
            if series_peak(c - w / 2.0, c + w / 2.0) < floor:
                return c
    return mid


# The word box is MEASURED rather than guessed: this file draws two builds of
# different heights, so a size in data units would be right in only one.
fig.canvas.draw()
_probe = ax.text(0, 0, 'unstable', fontsize=REGIME_FS)
_bb = _probe.get_window_extent(fig.canvas.get_renderer())
_probe.remove()
(_x0, _y0), (_x1, _y1) = ax.transData.inverted().transform(
    [[0, 0], [_bb.width, _bb.height]])
_w_d, _h_d = _x1 - _x0, _y1 - _y0
_u_pt = (_h_d / _bb.height) * fig.dpi / 72.0   # data units per typographic pt

_y_word = ax.get_ylim()[1] - REGIME_TOP_PT * _u_pt - _h_d / 2.0
_floor = _y_word - _h_d / 2.0 - REGIME_CLEAR_PT * _u_pt
for x0, x1, lab, _, tc in regimes:             # band names, inside the axes
    ax.text(regime_x(x0, x1, _w_d, _floor), _y_word, lab,
            ha='center', va='center', fontsize=REGIME_FS,
            style='normal', color='black', zorder=5)

# Re moves out of the mid-band, which the inset now occupies, into the corner
# over the left branch of S -- the only stretch of the panel that is still bare.
ax.text(0.03, _y_word - 1.05, r'$Re=150$', fontsize=FS_BODY,
        ha='center', va='center')

# ---- legend: single row above the frame, line-plus-symbol keys -------------
handles = [Line2D([], [], color=colour, lw=1.45, marker=marker, ms=6.6,
                  mfc=colour, mec=colour, mew=0.0, label=label)
           for _, colour, marker, label in series]

leg = ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.012),
                ncol=len(handles), fontsize=FS_BODY, handlelength=2.2,
                handletextpad=0.5, columnspacing=1.6, borderpad=0.4,
                borderaxespad=0.0)
leg.get_frame().set_linewidth(1.0)

# ---- boxed inset: separation point (compressed against the axis) ------------
# Revision 2026-08-20 (third pass): the inset sits in the corridor between
# R_u (yellow) and V_2u (green), on the RIGHT of the panel, as asked.
#
# That corridor opens up as R_u falls away: it is only 1.25 of an x/D unit tall
# at h/D = 0.4, where R_u first appears at 3.30, and over 3 units by h/D = 0.7.
# Starting the box at h/D = 0.60, where R_u has dropped to 2.18, is what lets
# it be 1.65 units tall -- and short is all it can be, because V_2u overhead
# never rises above 4.52 until the last case.  So the box runs h/D = 0.60 ..
# 1.03 and x/D = 2.75 .. 4.40: wider and much flatter than the corridor it came
# from on the left.  All four edges are asserted against the series below, so
# the inset cannot come to rest on a curve if the data is ever edited.
# Revision 2026-08-20 (fourth pass): three quarters of the width it first had.
# At the full 0.43 of h/D the box was better than five times as wide as it was
# tall and read as a stretched strip; the corridor cannot give it any more
# height, so the width comes off instead.  The RIGHT edge is what stays put --
# the inset was asked to sit on the right -- so the box loses its left quarter,
# which is also the part where R_u runs closest underneath.
# Revision 2026-08-21: three quarters again, for the same reason -- at 0.32 of
# h/D the box still read as a strip.  The right edge stays put once more, so
# the box now runs h/D = 0.7881 .. 1.03 and only the left quarter is lost; the
# abscissa inside it still carries 0, 0.5 and 1.0, just closer together.
# Revision 2026-08-21 (fifth pass): 0.7881 put the box's LEFT EDGE clear of the
# 0.775 regime line by a hair -- but the ordinate numbers hang OUTSIDE that
# edge, so the dashed line ran straight down through `0.2` and `0.0` and broke
# both of them.  The user asked for the whole inset, numbers included, to sit
# inside the right-hand unstable band.  So the left edge is no longer a
# fraction of the old width: it is MEASURED back from the widest ordinate
# label, at the size that label is actually set in, and placed far enough right
# that the label's own left edge clears the regime line.  The right edge stays
# put, as it has through every pass.
IN_T1 = 1.03                                   # h/D, right edge
IN_TICK_FS = FS_INSET                          # size of both sets of numbers
IN_LAB_PAD_PT = 2.0                            # tick_params(pad=...) below
IN_LAB_CLEAR_PT = 2.5                          # label edge to the regime line
_probe = ax.text(0, 0, '0.2', fontsize=IN_TICK_FS)
_pb = _probe.get_window_extent(fig.canvas.get_renderer())
_probe.remove()
(_px0, _), (_px1, _) = ax.transData.inverted().transform(
    [[0, 0], [_pb.width, 0]])
_lab_w = _px1 - _px0                           # `0.2` in h/D units
_pt_x = _lab_w / (_pb.width / (fig.dpi / 72.0))    # h/D per typographic pt
IN_T0 = (T_STABLE_HI + IN_LAB_CLEAR_PT * _pt_x + _lab_w
         + IN_LAB_PAD_PT * _pt_x)
assert IN_T0 - _lab_w - IN_LAB_PAD_PT * _pt_x > T_STABLE_HI, \
    'inset ordinate numbers cross the h/D = 0.775 regime line'
assert IN_T1 - IN_T0 > 0.15, 'inset squeezed to nothing by its own numbers'
IN_X0, IN_X1 = 2.60, 4.15                      # x/D edges of the box
# A curve clearing the box is not enough: its MARKERS have to clear it too.
# V_2u sits at 4.52 over the left of the box, but a 5.5 pt triangle there
# reaches down to about 4.33, which is how the first attempt at this ended up
# with a marker resting on the box's top-left corner.  0.20 of an x/D unit is
# that half-marker at this panel's height, and the assertions carry it.
IN_MARK = 0.20
# Checked over the whole interval rather than at the case points inside it, so
# an edge no longer has to land on a case for the test to be sound.
assert series_range(IN_T0, IN_T1, (sep, f1, reatt))[1] < IN_X0 - IN_MARK, \
    'inset floor sits on S_s, V_1u or R_u'
assert series_range(IN_T0, IN_T1, (f2, stab))[0] > IN_X1 + IN_MARK, \
    'inset ceiling sits on V_2u or S'

_span, _rise = X_MAX - X_MIN, ax.get_ylim()[1]
axin = ax.inset_axes([(IN_T0 - X_MIN) / _span, IN_X0 / _rise,
                      (IN_T1 - IN_T0) / _span, (IN_X1 - IN_X0) / _rise])
draw(axin, sep, '#0072B2', 'o', None, ms=2.9, lw=0.85, legend=False)
axin.set_xlim(X_MIN, X_MAX)
axin.set_ylim(-0.05, 0.30)
# The abscissa numbers go INSIDE the box.  Hung underneath it in the usual way
# they landed on the crest of V_1u, which is only 0.18 of an x/D unit below the
# floor -- and the corridor cannot be opened up any further without the box
# meeting V_2u overhead.  Inside there is room to spare: S_s runs across the
# upper half of the inset (0.13 .. 0.24 of a -0.05 .. 0.30 scale), so the strip
# along the bottom is empty in every case.  `Cyl.` is dropped -- it would sit
# on the box's left edge, and the main abscissa underneath already names it.
# Below the box again, not inside it.  Inside was forced when the inset lived
# on the LEFT, where V_1u ran just under the floor; here on the right the only
# thing below is R_u, which has fallen to 1.86 or less under every number.  And
# inside is no longer possible anyway: S_s now ends at 0.0, so its last marker
# sits in the bottom-right corner where `1.0` used to be.  `Cyl.` is still
# dropped -- it would hang off the left edge, and the main abscissa names it.
axin.set_xticks([X_CYL, 0.0, 0.5, 1.0])
axin.set_xticklabels(['', '0', '0.5', '1.0'], fontsize=IN_TICK_FS)
# two ordinate numbers, not four: the box is barely 30 pt tall on the page and
# four labels at a size anyone can read would run into each other.
axin.set_yticks([0.0, 0.2])
# pad 2, not the default 3.5: the numbers hang into the gap between the box
# and R_u, and that gap is only about 0.7 of an x/D unit here.
axin.tick_params(labelsize=IN_TICK_FS, length=2.4, width=0.8,
                 pad=IN_LAB_PAD_PT)
# the inset carries no title -- one over the box would meet V_2u -- so it names
# its own series in the corner the trace leaves empty.  That corner is the top
# RIGHT: S_s was never measured for h/D = 1.0, so the trace stops at 0.775 and
# the last fifth of the box is bare.
axin.annotate(r'$S_s$', xy=(1.0, 1.0), xycoords='axes fraction',
              xytext=(-4, -2.5), textcoords='offset points',
              ha='right', va='top', fontsize=IN_TICK_FS, zorder=6)
# The inset's own `1.0` sits all but on its right edge (the inset spans the
# whole h/D range, so 1.0 is at 0.954 of the box), and the box's right edge is
# only 0.03 from the panel's right spine.  Measured, not assumed.
_probe = ax.text(0, 0, '1.0', fontsize=IN_TICK_FS)
_pb = _probe.get_window_extent(fig.canvas.get_renderer())
_probe.remove()
(_px0, _), (_px1, _) = ax.transData.inverted().transform([[0, 0], [_pb.width, 0]])
_lab_10 = IN_T0 + (1.0 - X_MIN) / (X_MAX - X_MIN) * (IN_T1 - IN_T0)
assert _lab_10 + (_px1 - _px0) / 2.0 < X_MAX, \
    "the inset's `1.0` runs past the panel's right spine"

for s in axin.spines.values():
    s.set_linewidth(1.0)
axin.set_facecolor('white')
axin.set_zorder(10)                    # keep the regime lines out of the inset
axin.patch.set_alpha(1.0)

# ------------------------------------------------------ circulation panel --
if axg is not None:
    for y, colour, marker, label in circ_series:
        draw(axg, y, colour, marker, label)

    axg.set_ylim(-0.006, 0.124)
    axg.set_ylabel(r'$\Gamma$', fontsize=15.7)
    axg.yaxis.set_major_locator(MultipleLocator(0.02))
    axg.yaxis.set_minor_locator(MultipleLocator(0.01))

    ghandles = [Line2D([], [], color=colour, lw=1.45, marker=marker, ms=6.6,
                       mfc=colour, mec=colour, mew=0.0, label=label)
                for _, colour, marker, label in circ_series]
    gleg = axg.legend(handles=ghandles, loc='upper right', fontsize=10.9,
                      handlelength=2.0, handletextpad=0.5, borderpad=0.4,
                      labelspacing=0.35)
    gleg.get_frame().set_linewidth(0.8)

# ------------------------------------------------------- shared x-axis (b) --
ticks = [X_CYL, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
labels = ['Cyl.', '0', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6',
          '0.7', '0.8', '0.9', '1.0']
xax.set_xticks(ticks)
xax.set_xticklabels(labels)
# Revision 2026-08-20: both of these were pushed a long way off the axis to
# clear each other -- labelpad 18 pt, and `thin` parked at -0.105 of the axes
# height.  The second of those is a fraction, so on the half-height panel it
# would have landed on the tick labels.  Both are now offsets in POINTS from
# the axis, just clear of the numbers, so they sit close to the abscissa and
# stay there whatever height the panel ends up with.
xax.set_xlabel(r'$h/D$', fontsize=FS_LAB, labelpad=2)

blend = blended_transform_factory(xax.transData, xax.transAxes)
xax.annotate('thin', xy=(0.0, 0.0), xycoords=blend, xytext=(0, -18),
             textcoords='offset points', ha='center', va='top',
             fontsize=FS_REGIME, style='normal', color='black')

base = ('critical_points_vs_thickness_top' if TOP_ONLY
        else 'critical_points_vs_thickness')
# The --top-only build keeps its full canvas (no tight crop) so that TOP_AXES
# still describes the saved image, and hands that rect on in a sidecar.
# NB `bbox_inches=None` would NOT do: matplotlib reads that as "unset" and
# falls back to rcParams['savefig.bbox'], which is 'tight' here.  The figure's
# own bbox_inches is the way to say "the whole canvas, exactly".
bbox = fig.bbox_inches if TOP_ONLY else 'tight'
fig.savefig(f'{base}.png', dpi=400, bbox_inches=bbox)
fig.savefig(f'{base}.pdf', bbox_inches=bbox)
if TOP_ONLY:
    import json
    with open(f'{base}_frame.json', 'w') as fh:
        json.dump({'axes': TOP_AXES, 'figsize': list(TOP_FIGSIZE)}, fh, indent=1)
    print(f'written: {base}_frame.json')
print(f'written: {base}.{{png,pdf}}')
