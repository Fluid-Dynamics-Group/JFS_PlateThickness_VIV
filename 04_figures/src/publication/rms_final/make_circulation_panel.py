#!/usr/bin/env python3
"""Circulation of the two recirculation bubbles versus plate thickness t/D.

This is panel (b) of vorticity_final/critical_points_vs_thickness.py, pulled
out on its own: the RMS grid wants the circulation over its two columns and
nothing else, so the critical-point panel that used to sit above it is dropped
rather than cropped away, which keeps the axis proportions honest.

Data and styling are copied from that script unchanged -- same rows, same
regime bands (stable window 0.300 <= t/D <= 0.775), same JFM-like rcParams --
so the two figures cannot drift apart in what they claim.  The values are
plotted exactly as supplied; the normalisation of Gamma was not stated, so the
axis is labelled with a bare symbol.
"""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from matplotlib.transforms import blended_transform_factory

# ---------------------------------------------------------------------------
# Type size.  This panel is not read on its own -- it is placed as panel (a) of
# rms_thickness_grid at TOP_W = 9.0 in on a canvas 13.06 in wide, so what is
# drawn here is stretched by 9.0/(this figure's own tight width) and then shrunk
# by 382.6pt/13.06in when the grid prints.  Net, everything drawn here lands on
# the page at SHRINK times its drawn size, and the 13 pt axis names it used to
# carry came out at 6.9 pt while the grid's captions came out at 8.7.
#
# So sizes are stated the way the grid states them: as the size they should be
# ON THE PAGE, with sub() doing the conversion.  OWN_W is measured, not derived
# -- growing the type grows the tight bbox and so shrinks the stretch -- and
# every run prints what the sizes ACTUALLY landed at, so a stale OWN_W or a
# change to the grid's own width shows up instead of passing silently.
# ---------------------------------------------------------------------------
JFM_TEXT_W = 382.6 / 72.0    # \textwidth, inches
GRID_FIG_W = 13.06           # FIG_W of make_rms_grid.py
TOP_W_IN = 9.0               # TOP_W of make_rms_grid.py
OWN_W = 6.70                 # this figure's tight width, inches -- measured
SHRINK = (TOP_W_IN / OWN_W) * (JFM_TEXT_W / GRID_FIG_W)


def sub(printed_pt):
    """A size stated as it should PRINT, in the points this panel is drawn in."""
    return printed_pt / SHRINK


# The page sizes.  The two axis names are LABELLING and match the grid's
# captions; everything inside the frame is one step down, which is where it sat
# relative to them before as well -- only the whole ladder was too low.
PT_LABEL = 8.7               # Gamma, t/D  (= the grid's caption size)
PT_LETTER = 8.7              # the (a)
PT_INSIDE = 8.0              # tick numbers, legend, regime words, Re = 150
PT_THIN = 7.2                # the 'thin' tag under t/D = 0

X_CYL = -0.16                # plotting slot for the bare-cylinder reference
X_MIN, X_MAX = -0.24, 1.06   # t/D limits, as in the parent figure
T_STABLE_LO, T_STABLE_HI = 0.300, 0.775

# (t/D slot, upper bubble, lower bubble).  The t/D = 0 row of the supplied
# table is the bare cylinder and the t/D = 0.001 row is the thin plate; the
# t/D = 0.8 row is dropped, as there is no 0.8 case in the sweep.
circ = [
    (X_CYL,   0.00e+00, 1.96e-02),   # bare cylinder
    (0.000,   1.182032e-01, 2.50e-03),   # thin plate
    (0.100,   1.10e-01, 7.05e-03),
    (0.200,   1.05e-01, 1.53e-02),
    (0.300,   6.62e-02, 5.14e-03),
    (0.400,   4.66e-02, 4.13e-03),
    (0.500,   3.47e-02, 6.99e-03),
    (0.600,   1.87e-02, 1.24e-02),
    (0.700,   1.03e-02, 2.19e-02),
    (0.775,   1.53e-03, 1.55e-02),
    (1.000,   0.00e+00, 2.11e-02),
]

t = np.array([c[0] for c in circ])
gam_u = np.array([c[1] for c in circ])
gam_l = np.array([c[2] for c in circ])

mpl.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['STIXGeneral', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': sub(PT_INSIDE),
    'axes.linewidth': 0.9,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 4.5, 'ytick.major.size': 4.5,
    'xtick.minor.size': 2.5, 'ytick.minor.size': 2.5,
    'xtick.major.width': 0.9, 'ytick.major.width': 0.9,
    'legend.fancybox': False, 'legend.edgecolor': 'black',
    'legend.framealpha': 1.0, 'legend.borderpad': 0.45,
    'savefig.bbox': 'tight',
})

circ_series = [
    (gam_u, '#762A83', 'o', r'$\Gamma_{\mathrm{upper}}$'),
    (gam_l, '#111111', 's', r'$\Gamma_{\mathrm{lower}}$'),
]

C_UNSTABLE, T_UNSTABLE = '#F6DED9', '#8B3A3A'
C_STABLE,   T_STABLE = '#D8E6EF', '#1F4E5F'


def draw(ax, y, colour, marker, ms=5.5, lw=1.2):
    """solid line through the plate cases, dashed link to the cylinder case."""
    ax.plot(t[1:], y[1:], '-', color=colour, lw=lw, zorder=3)
    if np.isfinite(y[0]):
        ax.plot(t[:2], y[:2], '--', color=colour, lw=lw, dashes=(4, 2.4), zorder=3)
    ax.plot(t, y, linestyle='none', marker=marker, ms=ms, color=colour,
            mfc=colour, mec='black', mew=0.5, zorder=4)


fig, ax = plt.subplots(figsize=(6.6, 2.55))
fig.subplots_adjust(left=0.10, right=0.985, top=0.97, bottom=0.28)

regimes = [(X_MIN,       T_STABLE_LO, 'unstable', C_UNSTABLE, T_UNSTABLE),
           (T_STABLE_LO, T_STABLE_HI, 'stable',   C_STABLE,   T_STABLE),
           (T_STABLE_HI, X_MAX,       'unstable', C_UNSTABLE, T_UNSTABLE)]
for x0, x1, _, fc, _ in regimes:
    ax.axvspan(x0, x1, color=fc, alpha=0.55, lw=0, zorder=0)
ax.axvline(-0.08, color='0.45', lw=0.8, ls=(0, (1, 2)), zorder=1)
for xb in (T_STABLE_LO, T_STABLE_HI):
    ax.axvline(xb, color='0.35', lw=0.8, ls=(0, (5, 3)), zorder=1)

for y, colour, marker, _ in circ_series:
    draw(ax, y, colour, marker)

ax.set_xlim(X_MIN, X_MAX)
ax.set_ylim(-0.006, 0.130)
ax.set_ylabel(r'$\Gamma$', fontsize=sub(PT_LABEL))
ax.yaxis.set_major_locator(MultipleLocator(0.02))
ax.yaxis.set_minor_locator(MultipleLocator(0.01))

# The band names lived on the critical-point panel; without it they have to be
# carried here, or the shading is unexplained.
for x0, x1, lab, _, tc in regimes:
    ax.text(0.5 * (x0 + x1), 0.130 - 0.55 * 0.136 * sub(PT_INSIDE) / 72.0
            / (2.55 * (0.97 - 0.28)), lab, ha='center', va='center',
            fontsize=sub(PT_INSIDE), style='italic', color=tc, zorder=5)

ax.text(0.014, 0.935, '(a)', transform=ax.transAxes,
        fontsize=sub(PT_LETTER), ha='left', va='top', style='italic')
ax.text(0.135, 0.052, r'$Re=150$', fontsize=sub(PT_INSIDE), ha='center', va='center')

handles = [Line2D([], [], color=colour, lw=1.2, marker=marker, ms=5.5,
                  mfc=colour, mec='black', mew=0.5, label=label)
           for _, colour, marker, label in circ_series]
leg = ax.legend(handles=handles, loc='upper right', fontsize=sub(PT_INSIDE),
                handlelength=2.0, handletextpad=0.5, borderpad=0.4,
                labelspacing=0.35, bbox_to_anchor=(0.995, 0.90))
leg.get_frame().set_linewidth(0.8)

ticks = [X_CYL, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
labels = ['Cyl.', '0', '0.1', '0.2', '0.3', '0.4', '0.5', '0.6',
          '0.7', '0.8', '0.9', '1.0']
ax.set_xticks(ticks)
ax.set_xticklabels(labels)
ax.set_xlabel(r'$h/D$', fontsize=sub(PT_LABEL), labelpad=sub(PT_THIN) + 6)

blend = blended_transform_factory(ax.transData, ax.transAxes)
_AX_H_IN = 2.55 * (0.97 - 0.28)          # the axes' own height, inches
_thin_y = -(3.5 + sub(PT_INSIDE) + 3.0) / 72.0 / _AX_H_IN
ax.text(0.0, _thin_y, 'thin', ha='center', va='top', fontsize=sub(PT_THIN),
        style='italic', color='0.25', transform=blend)

fig.savefig('circulation_vs_thickness.png', dpi=400)
fig.savefig('circulation_vs_thickness.pdf')
print('written: circulation_vs_thickness.{png,pdf}')

# What this panel's type ACTUALLY prints at once the grid has placed it, so a
# stale OWN_W is visible rather than silent.
from PIL import Image as _Im                                    # noqa: E402
_w, _h = _Im.open('circulation_vs_thickness.png').size
_own = _w / 400.0
_real = (TOP_W_IN / _own) * (JFM_TEXT_W / GRID_FIG_W)
print(f'  own width {_own:.3f} in (OWN_W = {OWN_W}); '
      f'lands at x{_real:.4f} of drawn size')
for _name, _pt in (('axis names', PT_LABEL), ('the (a)', PT_LETTER),
                   ('inside type', PT_INSIDE), ("'thin'", PT_THIN)):
    print(f'  {_name:<12} wanted {_pt:4.1f} pt printed -> '
          f'{sub(_pt):5.1f} pt drawn -> {sub(_pt) * _real:4.1f} pt printed')
