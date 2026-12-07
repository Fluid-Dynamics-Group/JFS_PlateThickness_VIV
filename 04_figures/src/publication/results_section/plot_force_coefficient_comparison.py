#!/usr/bin/env python3
r"""
Three-panel comparison of the rigid-case force statistics against coating
thickness:  (a) mean drag, (b) RMS drag, (c) RMS lift.

Panels (a) and (c) carry the values of panels (c) and (d) of
`/home/iman/publication/thickness_analysis_combined_with_cylinder.png` EXACTLY --
same numbers, same linear axes, same shaded band on the lift panel, bare
cylinder at t/D = 0.  They are copied verbatim from
`/home/iman/publication/plot_thickness_analysis.py`, which owns them; nothing in
this file recomputes or overrides them.

These presentation changes were made afterwards, on request, and are the only
places this figure departs from the parent:
  * x ticks every 0.1 rather than every 0.2, on all three panels;
  * panel (c) runs from C_L,rms = -0.03 rather than 0, so the five steady-band
    points are not cut in half by the frame (the tick range is untouched);
  * every panel joins its plate series with a dashed line, the bare cylinder
    left off it.  Panel (b) draws its two unstable branches as SEPARATE lines:
    it plots no point inside the steady band -- those five cases are bounds, on
    the floor as open circles -- so one line across the band would join the
    branches through values that were never measured;
  * panel (b) likewise runs from 5e-7 rather than 1e-6, so its five bound
    markers are not cut in half by the frame either, and those markers are open
    circles rather than downward triangles (tick range untouched).
No plotted value moves.

Panel (b), the RMS drag, is the new one.  There is no published counterpart, so
it is measured here from the raw records.

How C_D,rms is measured
-----------------------
C_D is rebuilt from each run's raw OpenFOAM `forces` output (total_x) with the
normalisation auto-detected per file (rhoInf = 1000 -> /10; rho = 1 -> /0.01),
the start-up transient blanked, and the statistic taken over

    shedding cases : the LAST 5 COMPLETE LIFT CYCLES of the record
                     (an integer number of cycles, so the rms is not biased by a
                     partial period; the drag beats at 2f, so 5 lift cycles are
                     also 10 complete drag cycles)
    steady  cases  : the last 2 s (there is no cycle to count)

as the rms about a least-squares QUADRATIC through the window.  The quadratic
removes the residual convergence drift, which for the weak cases is far larger
than the fluctuation itself and would otherwise be reported as one: 0.775D gives
4.1e-4 raw against 2.4e-6 once the drift is out, i.e. 99.4% of the raw number is
drift.  On the saturated cases the quadratic changes nothing (bare cylinder
1.911e-2 raw vs 1.908e-2 detrended, 0.2%), and the answer is insensitive to the
window: 5 / 10 / 20 cycles agree to 3 significant figures.

    t/D        cylinder    0(thin)     0.1       0.2      0.3-0.7    0.775     1.0
    C_D,rms    1.908e-2   1.175e-3  7.211e-4  4.421e-5    < 1e-6   2.445e-6  6.628e-4

Steady band (t/D = 0.3 - 0.7): an upper bound, not a measurement
----------------------------------------------------------------
These wakes do not shed, so the true C_D,rms is zero.  What the records contain
is the residual drift of a solution that is still converging, and it keeps
falling as the run continues and as more of the trend is removed: raw
2.7e-5 - 4.4e-5, linear-detrended 3.4e-6 - 6.3e-6, quadratic-detrended
2.9e-7 - 5.8e-7.  On a log axis, plotting those as points would invent both a
level and a trend across the band, so they are drawn as open circles on the
floor of the panel: C_D,rms < 1e-6.  Open, not filled: they are declared bounds,
not measurements, and that is the only thing now separating them from the
measured points.

Panel (b) is logarithmic because the values span four and a half decades; on the
linear axis panels (a) and (c) use, every case except the bare cylinder would
collapse onto zero.

Sanity check of the measurement chain (`--remeasure`)
-----------------------------------------------------
The same recipe applied to the mean drag and the RMS lift reproduces the
published panels (a)/(c) plotted here, which is what qualifies it to be trusted
for panel (b):

    case     mean C_D  plotted    C_L,rms  plotted
    cylinder   1.3514   1.352      0.3765   0.377    ok
    thin       1.0846   1.082      0.4874   0.4789   ok (window)
    0.1D       1.0519   1.052      0.2815   0.2813   ok
    0.2D       1.0098   1.010      0.0373   0.0373   ok
    0.4D       0.9739   0.975      -        0.00019  ok
    0.5D       0.9732   0.974      -        0.00019  ok
    0.6D       0.9841   0.985      -        0.00019  ok
    0.7D       1.0051   1.005      -        0.00019  ok
    1.0D       0.8955   0.8955     0.1446   0.1446   ok
    0.3D       0.9866   0.898      -        0.0002   differs, see below
    0.775D     0.9324   0.937      0.00718  0.0114   differs, see below

Two points do not reproduce.  Both are left ALONE in this figure -- the plotted
values are the published ones -- but they are recorded here because the two
figures disagree with each other wherever they are both shown:

  0.3D mean C_D.  Every 0.3D record on this machine gives 0.9866 at the end of
  the run: `forces/0/force.dat` (total_x = 9.8663 -> /10) and the case's own
  `forceCoeff/0/coefficient_0.3D.dat` (Cd = 9.8663e-1, Aref = 0.02) agree
  exactly, and the duplicate run in /media/iman/Expansion2/0.3_new is
  byte-identical.  The 0.898 that is plotted has no surviving source
  (`Bubble_size_saddle_point/fix_rms_values.py`, cited as its provenance, is
  gone).

  0.775D C_L,rms.  The plotted 0.0114 is the oscillation AMPLITUDE at the end of
  that record (peak-to-peak 0.0216 -> amplitude 0.0108), not its rms, which is
  0.00718 over the same five cycles.  That case is also the one still growing
  when its run stops (t = 68.2 s), so either number is a snapshot rather than a
  saturated state.

Data provenance (paths as currently mounted; the Expansion2 / Expansion3 labels
are swapped with respect to tools/plot_rigid_drag_lift_v2.py)
    cylinder  Expansion2/thickness_analysis/force_element/cylinder_RMS   .../forces/0/cylinder.dat
    thin      Expansion2/.../thickness_analysis/force_element/thin_RMS   .../forces/0/thin.dat
    0.1D      ~/thickness_analysis/New_anlysis_new_mesh/0.1D  +  Expansion2 .../0.1D/.../new.dat
    0.2D      Expansion2/thickness_analysis/force_element/0.2D           .../forces/0/50_2.dat
    0.3D      Expansion2/thickness_analysis/force_element/0.3D           .../forces/0/force.dat
    0.4D      Expansion2/thickness_analysis/force_element/0.4D           .../forces/0/force_0.dat
    0.5D/0.6D Expansion2/.../thickness_analysis/force_element/{0.5D,0.6D} .../forces/0/force_0.dat
    0.7D      ~/thickness_analysis/New_anlysis_new_mesh/0.7D             .../forces/0/force_0.dat
    0.775D    Expansion3/ubuntu_system/0.775D                            .../forces/0/force_0.dat
    1.0D      Expansion3/full_cylinder_head   forceCoeff/0/coefficient_0.dat x 2.5
              (that run's Aref = 0.02 is wrong for its one-cell-thick mesh:
               span = 0.08 -> Aref = D*span = 0.008, so the printed coefficients
               are under-normalised by exactly 2.5; cross-checked against
               forcesC, mean F_x = 3.5819 N -> C_D = 3.5819/(0.5*1000*0.1*0.08)
               = 0.8955.)

The bare cylinder is the reference point of the sweep, not a member of it: its
mesh has D = 0.04 (Aref = D*span = 0.04*0.04) and nu = 2.6e-4, against D = 0.1
and nu = 6.6e-4 for the plate series.  Those are the same Re -- 0.04/2.6e-4 =
154 and 0.1/6.6e-4 = 152 -- so the comparison is at matched Re; only the length
scale and the reference area differ.  (An earlier note in this file claimed a
different Re; that was wrong.)  It is drawn as an
open square at t/D = 0, exactly as in the parent figure.

Usage
-----
    python3 plot_force_coefficient_comparison.py              # draw the figure
    python3 plot_force_coefficient_comparison.py --remeasure  # re-derive C_D,rms
                                                              # from the raw files
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, LogLocator

# --------------------------------------------------------------------------- #
# panels (a) and (c): VERBATIM from plot_thickness_analysis.py, panels (c)/(d).
# Do not "correct" these here -- that file owns them.
# panel (b): measured, see the recipe in the docstring.
# --------------------------------------------------------------------------- #
#            t/D    mean C_D   C_D,rms    C_L,rms   steady?
DATA = [
    (0.000,   1.082,   1.175e-3,  0.4789,    False),   # "thin"
    (0.100,   1.052,   7.211e-4,  0.2813,    False),
    (0.200,   1.010,   4.421e-5,  0.0373,    False),
    (0.300,   0.898,   np.nan,    0.0002,    True),
    (0.400,   0.975,   np.nan,    0.00019,   True),
    (0.500,   0.974,   np.nan,    0.00019,   True),
    (0.600,   0.985,   np.nan,    0.00019,   True),
    (0.700,   1.005,   np.nan,    0.00019,   True),
    (0.775,   0.937,   2.445e-6,  0.0114,    False),
    (1.000,   0.8955,  6.628e-4,  0.1446,    False),
]
CYL = dict(Cd=1.352, Cd_rms=1.908e-2, Cl_rms=0.377)   # bare-cylinder reference

CD_RMS_FLOOR = 1e-6      # declared upper bound for the steady band, panel (b)
# Panel (b) is drawn from BELOW the bound row, for the same reason panel (c)
# starts at -0.03: with the axis bottom AT the bound, the frame cut those five
# markers in half.  5e-7 is 0.3 of a decade below 1e-6, which puts the row 5.2%
# up the panel -- the same fraction of the height as the zero row in panel (c),
# so the two panels read alike.  The tick range is untouched: the lowest tick is
# still 1e-6, so nothing about the scale changes.
CD_RMS_BOTTOM = 1e-7     # the frame closes on a labelled decade

# --------------------------------------------------------------------------- #
# style -- identical to plot_thickness_analysis.py, the parent figure
# --------------------------------------------------------------------------- #
BLACK = "#000000"
# The bare cylinder is the one point in every panel that is NOT a member of the
# plate sweep, and it was carrying that distinction on shape alone (square vs
# circle).  It is now solid red -- face and edge both, no black rim -- so the
# reference point is separable from the sweep at a glance, in the same way and
# with the same colour as in panel (a) of the shedding-mode figure.
RED = "#FF0000"
SHADE = (240 / 255, 239 / 255, 233 / 255)
GRID = "#c9c9c9"
BAND = (0.249, 0.735)            # steady / no-shedding regime
XLIM = (-0.03, 1.06)
X_CYL = 0.0                      # as in the parent figure

# Revision 2026-08-23.  The composite build of this figure is pasted into the
# shedding-mode figure at ITS block width and the whole page is then set at
# \textwidth, so a size given here prints at  drawn_pt * (13.65 / ink width)
# / 2.766  -- about a third.  17 pt therefore printed at 5.6 pt and the tick
# numbers at 4.6, well under the caption (jfm.cls \footnotesize = 8.7 bp).
# Everything below is tripled to bring the row up to caption size, and the
# margins are opened to the width the bigger type needs.
# Revision 2026-08-24: the MARKERS are split between the two builds.  The type
# stays where the 2026-08-23 pass put it in both -- it had to grow to reach
# caption size -- but the dots grew with it, and inside the shedding-mode figure
# that made them half again the size they had been on a page where nothing else
# about that row changed.  The composite therefore goes back to the sizes it
# printed at before (8.5 / 11.0 / 9.5); the standalone figure, which the user
# has not asked about and which is set at a different magnification, keeps the
# larger ones.  Nothing about the data or the positions moves either way.
MS_BY_BUILD = {False: (13.0, 17.0, 15.0),     # standalone
               True: (8.5, 11.0, 9.5)}        # composite, as it was
MS_SERIES, MS_CYL, MS_BOUND = MS_BY_BUILD[False]

# Axis-name size, per build.  Both used to inherit font.size (27).  In the
# COMPOSITE build the crop of this figure is stretched to the shedding-mode
# figure's block width and then printed at 36.1 % of drawn size, so 27 pt came
# out at 8.8 pt on the page -- the same as that figure's captions, but sitting
# on panels only 1.6 in wide there instead of 6.6, which is why the row read as
# over-labelled next to the wake grid above it.  24.0 pt lands at 7.8 pt
# printed: a step below the caption size, which is where a panel's axis names
# belong when the panel is a third the width of the ones above it.  The
# standalone build, set at its own magnification, is untouched at 27.
# Revision 2026-08-24.
# Second pass, same day: 24.0 was still reading large against the wake grid, so
# the axis names go to 21.5 (7.0 pt printed) and the tick NUMBERS -- which had
# stayed at font.size and were the largest type in the row -- come down with
# them to 20.3 (6.6 pt printed).  Numbers a step under their own axis name is
# the ladder the rest of the page uses.  Both standalone entries are the old
# inherited 27, so that build is unchanged.
LAB_FS_BY_BUILD = {False: 27.0, True: 21.5}
TICK_FS_BY_BUILD = {False: 27.0, True: 20.3}
LAB_FS = LAB_FS_BY_BUILD[False]
TICK_FS = TICK_FS_BY_BUILD[False]

plt.rcParams.update({
    "font.size": 27, "axes.grid": False, "grid.color": GRID,
    "grid.linewidth": 1.3, "axes.axisbelow": True, "axes.linewidth": 2.0,
    "axes.edgecolor": BLACK, "axes.labelcolor": BLACK,
    "text.color": BLACK, "xtick.color": BLACK, "ytick.color": BLACK,
    # Revision 2026-08-20: ticks point INTO the axes, on every panel of the
    # shedding-mode figure this row is the bottom of.
    "xtick.direction": "in", "ytick.direction": "in",
})


# Set by build(): the composite row is pasted into the shedding-mode figure
# three panels to a page block, so each panel is about 1.6 in wide in print.
COMPOSITE = False


# y = 0.925, not 0.955 (revision 2026-08-24): at caption size the word is
# 0.40 in tall on a 3.36 in axis, so centred on 0.955 its top crossed the frame.
def label_regimes(ax, y=0.925, fs=29.5):
    """`stable` over the shaded band, `unstable` over the two white regions.

    Revision 2026-08-23: in the COMPOSITE build only `stable` is written.
    At caption size (the floor this figure now works to) `unstable stable
    unstable` is 4.4 in of type across a 4.6 in panel and the three words run
    into each other -- which is what the reader saw.  The band the word names
    is shaded, the two branches either side of it are not, and panel (a) of
    the parent figure names all three regimes in full directly above this row,
    so nothing is lost by writing only the exception here.  The standalone
    build, whose panels carry titles and a legend of their own, keeps all
    three.
    """
    # Upright, not italic (revision 2026-08-20): the figure now sets every
    # word of running text in the roman face, and only the symbols are sloped.
    kw = dict(ha="center", va="center", fontsize=fs, style="normal",
              color=BLACK, transform=ax.get_xaxis_transform(), zorder=6)
    ax.text(0.492, y, "stable", **kw)
    if not COMPOSITE:
        ax.text(0.120, y, "unstable", **kw)
        ax.text(0.888, y, "unstable", **kw)


def frame(ax, title, ylab, band=True):
    """`band` follows the parent figure: shaded on the panels where the steady
    regime is the point being made, plain on the mean-drag panel.

    `title` is None in the composite build: inside the big shedding-mode figure
    these three panels are the bottom row of ONE figure, so a second set of
    (a)/(b)/(c) titles over them would clash with that figure's own lettering.
    """
    if band:
        ax.axvspan(*BAND, color=SHADE, zorder=0)
        label_regimes(ax)
    if title:
        ax.set_title(title, fontsize=27, pad=10)
    ax.set_xlabel(r"$h/D$", fontsize=LAB_FS)
    ax.set_ylabel(ylab, fontsize=LAB_FS)
    ax.set_xlim(*XLIM)
    # Eleven labels 0.1 apart crowded the axis, so the odd thicknesses keep
    # their tick but lose their number: majors (numbered) every 0.2, minors
    # (unnumbered) at 0.1, 0.3, ... so every case still has a tick to be read
    # against.  Revision 2026-08-20.
    ax.set_xticks(np.arange(0.0, 1.001, 0.2))
    ax.set_xticks(np.arange(0.1, 0.951, 0.2), minor=True)
    # Every tick on the panel -- both axes, major and minor -- is drawn into
    # the frame (revision 2026-08-20, second pass), and the ordinate gains an
    # unnumbered minor between its numbers to match the abscissa.  A log axis
    # gets its decade subdivisions from the locator set where it is scaled, so
    # only the linear panels take AutoMinorLocator here.
    if ax.get_yscale() == "linear":
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", labelsize=TICK_FS, pad=5.0)
    ax.tick_params(which="major", length=9.0, width=2.0)
    ax.tick_params(which="minor", length=5.0, width=1.5)


def connect(ax, x, y, steady):
    """Dashed line through consecutive points of the SAME regime, nothing else.

    A run stops at every stable/unstable boundary, so no dash ever crosses from
    the shedding branch into the steady band or back out of it: those two states
    are not one curve sampled more finely, and a segment spanning them would
    draw a transition that the sweep does not resolve.  Inside a run the points
    ARE joined -- including the five steady cases, which share one state and one
    value.  The bare cylinder is never on any of these lines (see `series`).
    """
    o = np.argsort(x)
    xs, ys, st = np.asarray(x)[o], np.asarray(y)[o], np.asarray(steady)[o]
    edges = np.flatnonzero(st[1:] != st[:-1]) + 1
    for seg in np.split(np.arange(len(xs)), edges):
        if len(seg) > 1:
            ax.plot(xs[seg], ys[seg], ls="--", color=BLACK,
                    lw=1.3, dashes=(5, 3), zorder=2)


def series(ax, x, y, cylval, steady=None, connect_pts=True):
    """Markers for the plate sweep plus the bare-cylinder reference.

    The bare cylinder is deliberately left off the dashed line -- it is a
    different body, not the h/D -> 0 limit of this sweep, and the thin plate
    already occupies that end of the line.  It is drawn FILLED and RED, so both
    its shape and its colour separate it from the black plate sweep.
    """
    if connect_pts and steady is not None:
        connect(ax, x, y, steady)
    ax.plot(x, y, "o", color=BLACK, ms=MS_SERIES, ls="none", zorder=3)
    ax.plot(X_CYL, cylval, "s", mfc=RED, mec=RED, mew=1.8, ms=MS_CYL,
            ls="none", zorder=4)


def bounds(ax, x, floor):
    """Steady band: no periodic component -- draw an upper bound on the floor.

    Filled circles, matching the measured series exactly (requested 2026-08-18:
    the five steady cases were open and read as hollow / missing data at print
    size).  What separates them from measurements is therefore no longer the
    marker but the caption and the panel text: these five are declared bounds,
    C_D,rms < 1e-6, and the dashed line joining them is flat at that declared
    level.  They do not need clip_on=False -- the axis starts below them, so
    they sit clear of the frame instead of on it.
    """
    ax.plot(x, np.full_like(x, floor), "o", mfc=BLACK, mec=BLACK, mew=1.6,
            ms=MS_BOUND, ls="none", zorder=3)


def build(data, cyl, composite=False):
    """`composite=True`: the variant that goes inside the big shedding-mode
    figure (`vorticity_final/make_vorticity_grid_final.py`).  Same data, same
    axes, but with the per-panel titles and the shared legend dropped -- that
    figure letters its own panels and carries the marker key in its caption, so
    both would be duplicated inside it."""
    global COMPOSITE, MS_SERIES, MS_CYL, MS_BOUND, LAB_FS, TICK_FS
    COMPOSITE = composite
    MS_SERIES, MS_CYL, MS_BOUND = MS_BY_BUILD[composite]
    LAB_FS = LAB_FS_BY_BUILD[composite]
    TICK_FS = TICK_FS_BY_BUILD[composite]
    tD = np.array([r[0] for r in data])
    cd = np.array([r[1] for r in data])
    cd_rms = np.array([r[2] for r in data])
    cl_rms = np.array([r[3] for r in data])
    steady = np.array([r[4] for r in data])

    # 15.4 x 4.1, not 15.4 x 5.4: inside the shedding-mode figure this row is
    # scaled to the page-block width, so its own aspect ratio is what sets how
    # much height it takes there.  At 5.4 the three panels were taller than they
    # were wide once scaled, which stretched every curve vertically and pushed
    # the wake grid up the page.
    fig, axs = plt.subplots(1, 3, figsize=(15.4, 4.6))
    ttl = (lambda t: None) if composite else (lambda t: t)

    # ---- (a) mean drag -- parent figure panel (c), unchanged ---------------
    # The steady band is shaded here as well now (revision 2026-08-20): the
    # mean drag is read against the same three regimes as the other two panels,
    # so leaving it plain made this one panel answer a different question.  The
    # top is opened to 1.6 to make room for the regime words above the bare
    # cylinder's square, which sits at 1.352.
    ax = axs[0]
    frame(ax, ttl(r"(a)  Mean drag coefficient"), r"$\overline{C_D}$",
          band=True)
    ax.set_ylim(0.0, 1.6)
    ax.set_yticks(np.arange(0, 1.61, 0.2))
    series(ax, tD, cd, cyl["Cd"], steady=steady)

    # ---- (b) RMS drag -- the new panel, logarithmic ------------------------
    # log because the values span four and a half decades: on the linear axis
    # (a) and (c) use, every case but the bare cylinder would sit on zero.  The
    # half decade above the top tick is the headroom the regime labels need.
    #
    # The dashed line runs through the five bound markers as well: they are one
    # regime at one declared level, so joining them says exactly that.  It stops
    # at both band edges, so nothing connects a bound to a measurement.
    ax = axs[1]
    frame(ax, ttl(r"(b)  RMS drag coefficient"), r"$C_{D,\,\mathrm{rms}}$")
    ax.set_yscale("log")
    # Both ends on a labelled decade (revision 2026-08-20, second pass): the
    # axis runs 1e-7 .. 1e0 instead of closing at the unlabelled 5e-7 and 3e-1.
    # The bound markers sit at 1e-6, a full decade clear of the bottom frame,
    # and the decade above 1e-1 is the headroom the regime words need.
    ax.set_ylim(CD_RMS_BOTTOM, 1e0)
    ax.set_yticks(np.logspace(-7, 0, 8))
    ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=tuple(np.arange(2, 10) * 0.1),
                                          numticks=100))
    y_b = np.where(steady, CD_RMS_FLOOR, cd_rms)
    connect(ax, tD, y_b, steady)
    series(ax, tD[~steady], cd_rms[~steady], cyl["Cd_rms"], connect_pts=False)
    bounds(ax, tD[steady], CD_RMS_FLOOR)

    # ---- (c) RMS lift -- parent figure panel (d), unchanged ----------------
    ax = axs[2]
    frame(ax, ttl(r"(c)  RMS lift coefficient"), r"$C_{L,\,\mathrm{rms}}$")
    # Bottom below zero on purpose: the steady band sits at C_L,rms ~ 1e-3, so
    # with the axis at 0.0 the frame cut those five markers in half.  Revision
    # 2026-08-20 (second pass): that clearance is now a WHOLE division, so both
    # ends of the frame are labelled ticks -- -0.10 and 0.60 -- rather than the
    # unlabelled -0.03 and 0.52 they were.
    ax.set_ylim(-0.1, 0.6)
    ax.set_yticks(np.arange(-0.1, 0.601, 0.1))
    series(ax, tD, cl_rms, cyl["Cl_rms"], steady=steady)

    # ---- shared legend -----------------------------------------------------
    if not composite:
        handles = [
            Line2D([0], [0], color=BLACK, lw=0, marker="o", ms=MS_SERIES,
                   label=r"thin $\rightarrow 1.0D$"),
            Line2D([0], [0], color=RED, lw=0, marker="s", mfc=RED,
                   mec=RED, mew=1.8, ms=MS_CYL, label="bare cylinder"),
            Line2D([0], [0], color=BLACK, lw=0, marker="o", mfc=BLACK,
                   mec=BLACK, mew=1.6, ms=MS_BOUND,
                   label="upper bound, panel (b) (steady wake, no shedding)"),
        ]
        fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
                   fontsize=29.5, bbox_to_anchor=(0.5, 0.995))

    # No caption inside the figure -- it lives in the LaTeX \caption instead,
    # see force_coefficients_vs_thickness_caption.tex next to this file.
    fig.subplots_adjust(left=0.082, right=0.990,
                        top=0.965 if composite else 0.770,
                        bottom=0.235, wspace=0.38)
    return fig


# --------------------------------------------------------------------------- #
# optional: re-derive the table above straight from the raw force files
# --------------------------------------------------------------------------- #
FE = P("/media/iman/Expansion2/thickness_analysis/force_element")
NFE = P("/media/iman/Expansion2/thickness_analysis/thickness_analysis/force_element")
OLD = P("/home/iman/thickness_analysis/New_anlysis_new_mesh")
FCH = P("/media/iman/Expansion3/full_cylinder_head")

SOURCES = [   # label, t/D, force file(s), forced normalisation factor
    ("cylinder", None, f"{FE}/cylinder_RMS/postProcessing/forces/0/cylinder.dat", 0.8),
    ("thin",   0.0,   f"{NFE}/thin_RMS/postProcessing/forces/0/thin.dat", None),
    ("0.1D",   0.1,   [f"{OLD}/0.1D/postProcessing/forces/0/force_0.dat",
                       f"{FE}/0.1D/postProcessing/forces/0/new.dat"], None),
    ("0.2D",   0.2,   f"{FE}/0.2D/postProcessing/forces/0/50_2.dat", None),
    ("0.3D",   0.3,   f"{FE}/0.3D/postProcessing/forces/0/force.dat", None),
    ("0.4D",   0.4,   f"{FE}/0.4D/postProcessing/forces/0/force_0.dat", None),
    ("0.5D",   0.5,   f"{NFE}/0.5D/postProcessing/forces/0/force_0.dat", None),
    ("0.6D",   0.6,   f"{NFE}/0.6D/postProcessing/forces/0/force_0.dat", None),
    ("0.7D",   0.7,   f"{OLD}/0.7D/postProcessing/forces/0/force_0.dat", None),
    ("0.775D", 0.775, f"{P('/media/iman/Expansion3/ubuntu_system')}/0.775D"
                      f"/postProcessing/forces/0/force_0.dat", None),
]
N_CYCLES = 5
STEADY_CL_STD = 1e-5


def load(path, factor=None):
    paths = [path] if isinstance(path, str) else list(path)
    parts, tmax = [], -np.inf
    for p in paths:
        a = np.loadtxt(p, comments="#")
        a = a[np.argsort(a[:, 0])]
        a = a[a[:, 0] > tmax]                 # earlier files win on overlap
        if len(a):
            parts.append(a)
            tmax = a[-1, 0]
    d = np.vstack(parts)
    d = d[np.argsort(d[:, 0])]
    _, u = np.unique(d[:, 0], return_index=True)
    d = d[u]
    t, fx, fy = d[:, 0], d[:, 1], d[:, 2]
    if factor is None:
        factor = 10.0 if np.median(np.abs(fx[t >= 0.6 * t[-1]])) > 1.0 else 0.01
    cd, cl = fx / factor, fy / factor
    off = (np.abs(cd) > 1.7) | (np.abs(cl) > 1.0)         # start-up transient
    if off.any():
        cut = np.max(np.where(off)[0]) + 2
        cd[:cut] = np.nan
        cl[:cut] = np.nan
    ok = np.isfinite(cd) & np.isfinite(cl)
    return t[ok], cd[ok], cl[ok]


def load_full_cylinder_head():
    """t/D = 1.0: its `forces` output is all zeros, so use forceCoeff x 2.5."""
    d = np.loadtxt(f"{FCH}/postProcessing/forceCoeff/0/coefficient_0.dat",
                   comments="#")
    d = d[np.argsort(d[:, 0])]
    _, u = np.unique(d[:, 0], return_index=True)
    d = d[u]
    m = d[:, 0] > 5.0
    return d[m, 0], d[m, 1] * 2.5, d[m, 4] * 2.5


def upward_crossings(t, s):
    s = s - np.mean(s)
    sg = np.sign(s)
    i = np.where((sg[:-1] < 0) & (sg[1:] >= 0))[0]
    return t[i] + (t[i + 1] - t[i]) * (-s[i]) / (s[i + 1] - s[i])


def detrended_rms(t, y, deg=2):
    tt = (t - t.mean()) / (np.ptp(t) / 2)
    return float(np.sqrt(np.mean((y - np.polyval(np.polyfit(tt, y, deg), tt)) ** 2)))


def measure(label, t, cd, cl):
    steady = np.std(cl[t >= t[-1] - 2.0]) < STEADY_CL_STD
    if steady:
        t0, t1, n = t[-1] - 2.0, t[-1], 0
    else:
        tail = t >= t[-1] - 40.0
        zc = upward_crossings(t[tail], cl[tail])
        n = min(N_CYCLES, len(zc) - 1)
        t0, t1 = zc[-1 - n], zc[-1]
    m = (t >= t0) & (t <= t1)
    tw, d, l = t[m], cd[m], cl[m]
    return dict(label=label, steady=bool(steady), t0=t0, t1=t1, ncyc=n,
                cd_mean=float(d.mean()), cd_rms=detrended_rms(tw, d),
                cl_rms=float(np.sqrt(np.mean(l ** 2))),
                cl_rms_fluc=detrended_rms(tw, l), t_end=float(t[-1]))


def remeasure():
    rows = []
    for label, tD, path, factor in SOURCES:
        rows.append((tD, measure(label, *load(path, factor))))
    rows.append((1.0, measure("1.0D", *load_full_cylinder_head())))
    hdr = (f"{'case':<10}{'t/D':>7}{'t_end':>7}{'window [s]':>16}{'cyc':>5}"
           f"{'mean C_D':>10}{'C_D,rms':>11}{'C_L,rms':>11}{'C_L,rms fl':>12}")
    print(hdr)
    print("-" * len(hdr))
    for tD, r in rows:
        print(f"{r['label']:<10}{('ref' if tD is None else f'{tD:g}'):>7}"
              f"{r['t_end']:>7.1f}"
              f"{f'{r[chr(116) + chr(48)]:.2f} - {r[chr(116) + chr(49)]:.2f}':>16}"
              f"{r['ncyc']:>5}{r['cd_mean']:>10.4f}{r['cd_rms']:>11.3e}"
              f"{r['cl_rms']:>11.3e}{r['cl_rms_fluc']:>12.3e}")
    print("\n(steady cases: C_D,rms / C_L,rms above are upper bounds -- the "
          "residual\n convergence drift of a non-shedding wake, not a "
          "fluctuation.)")
    return rows


if __name__ == "__main__":
    if "--remeasure" in sys.argv:
        remeasure()
    for composite in (False, True):
        fig = build(DATA, CYL, composite=composite)
        stem = ("force_coefficients_vs_thickness_composite" if composite
                else "force_coefficients_vs_thickness")
        for ext in ("png", "pdf"):
            out = f"{P('/home/iman/publication/results_section')}/{stem}.{ext}"
            fig.savefig(out, dpi=300, facecolor="white")
            print("saved:", out)
        plt.close(fig)
