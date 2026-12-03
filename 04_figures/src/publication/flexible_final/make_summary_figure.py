#!/usr/bin/env python3
"""One summary figure for the flexible splitter plate: 8 panels, 3 rows.

    row 1   (a) Y_tip and F  vs U_p*        (b) same vs h/D
    row 2   (c) CD_mean  (d) CD_rms  (e) CL_rms   -- vs U_p*   (category 2)
    row 3   (f) CD_mean  (g) CD_rms  (h) CL_rms   -- vs h/D    (category 1)

Windowing
---------
Every number is taken from the CONVERGED tail of each record -- the last
WIN = 5 s, never earlier than the release at t = 4 s -- and never from the
whole trace.  That matters for the suppressed/decaying cases: their largest
excursion is the release kick at t = 4 s, which is an initial condition, not a
response.  For the flutter cases and for category 1 the tail value is
window-independent to a few percent (checked at 2 s / 5 s / 10 s), i.e. it is a
saturated limit cycle.

Non-dimensionalisation
----------------------
Both plotted quantities are already non-dimensional and are labelled by the
bare symbol: Y_tip = y_tip / D and F = f D / U (D = 0.1 m, U = 1 m/s).

Right-hand axis
---------------
Rows 1(a) and 1(b) carry the wake/shedding frequency on a second, colour-keyed
axis.  It is drawn ONLY where the wake genuinely oscillates: where the h/D = 0.3
geometry keeps the wake suppressed the lift record is flat at C_L,rms ~ 1e-4,
so those stations carry no point rather than a meaningless spectral peak.  f is
taken from C_L (U_p* = 90 replaced 100 on 2026-09-26; the 100 run had lost its
force record to a solver exception, and its f came from the tip motion).  The scale runs from F_LO to F_HI in constant steps of F_STEP, so it
begins and ends ON a labelled tick and every gap between numbers is equal; the
same range serves both panels of the row, which is what lets their frequencies
be compared by eye.

Both panels of row 1 also carry the first THREE in-vacuo natural frequencies of
the plate, in the same non-dimensional form, following Fig. 10(b) of Furquan &
Mittal (flexible splitter plate at low Re).  The structural operating point is
set by f_n1 = U / (U_p* D) for the h/D = 0.3 plate (Table 2 of the methods), so
the first mode is exactly F_n^1 = 1 / U_p* and the Euler-Bernoulli cantilever
eigenvalues (beta_n L = 1.875104, 4.694091, 7.854757) give
F_n^2 = 6.2669 / U_p* and F_n^3 = 17.5475 / U_p*.

In panel (a) U_p* is the abscissa, so the three modes are rectangular
hyperbolae.  In panel (b) they are three horizontal lines: category 1 holds the
structural operating point at U_p* = 25 and varies the geometry alone (E ~ h^-2
keeps f_n,p constant), so F_n^1 = 0.0400 and F_n^2 = 0.2507 whatever h/D is --
F_n^3 = 0.7019 is off the top of the axis and is not drawn there.

All panels are linear in y and share one marker style.  Every DATA series is
drawn with a solid connecting line; a broken line anywhere in the figure is an
in-vacuo mode, never a measurement, and the three modes carry three different
patterns (dotted, dashed, dash-dot) so they read apart away from their labels.
Colour keys the series rather than the panel: blue for tip displacement, red
for frequency and for the modes that share its axis, black for the loads of
rows 2 and 3, which need no colour of their own.  The panel letters sit outside
the frames, so the only in-panel text anywhere is the mode labels of row 1.
Two variants
------------
Run with no argument for the default figure, in which the colour key of rows
1(a) and 1(b) runs over the whole y axis on each side -- axis label, tick marks
and tick numbers.  Run with ``--ticks-only`` for the restrained variant, in
which ONLY the ticks and their numbers are coloured: the axis labels and the
right-hand spine stay black, so the colour does no more than say which set of
numbers belongs to which series.  The two variants are written under different
file names and are otherwise identical.
"""
import os
import sys

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SER = os.path.join(HERE, "series")

TICKS_ONLY = "--ticks-only" in sys.argv[1:]
STEM = "fig_flexible_summary_ticks" if TICKS_ONLY else "fig_flexible_summary"

D = 0.1              # cylinder diameter          [m]
U = 1.0              # free-stream speed          [m/s]
T_REL = 4.0          # inlet ramp / release time  [s]
WIN = 5.0            # converged tail window      [s]
FWIN = 10.0          # window for spectral peaks  [s]

CAT1 = [("c1_t01d", 0.1),
        ("c1_t02d", 0.2),
        ("c1_t03d", 0.3)]

CAT2 = [("c2_UP5", 5), ("c2_UP15", 15), ("c2_UP25", 25), ("c2_UP30", 30),
        ("c2_UP35", 35), ("c2_UP50", 50), ("c2_UP70", 70), ("c2_UP90", 90)]

SUSTAINED = {"c1_t01d", "c1_t02d",
             "c2_UP30", "c2_UP35", "c2_UP50", "c2_UP70", "c2_UP90"}
SHEDS = {"c1_t01d", "c1_t02d",
         "c2_UP30", "c2_UP35", "c2_UP50", "c2_UP70", "c2_UP100"}

# Euler-Bernoulli cantilever: omega_n ~ (beta_n L)^2, so the second in-vacuo
# mode sits at a fixed multiple of the first whatever the thickness is.
MODE21 = (4.694091 / 1.875104) ** 2          # = 6.2669
MODE31 = (7.854757 / 1.875104) ** 2          # = 17.5475

# The in-vacuo plate modes are the ONLY broken lines anywhere in the figure:
# every data series is solid, so a dash pattern always means "structure", never
# "data", and the three patterns differ so the modes read apart where they are
# far from their labels.
MODE_MULT = {1: 1.0, 2: MODE21, 3: MODE31}
MODE_DASH = {1: (0, (1.4, 1.8)),                 # dotted
             2: (0, (5.5, 2.2)),                 # dashed
             3: (0, (5.5, 1.8, 1.2, 1.8))}       # dash-dot
LAB_Y = {1: 0.90, 2: 0.90, 3: 0.57}   # label height, as a fraction of the F span

INK = "#1a1a19"
MARK = "#0343DF"                      # tip displacement, rows 1(a) and 1(b)
LOAD = INK                            # the load panels, rows 2 and 3
FREQ = "#FF0000"                      # everything on the right-hand axis

# In the ticks-only variant the tick NUMBERS fall back to the ink: the colour
# key is then carried by the axis label and the tick marks alone.
NUM_MARK = INK if TICKS_ONLY else MARK
NUM_FREQ = INK if TICKS_ONLY else FREQ

MS = 7.0                              # one marker style everywhere
LW = 1.0                              # one line style everywhere

# --------------------------------------------------------------- type size --
# Revision 2026-08-24: every piece of type in this figure -- tick numbers, axis
# labels, panel letters and the F_n^1 / F_n^2 / F_n^3 mode labels -- is set at
# the size the CAPTION under it prints at.  It was 9 - 12 pt drawn on a 9.2 in
# canvas that goes on the page at 5.31 in, so it printed at 5.2 - 6.9 pt,
# well under the caption and the reason the mode labels could not be read.
#
# jfm.cls: \textwidth = 382.6 pt (measured off JFM_first_layout.pdf) and
# \footnotesize -- what the caption package sets a figure caption in -- is
# 8.7 bp.  State a size as the size it should be ON THE PAGE and let jfm()
# scale it to the points this canvas has to be drawn in.  The same rule is
# followed by bubble_streams_final/make_wake_grid.py and by the shedding-mode
# figure, so all three set in one size.
JFM_TEXT_W = 382.6 / 72.0             # \textwidth, inches
CAPTION_PT = 8.7                      # jfm.cls \footnotesize
FIG_W = 9.2                           # this canvas (see plt.figure below)
# What actually reaches the page is wider than the canvas: the figure is saved
# with bbox_inches="tight", which does not crop to the canvas but to the INK,
# and the y labels of the left-hand column hang outside it.  jfm() has to scale
# by the width of the saved file, not of the canvas, or every size on the page
# comes out 4 % small.  Measured off the run: re-measure if the layout changes.
PRINT_W = 9.55


def jfm(printed_pt):
    """A size stated as it should PRINT, in the points this canvas is drawn in."""
    return printed_pt * PRINT_W / JFM_TEXT_W


CAP_FS = jfm(CAPTION_PT)              # every piece of type in the figure

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": CAP_FS,
    "axes.linewidth": 0.9,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": False, "ytick.right": True,   # no ticks on the top spine
    # tick lengths and pads follow the type: at caption size the old 3.8 pt
    # mark and 2.5 pt gap were half the height of the number beside them
    "xtick.major.size": 5.6, "ytick.major.size": 5.6,
    "xtick.minor.size": 3.1, "ytick.minor.size": 3.1,
    "xtick.major.pad": 3.5, "ytick.major.pad": 3.5,
    "axes.labelpad": 3.0,
    "axes.grid": False,
    "axes.axisbelow": True,
    "savefig.facecolor": "white",
})


# ------------------------------------------------------------------ data ---
def dominant(t, y, pad=8):
    """Spectral peak [Hz]: Hanning window, zero pad, parabolic refinement."""
    if len(t) < 64:
        return np.nan
    y = y - y.mean()
    n = len(y) * pad
    s = np.abs(np.fft.rfft(y * np.hanning(len(y)), n=n))
    f = np.fft.rfftfreq(n, np.median(np.diff(t)))
    s[0] = 0.0
    i = int(np.argmax(s))
    if 0 < i < len(s) - 1:
        a, b, c = s[i - 1], s[i], s[i + 1]
        den = a - 2 * b + c
        if den:
            i = i + 0.5 * (a - c) / den
    return float(np.interp(i, np.arange(len(f)), f))


def measure(tag):
    """Converged-tail statistics of one case."""
    d = np.load(os.path.join(SER, f"{tag}.npz"), allow_pickle=True)
    t, uy = d["t_tip"], d["uy"]
    tf, cd, cl = d["t_f"], d["cd"], d["cl"]
    r = {"tag": tag, "t_end": float(t[-1])}

    m = t >= max(T_REL, t[-1] - WIN)
    r["t0"], r["t1"] = float(t[m][0]), float(t[-1])
    r["Ay_max"] = float(np.max(np.abs(uy[m])) / D)
    r["Ay_rms"] = float(np.std(uy[m]) / D)
    mf = t >= max(T_REL + 4.0, t[-1] - FWIN)
    r["f_tip"] = dominant(t[mf], uy[mf])

    if len(tf):
        m = tf >= max(T_REL, tf[-1] - WIN)
        r["CD_mean"] = float(np.mean(cd[m]))
        r["CD_rms"] = float(np.std(cd[m]))
        r["CL_rms"] = float(np.std(cl[m]))
        mf = tf >= max(T_REL + 4.0, tf[-1] - FWIN)
        r["f_CL"] = dominant(tf[mf], cl[mf])
    else:
        r["CD_mean"] = r["CD_rms"] = r["CL_rms"] = r["f_CL"] = np.nan

    # the shedding line: from C_L where the force record exists, from the tip
    # motion for the one run that lost it
    r["f_shed"] = r["f_CL"] if np.isfinite(r["f_CL"]) else r["f_tip"]
    r["F_shed"] = r["f_shed"] * D / U          # F = f D / U
    r["f_from_tip"] = not np.isfinite(r["f_CL"])
    r["sheds"] = tag in SHEDS
    r["sustained"] = tag in SUSTAINED
    return r


M = {tag: measure(tag) for tag, _ in CAT1 + CAT2}


# ----------------------------------------------------------------- axes ----
def up_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(4.0, 130.0)
    ax.set_xticks([5, 10, 25, 50, 100])
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.get_xaxis().set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_xlabel(r"$U_p^{*}$", fontsize=CAP_FS)


def hd_axis(ax):
    ax.set_xlim(0.05, 0.35)
    ax.set_xticks([0.1, 0.2, 0.3])
    ax.xaxis.set_minor_locator(mpl.ticker.MultipleLocator(0.05))
    ax.set_xlabel(r"$h/D$", fontsize=CAP_FS)


def stamp_out(ax, s, y=1.015):
    """Panel letter ABOVE the frame, at the left spine.

    No letter sits inside a box: nothing then competes with the data or has to
    be masked by a white patch.  Every letter uses the same axes-fraction
    height and the same x, so the letters of one row line up horizontally
    whatever the panel content.
    """
    ax.text(0.0, y, s, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=CAP_FS, zorder=8)


def points(ax, x, y, color=MARK, line=None):
    """The one point-and-line style used by every panel.

    Marker size and line style are identical everywhere; only the colour
    changes, and the connecting line defaults to the colour of the points it
    joins, so each series reads as one object.  The line is solid: broken lines
    are reserved for the in-vacuo modes, which are not data.
    """
    ax.plot(x, y, ls="-", lw=LW, color=color if line is None else line,
            zorder=2)
    ax.plot(x, y, "o", ms=MS, ls="none", color=color, mfc=color, mec="none",
            zorder=5)


def ylabel(ax, text, fontsize=CAP_FS, labelpad=6.5, color=INK, tickcolor=None,
           numcolor=None):
    """Left-hand axis: label in `color`, tick marks in `tickcolor`, tick
    numbers in `numcolor` (each falling back to the ink).

    On the twinned panels (a) and (b) the left-hand axis is blue against the
    red frequency axis on the right, so the two y axes read apart at a glance.
    Which parts carry that colour is the difference between the two variants of
    the figure: the default colours the numbers too, ``--ticks-only`` leaves
    them black.  The load panels are black throughout.

    `labelpad` is measured from the tick labels, so it also sets the gap that
    keeps a long symbol such as C_{D,rms} off its own numbers.
    """
    ax.set_ylabel(text, fontsize=fontsize, color=color, labelpad=labelpad)
    ax.tick_params(axis="y", which="both",
                   color=INK if tickcolor is None else tickcolor,
                   labelcolor=INK if numcolor is None else numcolor)


def yscale(ax, lo, hi, step):
    """Fix the left-hand y range so both ends land ON a labelled tick.

    `lo` and `hi` are multiples of `step`, so the bottom and top spines sit
    exactly on the first and last number of the axis -- no floating edge.

    Several panels have their smallest value at or within a rounding error of
    zero (C_rms of the suppressed cases, Y_tip below onset).  Putting the floor
    at zero would leave those markers ON the bottom spine, so for those panels
    `lo` is one full step BELOW zero: the frame then coincides with a real tick
    and the data still clears it.  Where the data floor is comfortably above
    zero (the mean-drag panels) `lo` is simply the round number below it.

    A single minor tick is placed between consecutive numbers on every panel.
    """
    ax.set_ylim(lo, hi)
    ax.yaxis.set_major_locator(mpl.ticker.MultipleLocator(step))
    ax.yaxis.set_minor_locator(mpl.ticker.AutoMinorLocator(2))


# One constant step from the first number to the last: the axis begins and
# ends ON a labelled tick and every gap between numbers is the same, so the
# right-hand scale is read the same way anywhere along it.
F_LO, F_HI, F_STEP = 0.00, 0.28, 0.04
F_LIM = (F_LO, F_HI)
F_TICKS = list(np.round(np.arange(F_LO, F_HI + 0.5 * F_STEP, F_STEP), 10))


def freq_axis(ax, lo=F_LIM[0], hi=F_LIM[1]):
    """Right-hand shedding-frequency axis, colour-keyed."""
    ax.tick_params(right=False)                    # the twin owns that side
    tw = ax.twinx()
    tw.set_ylim(lo, hi)
    tw.set_yticks(F_TICKS)
    tw.set_ylabel(r"$F$", fontsize=CAP_FS, color=FREQ, labelpad=3.0)
    tw.tick_params(axis="y", color=FREQ, labelcolor=NUM_FREQ, direction="in",
                   which="both", labelsize=CAP_FS, pad=3.5)
    tw.spines["right"].set_color(FREQ)
    tw.set_zorder(ax.get_zorder() - 1)
    ax.patch.set_visible(False)
    return tw


def natural_frequencies(tw, xlo=4.0, xhi=130.0, modes=(1, 2, 3)):
    """The first three in-vacuo plate modes, F_n = (beta_n/beta_1)^2 / U_p*.

    U_p* is defined from the first natural frequency of the h/D = 0.3 plate,
    f_n1 = U / (U_p* D), so in the non-dimensional form used on this axis the
    first mode is the rectangular hyperbola 1/U_p* and the higher ones follow
    from the Euler-Bernoulli cantilever eigenvalues.  Each is labelled where it
    enters the top of the frame, so the three labels spread across the panel
    instead of stacking.
    """
    up = np.logspace(np.log10(xlo), np.log10(xhi), 600)
    span = F_HI - F_LO
    for n in modes:
        mult = MODE_MULT[n]
        tw.plot(up, mult / up, ls=MODE_DASH[n], lw=1.2, color=FREQ, zorder=1,
                clip_on=True)
        # Each label rides its own curve, at the height given by LAB_Y, so the
        # three spread across the panel instead of stacking.  The first two run
        # out through the top, where the panel is empty; the third crosses the
        # frame under the Y_tip peak, so it is labelled lower down and on the
        # other side of its curve -- otherwise the text lands on a marker, and
        # anchored to the right it would also overrun the frame.
        x = max(mult / (F_LO + LAB_Y[n] * span), xlo * 1.28)
        lab = rf"$F_{{n}}^{{{n}}}$"
        if x > 0.62 * xhi:
            x /= 1.10
            tw.text(x, mult / x - 0.022 * span, lab, color=FREQ, fontsize=CAP_FS,
                    ha="right", va="top")
        else:
            x *= 1.10
            tw.text(x, mult / x + 0.022 * span, lab, color=FREQ, fontsize=CAP_FS,
                    ha="left", va="bottom")


def natural_frequencies_flat(tw, up_star=25.0, xlo=0.05, xhi=0.35,
                             modes=(1, 2)):
    """The same modes for category 1, where they are horizontal.

    That family holds the structural operating point fixed at U_p* = 25 and
    varies the geometry alone (E ~ h^-2 keeps f_n,p constant), so every mode
    sits at one F whatever h/D is -- the same dash pattern and the same colour
    as in panel (a), only straight.
    """
    span = F_HI - F_LO
    for n in modes:
        F = MODE_MULT[n] / up_star
        tw.plot([xlo, xhi], [F, F], ls=MODE_DASH[n], lw=1.2, color=FREQ,
                zorder=1, clip_on=True)
        # A label normally sits above its line, but a mode close to the top of
        # the range has no room left there and would be squeezed against the
        # frame, so it hangs below its line instead.  Nothing is plotted next
        # to the left spine in this panel, so the space underneath is free.
        below = F > F_LO + 0.80 * span
        tw.text(xlo + 0.055 * (xhi - xlo),
                F - 0.045 * span if below else F + 0.030 * span,
                rf"$F_{{n}}^{{{n}}}$", color=FREQ, fontsize=CAP_FS,
                ha="left", va="top" if below else "bottom")


# --------------------------------------------------------------- figure ----
# Revision 2026-08-24, with the type at caption size: the canvas is 9.6 in
# tall rather than 7.7, and the channels between the panels are about half as
# wide again.  A gap between two panels has to hold a whole line of type now --
# the x label of the row above and the letter of the row below in the vertical
# channels, the y label and its numbers in the horizontal ones -- and at the old
# spacings those collided: (a)'s F label sat on (b)'s Y_tip label, and the row
# of x labels ran into the row of letters underneath it.  Extra HEIGHT is free:
# the page shrinks a float to fit its width, and this one is far from square.
fig = plt.figure(figsize=(FIG_W, 9.6))
L, R = 0.068, 0.932          # identical for both blocks -> the rows align
# wspace 0.62 in row 1, wider than row 2/3's 0.46: this is the only channel on
# the figure that has to hold FOUR pieces of type -- (a)'s F numbers and its F
# label, then (b)'s Y_tip label and its numbers -- because these are the only
# twinned panels.  At 0.42 that came to 1.5 in of type in a 1.38 in gap and the
# two labels ran together; 0.62 opens it to 1.9 in.
gs1 = fig.add_gridspec(1, 2, left=L, right=R, top=0.958, bottom=0.760,
                       wspace=0.62)
gs2 = fig.add_gridspec(2, 3, left=L, right=R, top=0.655, bottom=0.072,
                       wspace=0.46, hspace=0.34)

AY_LIM = (-0.4, 1.6, 0.4)                  # (lo, hi, step); ends are ticks
LOAD_LIM2 = {"CD_mean": (0.8, 2.8, 0.4),   # row 2, category 2
             "CD_rms": (-0.25, 1.5, 0.25),
             "CL_rms": (-1.0, 4.0, 1.0)}
LOAD_LIM1 = {"CD_mean": (0.8, 1.3, 0.1),   # row 3, category 1
             "CD_rms": (-0.05, 0.25, 0.05),
             "CL_rms": (-0.25, 1.5, 0.25)}
LOAD_LAB = {"CD_mean": r"$\overline{C_D}$",
            "CD_rms": r"$C_{D,\mathrm{rms}}$",
            "CL_rms": r"$C_{L,\mathrm{rms}}$"}

# ---- (a) tip displacement and shedding frequency against U_p* -------------
ax = fig.add_subplot(gs1[0, 0])
up_axis(ax)
yscale(ax, *AY_LIM)
ylabel(ax, r"$Y_{\mathrm{tip}}$", color=MARK, tickcolor=MARK,
       numcolor=NUM_MARK)
points(ax, [u for _, u in CAT2], [M[t]["Ay_max"] for t, _ in CAT2])

twa = freq_axis(ax)
natural_frequencies(twa)
sh = [(u, M[t]["F_shed"]) for t, u in CAT2 if M[t]["sheds"]]
points(twa, [p[0] for p in sh], [p[1] for p in sh], color=FREQ)
stamp_out(ax, "(a)")

# ---- (b) tip displacement and shedding frequency against h/D --------------
ax = fig.add_subplot(gs1[0, 1])
hd_axis(ax)
yscale(ax, *AY_LIM)
ylabel(ax, r"$Y_{\mathrm{tip}}$", color=MARK, tickcolor=MARK,
       numcolor=NUM_MARK)
points(ax, [x for _, x in CAT1], [M[t]["Ay_max"] for t, _ in CAT1])

twb = freq_axis(ax)
natural_frequencies_flat(twb)
sh = [(x, M[t]["F_shed"]) for t, x in CAT1 if M[t]["sheds"]]
points(twb, [p[0] for p in sh], [p[1] for p in sh], color=FREQ)
stamp_out(ax, "(b)")

# ---- rows 2 and 3: loads --------------------------------------------------
for j, key in enumerate(["CD_mean", "CD_rms", "CL_rms"]):
    # row 2 -- category 2, against U_p*
    ax = fig.add_subplot(gs2[0, j])
    up_axis(ax)
    yscale(ax, *LOAD_LIM2[key])
    ylabel(ax, LOAD_LAB[key])
    have = [(u, M[t][key]) for t, u in CAT2 if np.isfinite(M[t][key])]
    points(ax, [p[0] for p in have], [p[1] for p in have], color=LOAD)
    stamp_out(ax, f"({chr(99 + j)})")

    # row 3 -- category 1, against h/D
    ax = fig.add_subplot(gs2[1, j])
    hd_axis(ax)
    yscale(ax, *LOAD_LIM1[key])
    ylabel(ax, LOAD_LAB[key])
    points(ax, [x for _, x in CAT1], [M[t][key] for t, _ in CAT1],
           color=LOAD)
    stamp_out(ax, f"({chr(102 + j)})")

for ext in ("pdf", "png"):
    p = os.path.join(HERE, f"{STEM}.{ext}")
    fig.savefig(p, dpi=400 if ext == "png" else None, bbox_inches="tight")
    print("wrote", p)
plt.close(fig)

# ---- the numbers that went into the figure, for the caption/table ---------
print(f"\n{'case':10s} {'t0-t1 [s]':>13} {'Y_tip':>10} {'Ay_rms/D':>10} "
      f"{'F':>9} {'CD':>7} {'CD_rms':>9} {'CL_rms':>9}")
for tag, _ in CAT1 + CAT2:
    r = M[tag]
    fs = f"{r['F_shed']:.4f}" + ("*" if r["f_from_tip"] else "") if r["sheds"] else "--"
    print(f"{tag:10s} {r['t0']:6.1f}-{r['t1']:<6.1f} {r['Ay_max']:10.4g} "
          f"{r['Ay_rms']:10.4g} {fs:>9} {r['CD_mean']:7.4f} {r['CD_rms']:9.4g} "
          f"{r['CL_rms']:9.4g}")
print("* from tip motion (force record missing)")
print(f"\nF_n^1 = 1/U_p*, F_n^2 = {MODE21:.4f}/U_p*, "
      f"F_n^3 = {MODE31:.4f}/U_p*")
print(f"category 1 (U_p* = 25): F_n^1 = {1/25:.4f}, F_n^2 = {MODE21/25:.4f}, "
      f"F_n^3 = {MODE31/25:.4f}")
print("F axis: " + ", ".join(f"{v:g}" for v in F_TICKS))
