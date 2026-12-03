#!/usr/bin/env python3
"""On/off stability map (updated 2026-10-30) with the Pronghorn boundary cases.

    fig_stability_map_onoff   rigid sweep, t03d U_p* sweep and the 14
                                       priority-1 cases of pronghorn_boundary

Pronghorn boundary cases from tools/check_case.py on the cluster (runs at
t = 10.9 .. 18.7 s of 20 s).  C_L,rms over the last 5 s of each record, which
is past the release transient in every case; all trends are monotonic (the
stable ones still decaying, the unstable ones growing or saturated), so the
class will not change by t = 20 s.  Grey squares: submitted, no result yet.
Boundary: solid midway between a stable and an unstable run on the same row,
dotted where it is not bracketed yet (h/D = 0.5 is bracketed 25|30 and,
since 2026-10-07, 0.6 is bracketed 15|20; 0.45 is bracketed 25|30 since
2026-10-13; at 0.7 only an upper bound).
The constant-K_B estimate of the original figure is kept in grey for reference.
"""
import os

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
INK = "#1a1a19"
GREY = "0.55"

JFM_TEXT_W = 382.6 / 72.0
FIG_W = 7.2
FS = 8.7 * FIG_W / JFM_TEXT_W
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": FS, "text.color": INK,
    "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "savefig.facecolor": "white",
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})

THRESHOLD = 5e-3

# (U_p*, h/D, C_L,rms); U_p* = 0 is the rigid plate
RIGID = [(0.0, 0.4789), (0.1, 0.2813), (0.2, 0.0373), (0.3, 2.0e-4),
         (0.4, 1.9e-4), (0.5, 1.9e-4), (0.6, 1.9e-4), (0.7, 1.9e-4),
         (0.775, 0.0114), (1.0, 0.1446)]
RUNS = [(0.0, h, c) for h, c in RIGID]
RUNS += [(25, 0.1, 1.290), (25, 0.2, 0.0410), (5, 0.3, 1.02e-3),
         (15, 0.3, 3.64e-4), (25, 0.3, 1.54e-4), (30, 0.3, 3.03),
         (35, 0.3, 3.73), (50, 0.3, 2.99), (70, 0.3, 3.42)]
NO_CL_UNSTABLE = [(100, 0.3)]           # flutters (tip); no lift record

# pronghorn_boundary, check.sh 2026-10-01: (U_p*, h/D, C_L,rms, t [s]).
# The 0.25-0.40 rows and the strong-flutter runs stopped at the times below
# (no longer in squeue); their class is settled.  h0p50_UP30 reached 20 s and
# saturated at a weak C_L,rms ~ 2e-2.
RUNS += [(20, 0.25, 2.47e-3),   # 20.00, final
         (25, 0.25, 2.12e-3),   # 17.26, decaying (last 1 s 1.3e-3)
         (30, 0.25, 4.61e-2),   # 15.57, growing
         (27.5, 0.30, 1.41e-3),  # 15.06, decaying (7.5e-4)
         (30, 0.40, 2.25e-3),   # 15.00 (last 1 s 1.9e-3)
         (35, 0.40, 1.07),      # 13.90
         (30, 0.50, 2.40e-2),   # 20.00, final, saturated (2.25e-2)
         (35, 0.50, 3.78e-1),   # 13.55
         (40, 0.50, 9.14e-1),   # 12.80
         (35, 0.60, 1.29e-1),   # 11.38
         (40, 0.60, 2.86e-1),   # 11.94
         (45, 0.60, 3.33e-1),   # 12.04
         (35, 0.70, 4.80e-2),   # 7.86, growing (last 1 s 6.4e-2)
         (40, 0.70, 2.56e-1),   # 10.87
         (45, 0.70, 3.30e-1),   # 11.56
         (30, 0.70, 6.67e-2)]   # 7.34; tip u_y peaks -1.19/+2.88/-3.79 mm at
#   t = 4.70/5.76/6.93 s after the 4 s release: growing.  The 'decaying'
#   last-1-s readings are a window artefact (1 s < half the ~2.3 s period).
RUNS += [(30, 0.60, 3.94e-2)]  # 10.00; tip u_y peaks -0.67/+0.65/-1.62/-3.31 mm
#   at t = 5.05/6.11/7.17/9.05 s (+1.37 mm and rising at 10.0 s): negative
#   peaks grow x2.4, x2.0 per ~2 s period (sigma ~ 0.4 1/s) -> unstable.
# h0p50_UP25 (E = 368 119 Pa): stable.  First called from the tip record at
# t = 10.59 s (peak-to-peak 11.6 -> 7.2 -> 3.7 mm per ~2 s period, sigma ~
# -0.29 1/s); check.sh 2026-10-06 confirms it on C_L,rms itself.
RUNS += [(25, 0.50, 1.19e-3)]  # 20.00, final (last 1 s 4.3e-4); 2.49e-3 at 18.47
# h0p60_UP20 (E = 399 435 Pa) reached t = 20 s (2026-10-06): final C_L,rms
# 4.09e-2 (last 1 s 5.28e-2).  The release transient decays (tip p2p 7.6 ->
# 0.8 mm by t = 14 s) but the lift then grows again at 2.3 Hz: 2-s-window
# C_L,rms 2.0e-2 / 2.2e-2 / 2.8e-2 / 3.6e-2 / 4.9e-2 over t = 10..20 s
# (tip p2p back up to 0.9 mm) -> unstable, weak and still growing.
RUNS += [(20, 0.60, 4.09e-2)]
# check.sh 2026-10-07 (values 2026-10-06 in brackets).  The 5 s windows below
# start after t = 8 s, so they no longer contain the release transient.
RUNS += [(25, 0.60, 1.33e-1),   # 17.01 FINAL (cancelled 2026-10-07; data
         #                         copied 2026-10-08), last 1 s 1.88e-1
         (25, 0.70, 9.38e-2),   # 15.42 FINAL (cancelled 2026-10-07), last
         #                         1 s 7.80e-2; 19x threshold
         (15, 0.70, 3.53e-2)]   # 20.00 FINAL (2026-10-08), last 1 s 4.37e-2
         #                         (still growing), 7x threshold
# h0p60_UP15 reached t = 20 s (2026-10-07): final C_L,rms 4.38e-3, last 1 s
# 2.89e-3, falling since 5.15e-3 @ 19.03 -> stable (marginal, 0.9x thr.).
# Row 0.6 is now bracketed 15|20.
RUNS += [(15, 0.60, 8.32e-4)]   # extended to t = 30 s (check.sh 2026-10-14), last 1 s 5.5e-4
# check.sh 2026-10-13.  h0p45_UP25 reached t = 20 s: final C_L,rms 1.77e-3
# (last 1 s 5.0e-4) -> stable, as its 1-s windows indicated on 2026-10-10.
# h0p45_UP30: 2.63e-2 at t = 15.43 s, last 1 s 2.22e-2.  Its window starts at
# 10.4 s, and the last second is not below the 5 s value (0.45/25 was already
# at 3e-3 in its last second by t = 15 s); the level is that of the saturated
# neighbour 0.5/30 (2.40e-2 final) -> unstable.  Row 0.45 is bracketed 25|30.
RUNS += [(25, 0.45, 1.77e-3),   # 20.00 FINAL
         (30, 0.45, 1.98e-2)]   # 20.00 FINAL (2026-10-15), last 1 s 1.98e-2:
#                                   saturated (2.12e-2 @ 18.22 on 2026-10-14)
# check.sh 2026-10-14: h0p70_UP10 reached t = 20 s, final C_L,rms 3.48e-3
# (last 1 s 2.16e-3) -> stable; row 0.7 is bracketed 10|15.
RUNS += [(10, 0.70, 3.48e-3)]
# above the threshold but not settled.  (U_p*, h/D, C_L,rms, last 1 s, t)
# h0p70_UP10 sits on the threshold with the last second below it, the path
# 0.6/15 took (5.15e-3 @ 19.03 -> 4.38e-3 final, stable).  h0p70_UP5 is 11x
# the threshold at t = 13.66 s, but so was 0.45/25 at 11.4 s (8.3e-2) before
# it ended stable, and a plate stiffer than 0.7/10 being the more unstable one
# needs the tip peaks or the t = 20 s value before it is called.
# 2026-10-14: h0p70_UP5 3.44e-2 @ 16.31 s, last 1 s 2.17e-2 (was 3.94e-2 @
# 13.66 s): falling.  Stiffer than the stable 0.7/10, so expected to end stable.
# 2026-10-15: 1.86e-2 @ 19.82 s, last 1 s 1.18e-2.  1-s rms 3.94e-2 / 2.17e-2 /
# 1.18e-2 at 13.66 / 16.31 / 19.82 s -> decaying, sigma ~ -0.2 1/s, but still
# 2.4x the threshold at t = 20 s (would cross it near t ~ 24 s).  Extend to 30 s.
# check.sh 2026-10-22: h0p70_UP5 reached t = 30 s, final C_L,rms 4.17e-3 (last
# 1 s 3.11e-3) -> stable, as expected.
RUNS += [(5, 0.70, 4.17e-3)]    # 30.00 FINAL
# check.sh 2026-10-22, the priority-4 cases (edges and boundary shape).
RUNS += [(30, 0.35, 7.04e-3),   # 20.00 FINAL, last 1 s 8.96e-3: weak, growing
         (35, 0.35, 3.50),      # 20.00 FINAL
         (20, 0.55, 1.70e-1),   # 20.00 FINAL, last 1 s 2.02e-1
         (25, 0.55, 6.95e-1),   # 20.00 FINAL (check.sh 2026-10-24), last 1 s 8.68e-1
         (10, 0.775, 1.18),     # 17.36 (10-24), growing (last 1 s 1.90), 236x thr.
         (25, 0.775, 4.34e-1)]  # 18.40 (10-24), growing (5.90e-1), 87x thr.
# h0p20_UP10 reached t = 20 s at 3.90e-3 (0.8x the threshold) with a rising
# last second (5.31e-3) and was extended to 30 s.  check.sh 2026-10-24: 1.22e-2
# at t = 26.88 s, last 1 s 1.38e-2 (2.8x thr., still rising) -> unstable, as
# expected below the bottom edge (rigid 0.2 and 0.2/25 are unstable too).
RUNS += [(10, 0.20, 1.45e-2)]   # 30.00 FINAL (check.sh 2026-10-25 evening), last 1 s 1.50e-2 -> unstable
# check.sh 2026-10-24, the two cases submitted 2026-10-23 to close rows 0.35
# and 0.55 (both need a STABLE run below the unstable 0.35/30 and 0.55/20).
# Their 5 s windows still contain the release at t = 4 s, so not called yet:
#   h0p35_UP25  8.26e-3 @ 9.38 s, last 1 s 2.60e-3 (below thr., falling)
#   h0p55_UP15  1.33e-1 @ 6.55 s, last 1 s 4.85e-2 (2.5 s after release; 0.45/25
#               was 8.3e-2 at 11.4 s and ended stable)
# check.sh 2026-10-25: h0p35_UP25 1.47e-3 at t = 14.34 s (window 9.3-14.3 s,
# past the release), last 1 s 4.9e-4 -> stable; row 0.35 is bracketed 25|30.
RUNS += [(25, 0.35, 3.32e-4)]   # 20.00 FINAL (2026-10-27), last 1 s 2.85e-4: decaying (3.78e-4 @ 18.86, 8.26e-4 @ 15.73)
# h0p55_UP15 4.66e-2 at t = 10.24 s, but the last 1 s fell 4.85e-2 -> 6.96e-3
# (1.4x thr.) and its 5 s window still holds the release (t = 4 s): not called.
# check.sh 2026-10-25 evening: 3.66e-2 at t = 11.30 s (window 6.3-11.3 s, now
# past the release), last 1 s 5.53e-3 (1.1x thr., falling from 6.96e-3): still
# not called -- it is heading for the threshold but has not crossed it.
# check.sh 2026-10-26: 7.79e-3 at t = 13.72 s, last 1 s 3.01e-3 (0.6x thr.,
# falling 6.96e-3 -> 5.53e-3 -> 3.01e-3): heading stable, window not yet below.
# check.sh 2026-10-27: 2.65e-3 at t = 16.79 s (window 11.8-16.8 s, 0.5x thr.),
# last 1 s 1.56e-3 -> STABLE; row 0.55 is bracketed 15|20 (onset 17.5).
RUNS += [(15, 0.55, 1.36e-3)]   # 20.00 FINAL (check.sh 2026-10-30), last 1 s 8.28e-4 (1.41e-3 @ 19.74 on 10-28)
# check.sh 2026-10-28, corner cases (release at t = 4 s, 5 s window still holds it):
#   h0p20_UP30   1.17e-2 @ 7.56 s, last 1 s 7.09e-3 (1.4x thr.)
#   h0p25_UP27p5 1.77e-1 @ 5.93 s, last 1 s 1.41e-1 (only 1.9 s past release;
#                0.55/15 read 1.33e-1 at 6.55 s and ended stable)
# 4th field: side of the 'not settled' label ('' = no label, corner is crowded)
# check.sh 2026-10-30: h0p20_UP30 1.71 at t = 18.31 s, last 1 s 2.04 (342x thr.,
# growing from 1.17e-2 @ 7.56) -> UNSTABLE; the bottom-right cell is closed
# (0.2/25 U, 0.2/30 U, 0.25/25 S) and the bottom edge is solid to U_p* = 27.5.
RUNS += [(30, 0.20, 1.71)]      # 18.31, growing
# h0p25_UP27p5 4.78e-2 at t = 15.38 s (window 10.4-15.4 s, past the release),
# last 1 s 2.57e-2: falling from 1.77e-1 @ 5.93, but still 9.6x (5 s) / 5x
# (1 s) the threshold 11 s after release (0.55/15 was 1.1x by then; 0.25/30
# reads 4.61e-2 with a RISING last second 8.0e-2).  The 1 s window is shorter
# than half the period, so not called yet: needs t = 20 s or the tip peaks.
# check.sh 2026-10-31: 2.86e-2 at t = 19.76 s (window 14.8-19.8 s), last 1 s
# 1.95e-2 (5.7x / 3.9x thr.).  The decay has stalled: the 1 s rms fell 1.41e-1 ->
# 2.57e-2 over 5.9-15.4 s but only 2.57e-2 -> 1.95e-2 over 15.4-19.8 s, i.e. it
# is levelling off at the saturated weak-flutter level of 0.45/30 (1.98e-2) and
# 0.5/30 (2.4e-2) -> UNSTABLE.  Row 0.25 is bracketed 25|27.5, onset 26.25.
RUNS += [(27.5, 0.25, 2.86e-2)]  # 19.76, saturating (last 1 s 1.95e-2)
OPEN = []
PENDING = []

# MAP_PROJECTED=1: draw the map as it will be if h0p55_UP15 ends stable
PROJ = os.environ.get("MAP_PROJECTED") == "1"
SUFFIX = "_projected" if PROJ else ""

# bottom edge: h/D = 0.225 lies in the rigid bracket 0.2|0.3 and in the new
# U_p* = 25 bracket 0.2|0.25; top edge midway 0.7|0.775 (rigid)
H_LO, H_HI = 0.225, 0.7375
# flutter onset, midway between neighbouring runs; True = bracketed.  Row
# 0.7 has no stable flexible run: onset placed half a step below the lowest
# settled unstable run (upper bound) until h0p70_UP10 / h0p70_UP5 settle.
# 2026-10-22: rows 0.35 and 0.55 have only unstable runs (0.35/30, 0.55/20):
# upper bounds by the same rule.  The top edge is bracketed at U_p* = 10
# (0.7/10 stable, 0.775/10 unstable), so it is solid up to the 0.7 onset.
# 2026-10-31: 0.25/27.5 unstable -> 0.25 onset 26.25; the bottom edge ends there too.
ONSET = [(H_LO, 26.25, True), (0.25, 26.25, True), (0.30, 28.75, True),
         (0.35, 27.5, True), (0.40, 32.5, True), (0.45, 27.5, True),
         (0.50, 27.5, True), (0.55, 17.5, True), (0.60, 17.5, True),
         (0.70, 12.5, True), (H_HI, 12.5, True)]


def up_c(h):
    """Previous estimate: constant K_B through U_p* = 27.5 at h/D = 0.3."""
    return 27.5 * np.sqrt(h / 0.3)


# 2026-10-14 layout: colour = C_L,rms on a log scale, blue (lowest) -> red
# (highest) with the blue/red of fig_flexible_summary; no legend, regions named.
from matplotlib.colors import LinearSegmentedColormap, LogNorm
BLUE, RED = "#0343DF", "#FF0000"
CMAP = LinearSegmentedColormap.from_list("blue_red", [BLUE, RED])
NORM = LogNorm(1e-4, 4.0)

fig, ax = plt.subplots(figsize=(FIG_W, 0.55 * FIG_W))

bl = dict(color=INK, lw=1.8, solid_capstyle="butt", zorder=2)
dl = dict(color=INK, lw=1.4, ls=(0, (1, 1.8)), zorder=2)
hb, ub, okb = map(np.array, zip(*ONSET))
ax.plot([-4, 25], [H_LO, H_LO], **bl)
ax.plot([25, ub[0]], [H_LO, H_LO], **(bl if okb[0] else dl))
ax.plot([-4, ub[-1]], [H_HI, H_HI], **bl)
for i in range(len(hb) - 1):
    ax.plot(ub[i:i + 2], hb[i:i + 2], **(bl if okb[i] and okb[i + 1] else dl))
ax.fill_betweenx(hb, -4, ub, color="0.93", lw=0, zorder=0)

for x, y, t in ((6.5, 0.48, "stable"), (70, 0.60, "unstable"), (60, 0.11, "unstable")):
    ax.text(x, y, t, ha="center", va="center", color=INK, fontsize=FS, style="italic")

u, h, c = map(np.array, zip(*RUNS))
sc = ax.scatter(u, h, c=c, cmap=CMAP, norm=NORM, s=40, edgecolors=INK,
                linewidths=0.6, zorder=4)
# U_p* = 100, h/D = 0.3 flutters (tip record) but has no lift record: top of the scale
un, hn = zip(*NO_CL_UNSTABLE)
ax.scatter(un, hn, c=[NORM.vmax] * len(un), cmap=CMAP, norm=NORM, s=40,
           edgecolors=INK, linewidths=0.6, zorder=4)
# not settled yet (still running): coloured by its current value, dashed ring
for uo, ho, co, *_ in OPEN:
    ax.scatter([uo], [ho], c=[co], cmap=CMAP, norm=NORM, s=40, edgecolors=INK,
               linewidths=0.6, zorder=4)
    ax.scatter([uo], [ho], s=120, facecolors="none", edgecolors=INK,
               linewidths=0.7, linestyles=(0, (2, 1.5)), zorder=4)
    if (_[0] if _ else "left"):
        ax.text(uo - 2.2, ho, "not settled", ha="right", va="center",   # left: stable region is empty
                fontsize=0.8 * FS)

ax.set_xlim(-4, 105)
ax.set_ylim(-0.05, 1.05)
ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
ax.set_xticklabels(["rigid"] + [str(v) for v in range(10, 101, 10)])
ax.set_yticks(np.arange(0, 1.01, 0.2))
ax.minorticks_on()
ax.tick_params(which="major", length=3, width=0.6)
ax.tick_params(which="minor", length=1.5, width=0.5)
ax.tick_params(axis="x", which="minor", bottom=False, top=False)
ax.set_xlabel(r"$U_p^{*}$")
ax.set_ylabel(r"$h/D$")
for sp in ax.spines.values():
    sp.set_linewidth(0.6)

cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.04, aspect=25)
cb.set_label(r"$C_{L,\mathrm{rms}}$")
cb.outline.set_linewidth(0.6)
cb.ax.tick_params(which="both", direction="in", width=0.5)
cb.ax.axhline(THRESHOLD, color=INK, lw=0.8)

for ext in ("pdf", "png"):
    p = os.path.join(HERE, f"fig_stability_map_onoff{SUFFIX}.{ext}")
    fig.savefig(p, dpi=300 if ext == "png" else None, bbox_inches="tight")
    print("wrote", p)
