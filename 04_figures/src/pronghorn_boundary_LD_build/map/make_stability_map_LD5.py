#!/usr/bin/env python3
"""Stability map for L/D = 5 on top of the L/D = 3.5 on/off map (2026-11-01).

Background: the latest L/D = 3.5 figure (closed boundary, 2026-10-31), drawn by
running ../pronghorn_boundary/make_stability_map_onoff.py up to its save loop,
so it is identical to fig_stability_map_onoff and stays in sync with it.

Overlay: the L/D = 5 runs as squares around the same (U_p*, h/D), coloured by
the C_L criterion with a second, two-level colour bar:
    black = stable   (C_L,rms <  5e-3)
    grey  = unstable (C_L,rms >= 5e-3)
Dashed ring = provisional (run not yet at t = 20 s, called from the trend of the
1 s C_L,rms windows and of the tip amplitude); hollow dotted square = run
submitted / transferred but too early for a verdict (< ~2 s after release).

Rigid column (U_p* = 0): ../rigid_LD (OpenFOAM, same blockMesh family), all
L/D = 5 rigid runs h/D = 0.1 - 0.775 have a steady wake (C_L,rms ~ 1e-7).
FSI runs: ../hpc_pronghorn_L_D/cases (copied 2026-11-01), tools/check_case.py.
"""
import os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = "/media/iman/Expansion/ubuntu_system/pronghorn_boundary/make_stability_map_onoff.py"  # 2026-11-10: rendered locally (HDD full)

# ---- the L/D = 3.5 figure itself: run the reference script up to its save loop
os.environ.pop("MAP_PROJECTED", None)
src = open(SRC).read()
ns = {"__file__": SRC, "__name__": "map35"}
exec(src[:src.index("for ext in (\"pdf\", \"png\"):")], ns)
fig, ax, cb = ns["fig"], ns["ax"], ns["cb"]
INK, FS, THRESHOLD = ns["INK"], ns["FS"], ns["THRESHOLD"]

# ---- 2026-11-01: L/D = 3.5 boundary in red, L/D = 5 boundary in black (dashed
# where not bracketed by L/D = 5 runs), and the two stable regions shaded so the
# overlap shows.  The reference script's grey fill is removed and redrawn here.
RED35 = "#d62728"
for ln in ax.lines:                      # only the boundary segments are Line2D
    ln.set_color(RED35)
for coll in list(ax.collections):        # the 0.93-grey stable fill (zorder 0)
    if coll.get_zorder() == 0:
        coll.remove()

# L/D = 5 boundary.  (h/D, onset U_p*, bracketed?)  Solid where both neighbouring rows
# have a settled stable AND unstable L/D = 5 run, dashed (hypothetical) elsewhere.  Basis:
#   2026-11-08 (check.sh, last-1 s C_L,rms vs 5e-3; all L/D = 5 runs settled):
#   (rows 0.20/0.35/0.45/0.50/0.55/0.60/0.70 have no unstable run -> still dashed)
#   bottom 0.05-0.10 5.0 BRACKETED: rigid 0.1 steady | 0.10/10 unstable (1.4e-2, not decaying)
#              and 0.10/25 unstable (1.7e-2, grew from 2.6e-3)
#   0.20 26.25: 0.20/25 stable FINAL, 0.20/10 stable; no unstable run -> as row 0.25
#   0.25 26.25  BRACKETED: 0.25/25 stable FINAL (4.6e-3, marginal) | 0.25/27.5 unstable
#   0.30 37.5   BRACKETED: 0.30/35 stable | 0.30/40 unstable
#   0.35, 0.45, 0.50 32.5: stable at 30 (0.50/30 FINAL 3.7e-3), no unstable
#              run above -> half a step above 30
#   0.40 37.5   BRACKETED: 0.40/35 stable | 0.40/40 unstable (1.2e-2, growing)
#   0.55, 0.60 22.5: 15 and 20 stable (all decayed below thr.), no unstable run above
#   0.70 17.5: 0.70/15 stable (4.0e-3, decayed), no unstable run above
#   0.775 2.5   BRACKETED: rigid 0.775 steady | 0.775/5 unstable (0.775/10 FINAL unstable 6.4e-3)
#   top edge 0.8375 BRACKETED: rigid 0.775 steady | rigid 0.9 SHEDDING (St 0.133)
H5_LO, H5_HI = 0.05, 0.8375
# 2026-11-14 (check.sh, batch 5 settled): 0.20/27.5 S, 0.35/35 S, 0.45/35 S, 0.50/35 S,
#   0.55/25 U (9.6e-3 last 1 s), 0.60/25 S, 0.70/20 S -> row 0.55 now BRACKETED 20|25;
#   rows 0.20/0.35/0.45/0.50/0.60/0.70 moved half a step above their new last stable run
#   (batch 6 = 0.20/30, 0.35/40, 0.45/40, 0.50/40, 0.60/30 pending; 0.70/25 not yet submitted).
# 2026-11-16 check.sh: batch 5 all DONE at 20 s, same classes -> ONSET5 unchanged; batch 6 still PD.
# 2026-11-18 check.sh: batch 6 running, only provisional calls -> ONSET5 unchanged.
# 2026-11-24 check.sh (batch 6 DONE at 20 s; batch 7 + 0.70/25 died on try5, not finished):
#   0.20 32.5  dashed: 0.20/30 S (2.6e-4); 0.20/35 crashed at t 0.59 -> still no unstable run
#   0.35 37.5  BRACKETED: 0.35/35 S | 0.35/40 U (1.8e-1)
#   0.45 37.5  BRACKETED: 0.45/35 S | 0.45/40 U (6.9e-3, flat)
#   0.50 42.5  dashed: 0.50/40 S (2.0e-3) | 0.50/45 provisional U (1.45e-2 @ 9.50, died)
#   0.60 32.5  dashed: 0.60/30 S by last-1 s (3.2e-3; check.sh "UNSTABLE" = overall 5.6e-3
#              incl. kick) -> no unstable run in row 0.60 (0.55/25 U is the row below)
#   0.70 22.5  dashed: 0.70/20 S | 0.70/25 provisional U (1.01e-2 @ 10.23, died)
# 2026-11-29 check.sh: the 12 finished runs of batches 5-6 unchanged; the three open runs were
#   resubmitted (6332893-95) and died on try5 again -> ONSET5 unchanged, rows 0.20/0.50/0.60/0.70 dashed:
#   0.20/35 t  2.90 start-up, no verdict;  0.50/45 t 10.50 1 s 2.05e-2 (1.45e-2 @ 9.50);
#   0.70/25 t 10.90 1 s 1.17e-2 (1.01e-2 @ 10.23).  Not callable: at t = 10.9 finished runs that ended
#   STABLE read 2.1e-2 (0.50/30), 1.4e-2 (0.70/15), 1.0-1.1e-2 (0.55/15, 0.55/20, 0.60/15, 0.60/20).
#   NB check.sh's overall C_L,rms is the LAST 5 s (t 15-20 s in a finished run), not the kick transient;
#   0.50/30 and 0.60/30 exceed 5e-3 there only because they are still decaying (1 s < 5 s value).
ONSET5 = [(H5_LO, 5.0, True), (0.10, 5.0, True), (0.20, 32.5, False),
          (0.25, 26.25, True), (0.30, 37.5, True), (0.35, 37.5, True),
          (0.40, 37.5, True), (0.45, 37.5, True), (0.50, 42.5, False),
          (0.55, 22.5, True), (0.60, 32.5, False), (0.70, 22.5, False),
          (0.775, 2.5, True), (H5_HI, 2.5, True)]
bl5 = dict(color=INK, lw=1.6, solid_capstyle="butt", zorder=2.5)
dl5 = dict(color=INK, lw=1.4, ls=(0, (4, 2.5)), zorder=2.5)
h5, u5, ok5 = map(np.array, zip(*ONSET5))
ax.plot([-4, u5[0]], [H5_LO, H5_LO], **dl5)          # bottom edge: h/D = 0 not run
ax.plot([-4, u5[-1]], [H5_HI, H5_HI], **bl5)         # top edge: rigid 0.9 sheds (bracketed)
for i in range(len(h5) - 1):
    ax.plot(u5[i:i + 2], h5[i:i + 2], **(bl5 if ok5[i] and ok5[i + 1] else dl5))

# stable regions: L/D = 3.5 only / L/D = 5 only / both (overlap)
h35, u35, _ = map(np.array, zip(*ns["ONSET"]))
hg = np.linspace(-0.05, 1.05, 4001)
X0 = -4.0
a35 = np.where((hg >= h35[0]) & (hg <= h35[-1]), np.interp(hg, h35, u35), X0)
a5 = np.where((hg >= h5[0]) & (hg <= h5[-1]), np.interp(hg, h5, u5), X0)
lo = np.minimum(a35, a5)
C_BOTH, C_35, C_5 = "#d4d4d4", "#fbe1e1", "#efefef"
ax.fill_betweenx(hg, X0, lo, color=C_BOTH, lw=0, zorder=0)
ax.fill_betweenx(hg, lo, a35, color=C_35, lw=0, zorder=0)
ax.fill_betweenx(hg, lo, a5, color=C_5, lw=0, zorder=0)

# ---- L/D = 5: (U_p*, h/D, state, final?)  state: "S", "U" or None (no verdict)
LD5 = [(0.0, h, "S", True) for h in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.775)]
LD5 += [
    # 2026-11-08 check.sh: last-1 s C_L,rms vs 5e-3.  final = True: reached t = 20 s, or
    # settled with < 2 s to go (0.10/10, 0.10/25, 0.55/15 at 97/95/91 %, verdict clear)
    (10, 0.10, "U", True),      # t 19.33, 9.9e-3 (1.4e-2 at 17.6): slow decay, ~2x thr.
    (25, 0.10, "U", True),      # t 18.95, 3.5e-2, GROWING (1.7e-2 at 17.2)
    (10, 0.20, "S", True),      # cancelled t 17.98, 2.4e-4
    (25, 0.20, "S", True),      # DONE t 20.00, 3.5e-3 (flat)
    (20, 0.25, "S", True),      # cancelled t 14.96, 3.9e-4
    (25, 0.25, "S", True),      # DONE t 20.00, 4.6e-3 -- marginal, still creeping up (3.9e-3 at 17.2)
    (27.5, 0.25, "U", True),    # cancelled t 13.18, 4.7e-2
    (30, 0.30, "S", True),      # cancelled t 15.25, 2.2e-4
    (35, 0.30, "S", True),      # cancelled t 16.71, 2.6e-4
    (40, 0.30, "U", True),      # cancelled t  9.58, 0.38
    (30, 0.35, "S", True),      # cancelled t 13.75, 7.7e-4
    (35, 0.40, "S", True),      # cancelled t 13.49, 7.7e-4
    (40, 0.40, "U", True),      # cancelled t 13.88, 1.2e-2, growing (6.1e-3 at 9.3)
    (30, 0.45, "S", True),      # cancelled t 14.07, 9.1e-4
    (30, 0.50, "S", True),      # DONE t 20.00, 3.7e-3 (last-5 s 5.94e-3, decaying)
    (15, 0.55, "S", True),      # t 18.11, 2.4e-3 (3.2e-3 at 16.5), falling
    (20, 0.55, "S", True),      # DONE t 20.00, 2.1e-3
    (15, 0.60, "S", True),      # DONE t 20.00, 2.0e-3
    (20, 0.60, "S", True),      # DONE t 20.00, 1.8e-3
    (15, 0.70, "S", True),      # DONE t 20.00, 2.9e-3
    (5, 0.775, "U", True),      # cancelled t 8.94, 0.15
    (10, 0.775, "U", True),     # DONE t 20.00, 6.4e-3, decaying (1.05e-2 at 17.0) -- marginal
    # 2026-11-14 check.sh, batch 5 (jobs 6226873-79) settled: last-1 s C_L,rms vs 5e-3
    # 2026-11-16 check.sh: all 7 DONE at t = 20.00 s (last-1 s values below), no class change
    (27.5, 0.20, "S", True),    # DONE t 20.00, 4.76e-4
    (35, 0.35, "S", True),      # DONE t 20.00, 4.23e-4
    (35, 0.45, "S", True),      # DONE t 20.00, 2.71e-4
    (35, 0.50, "S", True),      # DONE t 20.00, 2.69e-4
    (25, 0.55, "U", True),      # DONE t 20.00, 9.77e-3 (last-5 s 1.17e-2, decaying)
    (25, 0.60, "S", True),      # DONE t 20.00, 1.37e-3
    (20, 0.70, "S", True),      # DONE t 20.00, 1.71e-3
    # batch 6 (jobs 6230193-97), 2026-11-24 check.sh: all DONE t 20.00, last-1 s C_L,rms
    (30, 0.20, "S", True),     # DONE, 1 s 2.61e-4
    (40, 0.35, "U", True),     # DONE, 1 s 1.79e-1
    (40, 0.45, "U", True),     # DONE, 1 s 6.91e-3 (overall 6.75e-3), weak but flat
    (40, 0.50, "S", True),     # DONE, 1 s 1.95e-3
    (30, 0.60, "S", True),     # DONE, 1 s 3.18e-3 (last-5 s 5.58e-3, decaying)
    # batch 7 + 0.70/25, 2026-11-24: all three died after 5 tries -> provisional / no verdict
    (25, 0.70, "U", False),    # 6332895, t 10.90, 1 s 1.17e-2 (1.01e-2 @ 10.23), died IndexError
    (45, 0.50, "U", False),    # 6332894, t 10.50, 1 s 2.05e-2 (1.45e-2 @ 9.50), died RuntimeError
    (35, 0.20, None, False),   # 6332893, t  2.90 (start-up), died IndexError -> no verdict
    # local rigid h/D = 0.9: settled SHEDDING (C_L,rms 2.0e-2, St 0.133, t 69 s)
    (0.0, 0.90, "U", True),
]

STABLE_C, UNSTABLE_C = "#000000", "#9a9a9a"
CM2 = ListedColormap([STABLE_C, UNSTABLE_C])
N2 = BoundaryNorm([0, 1, 2], 2)

# 2026-11-24b: the L/D = 3.5 circles (zorder 4, from the reference script) hid the
# squares' stable/unstable colour.  Same convention as fig_stability_map_LD5_dots:
# squares DY above the row, circles DY below, squares and dots smaller (s 120 -> 34, 40 -> 26) and on
# top (zorder 4.5), so a circle of the row above cannot cover a square.
DY, S5, S35 = 0.0125, 34, 26     # rows are 0.05 apart: 2 DY + marker sizes fit in one row
for coll in ax.collections:
    if coll.get_zorder() == 4:
        off = np.array(coll.get_offsets(), dtype=float)
        if off.size:
            off[:, 1] -= DY
            coll.set_offsets(off)
            sz = coll.get_sizes()             # L/D = 3.5 dots s = 40 -> S35, rings 120 -> 3 S35
            coll.set_sizes(np.where(sz > 60, 3 * S35, S35))
# plot offset only: LD5 keeps the true h/D (read by the dots map and by paper Fig. 5)
for u, h, st, final in [(u, h + DY, st, final) for u, h, st, final in LD5]:
    if st in ("S?", "U?"):
        ax.scatter([u], [h], marker="s", s=S5, facecolors="none",
                   edgecolors=STABLE_C if st == "S?" else UNSTABLE_C,
                   linewidths=1.6, linestyles=(0, (1.5, 1)), zorder=4.5)
        continue
    if st is None:
        ax.scatter([u], [h], marker="s", s=S5, facecolors="none", edgecolors="0.45",
                   linewidths=0.8, linestyles=(0, (1, 1.2)), zorder=4.5)
        continue
    ax.scatter([u], [h], marker="s", s=S5, c=[0 if st == "S" else 1], cmap=CM2, norm=N2,
               edgecolors=INK, linewidths=0.5, zorder=4.5)
    if not final:
        ax.scatter([u], [h], marker="o", s=3 * S5, facecolors="none", edgecolors=INK,
                   linewidths=0.7, linestyles=(0, (2, 1.5)), zorder=4.5)
ax.text(103, 1.0, "squares (above each row): L/D = 5,  circles (below): L/D = 3.5",
        ha="right", va="top", fontsize=0.75 * FS)

from matplotlib.lines import Line2D
from matplotlib.patches import Patch
leg = [Line2D([], [], color=RED35, lw=1.8, label="L/D = 3.5 boundary"),
       Line2D([], [], color=INK, lw=1.4, ls=(0, (4, 2.5)),
              label="L/D = 5 boundary (solid: bracketed; dashed: hypothetical)"),
       Line2D([], [], ls="none", marker="s", ms=7, mfc=STABLE_C, mec=INK, mew=0.5,
              label="L/D = 5 stable"),
       Line2D([], [], ls="none", marker="s", ms=7, mfc=UNSTABLE_C, mec=INK, mew=0.5,
              label="L/D = 5 unstable"),
       Patch(fc=C_BOTH, ec="none", label="stable for both (overlap)"),
       Patch(fc=C_35, ec="none", label="stable for L/D = 3.5 only"),
       Patch(fc=C_5, ec="none", label="stable for L/D = 5 only"),
       Line2D([], [], ls="none", marker="o", ms=9, mfc="none", mec=INK, mew=0.7,
              label="L/D = 5 provisional (run stopped before t = 20 s)"),
       Line2D([], [], ls="none", marker="s", ms=8, mfc="none", mec="0.45", mew=0.8,
              label="L/D = 5 no verdict yet (to resubmit)")]
# 2026-11-03: the two "early, leaning stable / unstable" entries are dropped; no run is early now
# 2026-11-04: the 'no verdict' entry is listed only if some point has no verdict
if not any(st is None for _, _, st, _ in LD5):
    leg = [l for l in leg if not l.get_label().startswith("L/D = 5 no verdict")]
# 2026-11-08: the 'provisional' entry is listed only if some point is not final
if all(final for _, _, st, final in LD5 if st is not None):
    leg = [l for l in leg if not l.get_label().startswith("L/D = 5 provisional")]
# the L/D = 3.5-only patch is listed only if that region exists
if not np.any(a35 > lo + 1e-9):
    leg = [l for l in leg if l.get_label() != "stable for L/D = 3.5 only"]
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
          fontsize=0.7 * FS, frameon=False, columnspacing=1.5)

# second colour bar, to the right of the C_L,rms one
cb.set_label(r"$L/D = 3.5$:  $C_{L,\mathrm{rms}}$")
p1 = cb.ax.get_position()
cax2 = fig.add_axes([p1.x1 + 0.08, p1.y0, p1.width, p1.height])
sm = plt.cm.ScalarMappable(norm=N2, cmap=CM2)
cb2 = fig.colorbar(sm, cax=cax2, ticks=[0.5, 1.5])
cb2.ax.set_yticklabels(["stable", "unstable"], rotation=90, va="center")
cb2.set_label(r"$L/D = 5$ ($C_{L,\mathrm{rms}}$ criterion, $5\times10^{-3}$)")
cb2.outline.set_linewidth(0.6)
cb2.ax.tick_params(length=0)

for ext in ("pdf", "png"):
    p = os.path.join(HERE, f"fig_stability_map_LD5.{ext}")
    fig.savefig(p, dpi=300 if ext == "png" else None, bbox_inches="tight")
    print("wrote", p)
