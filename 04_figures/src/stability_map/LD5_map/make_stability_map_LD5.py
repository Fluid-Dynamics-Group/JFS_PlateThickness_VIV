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
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = P("/media/iman/Expansion/ubuntu_system/pronghorn_boundary/make_stability_map_onoff.py")  # 2026-11-10: rendered locally (HDD full)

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
ONSET5 = [(H5_LO, 5.0, True), (0.10, 5.0, True), (0.20, 28.75, False),
          (0.25, 26.25, True), (0.30, 37.5, True), (0.35, 37.5, False),
          (0.40, 37.5, True), (0.45, 37.5, False), (0.50, 37.5, False),
          (0.55, 22.5, True), (0.60, 27.5, False), (0.70, 22.5, False),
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
    (30, 0.50, "S", True),      # DONE t 20.00, 3.7e-3 (overall 5.9e-3 = kick transient)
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
    (25, 0.55, "U", True),      # DONE t 20.00, 9.77e-3 (overall 1.17e-2)
    (25, 0.60, "S", True),      # DONE t 20.00, 1.37e-3
    (20, 0.70, "S", True),      # DONE t 20.00, 1.71e-3
    # batch 6 (jobs 6230193-97), 2026-11-18 check.sh: RUNNING, t 8.8-10.0 s (~5 s after the
    # t = 4 s release) -> all provisional; overall "UNSTABLE" = kick transient, use last 1 s
    (30, 0.20, "S", False),    # t 10.04, 1 s 2.58e-3 (overall 6.6e-3), below thr.
    (40, 0.35, "U", False),    # t  8.98, 1 s 8.13e-3 (overall 8.5e-3), not decaying
    (40, 0.45, None, False),   # t  9.36, 1 s 5.14e-3 = on threshold, no verdict
    (40, 0.50, "S", False),    # t  8.94, 1 s 3.43e-3 (overall 7.0e-3), below thr.
    (30, 0.60, "U", False),    # t  8.76, 1 s 3.22e-2 (overall 7.4e-2), 6x thr.
    (25, 0.70, None, False),   # 2026-11-18: still NOT in check.sh -> not submitted yet
    # local rigid h/D = 0.9: settled SHEDDING (C_L,rms 2.0e-2, St 0.133, t 69 s)
    (0.0, 0.90, "U", True),
]

STABLE_C, UNSTABLE_C = "#000000", "#9a9a9a"
CM2 = ListedColormap([STABLE_C, UNSTABLE_C])
N2 = BoundaryNorm([0, 1, 2], 2)

# L/D = 5 squares behind the L/D = 3.5 dots (dots: zorder 4, region fill: 0)
for u, h, st, final in LD5:
    if st in ("S?", "U?"):
        ax.scatter([u], [h], marker="s", s=120, facecolors="none",
                   edgecolors=STABLE_C if st == "S?" else UNSTABLE_C,
                   linewidths=1.6, linestyles=(0, (1.5, 1)), zorder=3)
        continue
    if st is None:
        ax.scatter([u], [h], marker="s", s=120, facecolors="none", edgecolors="0.45",
                   linewidths=0.8, linestyles=(0, (1, 1.2)), zorder=3)
        continue
    ax.scatter([u], [h], marker="s", s=120, c=[0 if st == "S" else 1], cmap=CM2, norm=N2,
               edgecolors=INK, linewidths=0.5, zorder=3)
    if not final:
        ax.scatter([u], [h], marker="o", s=330, facecolors="none", edgecolors=INK,
                   linewidths=0.7, linestyles=(0, (2, 1.5)), zorder=3)
ax.text(103, 1.0, "circles: L/D = 3.5,  squares: L/D = 5",
        ha="right", va="top", fontsize=0.75 * FS)

from matplotlib.lines import Line2D
from matplotlib.patches import Patch
leg = [Line2D([], [], color=RED35, lw=1.8, label="L/D = 3.5 boundary"),
       Line2D([], [], color=INK, lw=1.4, ls=(0, (4, 2.5)),
              label="L/D = 5 boundary (solid: bracketed; dashed: hypothetical)"),
       Patch(fc=C_BOTH, ec="none", label="stable for both (overlap)"),
       Patch(fc=C_35, ec="none", label="stable for L/D = 3.5 only"),
       Patch(fc=C_5, ec="none", label="stable for L/D = 5 only"),
       Line2D([], [], ls="none", marker="o", ms=9, mfc="none", mec=INK, mew=0.7,
              label="L/D = 5 provisional (still running, t < 20 s)"),
       Line2D([], [], ls="none", marker="s", ms=8, mfc="none", mec="0.45", mew=0.8,
              label="L/D = 5 queued / to submit (batch 6), no verdict yet")]
# 2026-11-03: the two "early, leaning stable / unstable" entries are dropped; no run is early now
# 2026-11-04: the 'no verdict' entry is listed only if some point has no verdict
if not any(st is None for _, _, st, _ in LD5):
    leg = [l for l in leg if not l.get_label().startswith("L/D = 5 queued")]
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
