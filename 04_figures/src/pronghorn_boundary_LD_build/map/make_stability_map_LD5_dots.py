#!/usr/bin/env python3
"""Simple stability map, L/D = 5 and L/D = 3.5: markers and boundary lines only (2026-11-16).

Data read with ast from make_stability_map_LD5.py (ONSET5, LD5) and from the L/D = 3.5
reference script (ONSET, RUNS, NO_CL_UNSTABLE), so the figures stay in sync; no
shading, no colour bars.  Same convention as fig_stability_map_LD5:
    black dots = L/D = 5 (drawn DY above the row), red dots = L/D = 3.5 (DY below)
    filled = stable (C_L,rms < 5e-3), open = unstable (C_L,rms >= 5e-3)
    large grey dotted ring = L/D = 5 queued / to submit, no verdict yet
"""
import ast
import os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
SRC5 = os.path.join(HERE, "make_stability_map_LD5.py")
SRC35 = "/media/iman/Expansion/ubuntu_system/pronghorn_boundary/make_stability_map_onoff.py"


def grab(path, names):
    """Evaluate the top-level assignments (=, +=) to `names` in `path`."""
    ns = {"np": np}
    for node in ast.parse(open(path).read()).body:
        if isinstance(node, (ast.Assign, ast.AugAssign)):
            tgts = node.targets if isinstance(node, ast.Assign) else [node.target]
            ids = set()
            for t in tgts:
                ids |= {n.id for n in ast.walk(t) if isinstance(n, ast.Name)}
            if ids & names:
                exec(compile(ast.Module([node], []), path, "exec"), ns)
    return ns


d5 = grab(SRC5, {"H5_LO", "H5_HI", "ONSET5", "LD5"})
ONSET5, LD5 = d5["ONSET5"], d5["LD5"]
try:
    d35 = grab(SRC35, {"H_LO", "H_HI", "ONSET", "THRESHOLD", "RIGID", "RUNS",
                       "NO_CL_UNSTABLE"})
    ONSET35 = d35["ONSET"]
    RUNS35 = [(u, h, c < d35["THRESHOLD"]) for u, h, c in d35["RUNS"]]
    RUNS35 += [(u, h, False) for u, h in d35["NO_CL_UNSTABLE"]]
except OSError:                      # external HDD not mounted
    ONSET35, RUNS35 = None, []

INK = "#1a1a19"
RED35 = "#d62728"
JFM_TEXT_W = 382.6 / 72.0
FIG_W = 6.0
FS = 8.7 * FIG_W / JFM_TEXT_W
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": FS, "text.color": INK,
    "axes.edgecolor": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "savefig.facecolor": "white",
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
})

fig, ax = plt.subplots(figsize=(FIG_W, 0.72 * FIG_W))
DY = 0.013   # vertical offset of the dots (h/D) so the two L/D values sit side by side

# boundaries
if ONSET35 is not None:
    h, u, _ = map(np.array, zip(*ONSET35))
    for xs, ys in ((u, h), ([-4, u[0]], [h[0]] * 2), ([-4, u[-1]], [h[-1]] * 2)):
        ax.plot(xs, ys, color=RED35, lw=1.6, solid_capstyle="butt", zorder=1)
bl = dict(color=INK, lw=1.4, solid_capstyle="butt", zorder=2)
dl = dict(color=INK, lw=1.2, ls=(0, (4, 2.5)), zorder=2)
h5, u5, ok5 = map(np.array, zip(*ONSET5))
ax.plot([-4, u5[0]], [h5[0], h5[0]], **dl)
ax.plot([-4, u5[-1]], [h5[-1], h5[-1]], **bl)
for i in range(len(h5) - 1):
    ax.plot(u5[i:i + 2], h5[i:i + 2], **(bl if ok5[i] and ok5[i + 1] else dl))

# L/D = 5: large black dots
for u, h, st, _final in LD5:
    if st is None:
        ax.scatter([u], [h + DY], marker="o", s=30, facecolors="none", edgecolors="0.45",
                   linewidths=0.8, linestyles=(0, (1, 1.2)), zorder=3)
    elif st.startswith("S"):
        ax.scatter([u], [h + DY], marker="o", s=30, c=INK, edgecolors=INK, linewidths=0.6,
                   zorder=3)
    else:
        ax.scatter([u], [h + DY], marker="o", s=30, facecolors="white", edgecolors=INK,
                   linewidths=1.0, zorder=3)
# L/D = 3.5: small red dots, on top
for u, h, stable in RUNS35:
    ax.scatter([u], [h - DY], marker="o", s=30, facecolors=RED35 if stable else "white",
               edgecolors=RED35, linewidths=1.0, zorder=4)

ax.set_xlim(-4, 105)
ax.set_ylim(-0.05, 1.05)
ax.set_xticks([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100])
ax.set_xticklabels(["rigid"] + [str(v) for v in range(10, 101, 10)])
ax.set_xlabel(r"$U_p^*$")
ax.set_ylabel(r"$h/D$")

leg = [Line2D([], [], ls="none", marker="o", ms=5.5, mfc=INK, mec=INK, label="L/D = 5 stable"),
       Line2D([], [], ls="none", marker="o", ms=5.5, mfc="white", mec=INK, label="L/D = 5 unstable"),
       Line2D([], [], color=INK, lw=1.4, label="L/D = 5 boundary (bracketed)"),
       Line2D([], [], color=INK, lw=1.2, ls=(0, (4, 2.5)), label="L/D = 5 boundary (not bracketed)")]
if any(st is None for _, _, st, _ in LD5):
    leg.append(Line2D([], [], ls="none", marker="o", ms=5.5, mfc="none", mec="0.45",
                      label="L/D = 5 queued / to submit"))
if ONSET35 is not None:
    leg += [Line2D([], [], ls="none", marker="o", ms=5.5, mfc=RED35, mec=RED35,
                   label="L/D = 3.5 stable"),
            Line2D([], [], ls="none", marker="o", ms=5.5, mfc="white", mec=RED35,
                   label="L/D = 3.5 unstable"),
            Line2D([], [], color=RED35, lw=1.6, label="L/D = 3.5 boundary")]
ax.legend(handles=leg, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3,
          fontsize=0.72 * FS, frameon=False, columnspacing=1.2)

for ext in ("pdf", "png"):
    p = os.path.join(HERE, f"fig_stability_map_LD5_dots.{ext}")
    fig.savefig(p, dpi=300 if ext == "png" else None, bbox_inches="tight")
    print("wrote", p)
