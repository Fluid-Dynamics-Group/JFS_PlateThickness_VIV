#!/usr/bin/env python3
"""Panel (c) of cp_mean_rms_distribution_slip -- mean Cp along the plate -- on
its own, for the bottom row of Fig. 3.

Drawn with plot_cp_mean_rms.py's own style(), draw(), crit() and
body_brackets() (CP_SET=slip), so curves, colours, reattachment dots and the
`Plate` bracket are the published ones.  Only the canvas is the Fig. 3
bottom-row slot and the type is 13 pt; the legend that sat across the top of
the four-panel figure is carried above this one panel.
"""
import os
import sys
os.environ["CP_SET"] = "slip"
sys.path.insert(0, "/home/iman/publication")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import plot_cp_mean_rms as pc
from plot_cp_distribution import critical_points, NO_REATT_DOT

pc.FS = 17.0
pc.style()

data = pc.load()
reatt = {k: v for k, v in critical_points(data, "flap", "reattachment").items()
         if k not in NO_REATT_DOT}

fig = plt.figure(figsize=(6.4, 4.95))
ax = fig.add_axes([0.5078, 0.2020, 0.4734, 0.5051])
y0, y1 = pc.draw(ax, data, "cp", pc.S_JOIN, pc.S_TE, 8)
pad = 0.06 * (y1 - y0)
ax.set_ylim(y0 - pad, y1 + pad)
ax.set_xlim(pc.S_JOIN - 0.03, pc.S_TE + 0.03)
ax.set_xlabel("$s/D$", labelpad=1)
pc.body_brackets(ax, ((pc.S_JOIN, pc.S_TE, "Plate"),), y=-0.33)
pc.crit(ax, reatt, True, 8.0)   # Fig. 3: larger dots
ax.set_ylabel("Mean Pressure Coefficient")
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_major_locator(MultipleLocator(0.1))   # as published
ax.yaxis.set_minor_locator(AutoMinorLocator(2))

# the published legend (frameless, line keys, reattachment dot), plate cases
h, l = [], []
for name in pc.ORDER:
    if name == "cyl" or name not in data:
        continue                      # the cylinder has no plate
    h.append(Line2D([], [], color=pc.COLOUR[name], lw=1.6))
    l.append("thin plate" if name == "thin" else f"$t/D$ = {pc.LABEL[name]}")
h.append(Line2D([], [], color="none", marker="o", mfc=pc.INK, mec="white",
                ms=8.0))
l.append("reattachment")
ax.legend(h, l, loc="lower right", bbox_to_anchor=(1.0, 1.180), ncol=4,   # Fig. 3: spread out
          frameon=False, fontsize=pc.FS, handlelength=1.5, handletextpad=0.3,
          columnspacing=0.6, labelspacing=0.25, borderaxespad=0.0)

fig.savefig("cp_mean_plate.png", dpi=600, facecolor="white")
fig.savefig("cp_mean_plate.pdf", facecolor="white")
print("written: cp_mean_plate.{png,pdf}")
