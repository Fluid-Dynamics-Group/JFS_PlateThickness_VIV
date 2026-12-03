#!/usr/bin/env python3
"""
Cp distribution over the cylinder + splitter-plate surface, for the whole t/D
sweep, in the layout of Fig. 12 of the reference article (pressure_coefficient_
variation.png):

    (a) full surface, s/D = 0 (front stagnation) -> 5.07 (plate trailing edge),
        with the cylinder / plate extents marked under the axis
    (b) zoom on the plate, s/D = 1.57 -> 5.07, where the cases separate

Solid = upper surface, dotted = lower surface.

The x axis is ARC LENGTH along the wetted surface, not streamwise distance, so
5.07 is not a 5D plate: the plate is 3.5D in every case, and the axis is

    pi D / 2  (half perimeter, front stagnation -> rear of cylinder)  =  1.5708
  + 3.5       (plate)                                                 =  5.0708

The front-to-rear straight-line distance is 1D, but the path around the
semicircle is pi/2 = 1.571 D, which is where the junction value comes from.
Trailing-edge position checked against the mesh for all ten cases: x_TE/D ~ 4.0
from the cylinder centre, cylinder rear at 0.5 -> plate length 3.5D throughout.

KNOWN LIMITATION: S_JOIN below is fixed at pi/2, but the junction moves upstream
as the plate thickens -- the flat face meets the circle at theta_j = arcsin(t/D)
before the rear point, so s_join/D = (pi - arcsin(t/D))/2: 1.567 (thin), 1.418
(0.3D), 1.309 (0.5D), 1.131 (0.775D).  extract_cp.py computes this per case, so
the DATA is right; only the dashed line and the Cylinder/Plate brackets are
drawn at the thin-plate junction, and panel (b) starting at pi/2 clips the front
of the thick-plate curves (up to 0.44 D on 0.775D).

Data comes from extract_cp.py, which is where all the normalisation decisions
live and are justified.  The three that matter:

  * D is fitted per case from the cylinder patch, never assumed: the plate cases
    have D = 0.1 but the bare-cylinder case has D = 1.0 (with nu scaled x10 to
    hold Re = 150), so a shared D would stretch its s/D axis tenfold.
  * Cp = 2 (p - p_inf) with p kinematic and U = 1; p_inf is the inlet-plane mean
    of that case, NOT zero.  Each case pins p = 0 at its outlet, so the upstream
    level is set by the body's drag and differs case to case (0.023 to 0.150) --
    referencing to zero would offset Cp by up to 0.24 between cases.
  * Cp is a time mean over whole shedding periods (steady cases: last 1 s), so
    no case is caught at a different phase of its cycle.  Shedding periods differ
    by 8x across the set, so a common wall-clock sample time would be meaningless.

Solid black circles mark the FLOW REATTACHMENT points on the plate, as in the
reference figure ("The flow reattachment points are marked with a solid
circle").  They come from extract_reattachment.py, which applies the article's
own definition -- the sign change of the surface vorticity, equivalently of the
wall shear -- to the same time-averaged field that produced the Cp curve the dot
sits on.  Cases whose recirculation is longer than the plate (thin, 0.1D, 0.2D,
0.3D) carry no dot, because their mean flow never reattaches on the plate; the
reference figure likewise leaves its stiffest case unmarked.

0.775D carries no dot either, for a different reason -- see NO_REATT_DOT below.

Open black circles mark BOUNDARY-LAYER SEPARATION on the cylinder, found by the
same criterion.  It is a different critical point from reattachment, so it gets
a different symbol rather than the same solid dot.  All ten cases separate
within s/D = 0.951-0.986 -- 0.7% of the axis -- so panel (a) carries an inset
that resolves the cluster.

Colour: t/D is an ORDERED parameter, so the nine plate cases take a rainbow ramp
that still runs monotonically in hue with t/D (violet -> blue -> teal -> green ->
amber -> orange -> red), which separates nine curves far better than the lightness
steps of a single-hue ramp.  Pale yellow is skipped: it disappears against white
at this line width.  The bare cylinder is black, as in the reference figure, so it
reads as the baseline and does not compete with the warm end of the ramp.  Even so,
every curve is labelled directly at its right-hand end in panel (b) -- identity
never rests on colour alone.
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
SUFFIX = "_slip" if os.environ.get("CP_SET", "") == "slip" else ""   # see extract_cp.py
NPZ = os.path.join(HERE, f"cp_data{SUFFIX}.npz")
RNPZ = os.path.join(HERE, f"reattachment{SUFFIX}.npz")
OUT = os.path.join(HERE, f"cp_distribution{SUFFIX}.png")

# nine steps of a rainbow ramp, ordered in hue with t/D (cool -> warm)
RAMP = ["#8e44c8", "#3a56d4", "#1f8fe0", "#00a9a0", "#2fae3e",
        "#8fbc16", "#e0a020", "#ef6a1c", "#d62728"]
CYL = "#1a1a1a"
INK = "#1a1a1a"
MUTED = "#52514e"
GRID = "#dcdcdc"

ORDER = ["thin", "0.1D", "0.2D", "0.3D", "0.4D", "0.5D", "0.6D", "0.7D", "0.775D"]
LABEL = {"thin": "thin", "0.1D": "0.1", "0.2D": "0.2", "0.3D": "0.3",
         "0.4D": "0.4", "0.5D": "0.5", "0.6D": "0.6", "0.7D": "0.7",
         "0.775D": "0.775"}

# s/D at the cylinder-plate junction = half perimeter pi D / 2 -> pi/2 = 1.5708.
# Exact for the thin plate only; see KNOWN LIMITATION above.  Annotation only --
# the Cp data itself uses the per-case junction from extract_cp.py.
S_JOIN = np.pi / 2

# Cases whose reattachment dot is suppressed even though extract_reattachment.py
# does find a crossing for them.
#
# 0.775D: the run has NOT reached its limit cycle.  Its lift amplitude is still
# growing exponentially at the end of the record -- Cl amp = 0.0011, 0.0022,
# 0.0041, 0.0072, 0.0104 over the 20-30, 30-40, 40-50, 50-60, 60-68 s windows,
# an envelope growth rate of +0.061 1/s that matches the +0.081 1/s DMD growth
# rate of the leading mode of this case.  At t = 68.2 it sits at 1-2% of the
# amplitude the saturated shedders reach (0.053 at 0.2D, 0.398 at 0.1D, 0.689
# thin) and is still doubling every ~11 s.  So the "mean over 6 shedding
# periods" is a mean of a near-base flow, and its reattachment point (s/D =
# 2.036, moving only 2.031-2.039 across the window) is the BASE-FLOW value, not
# the saturated-shedding one the other dots represent.  Rather than mark a
# reattachment point for an oscillating case that is still evolving, no dot is
# drawn; the 0.775D Cp curve is unaffected.  Restore the dot once the case has
# been run to saturation.
NO_REATT_DOT = {"0.775D"}


def load():
    z = np.load(NPZ)
    names = sorted({k.split("__")[0] for k in z.files})
    return {n: {k.split("__")[1]: z[k] for k in z.files if k.startswith(n + "__")}
            for n in names}


def curve(rec, side):
    """s/D and Cp for one surface, ordered along the body."""
    m = rec["side"] == side
    s, cp = rec["s_over_D"][m], rec["cp"][m]
    o = np.argsort(s)
    return s[o], cp[o]


def critical_points(data, part, kind):
    """{case: [(s/D, Cp, side)]} for one class of critical point on one body.

    Cp is read off the plotted curve at that s/D, so the mark lands exactly on
    the line it belongs to rather than near it.
    """
    if not os.path.exists(RNPZ):
        return {}
    z = np.load(RNPZ, allow_pickle=True)
    out = {}
    for name in data:
        pts = []
        for side, tag in ((1, "upper"), (-1, "lower")):
            ks, kk = f"{name}__{part}_{tag}_s", f"{name}__{part}_{tag}_kind"
            if ks not in z.files:
                continue
            for s0, k in zip(z[ks], z[kk]):
                if str(k) != kind:
                    continue
                s, cp = curve(data[name], side)
                pts.append((float(s0), float(np.interp(s0, s, cp)), side))
        if pts:
            out[name] = pts
    return out


def main():
    data = load()
    reatt = critical_points(data, "flap", "reattachment")
    reatt = {k: v for k, v in reatt.items() if k not in NO_REATT_DOT}
    sep = critical_points(data, "cylinder", "separation")

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.linewidth": 0.8, "axes.edgecolor": INK,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.color": INK, "ytick.color": INK,
        "mathtext.default": "regular",
    })

    fig = plt.figure(figsize=(7.2, 7.2), dpi=300)
    ax_a = fig.add_axes([0.093, 0.590, 0.875, 0.385])
    # panel (b) stops short of the right edge to leave room for the end-labels
    ax_b = fig.add_axes([0.235, 0.160, 0.640, 0.300])

    colours = {n: RAMP[i] for i, n in enumerate(ORDER)}
    colours["cyl"] = CYL

    # ---------------- panel (a): whole surface ----------------------------
    ax_a.axhline(0.0, color=INK, lw=0.7, zorder=2)
    ax_a.axvline(S_JOIN, color=MUTED, lw=0.7, ls=(0, (4, 3)), zorder=2)

    for name in ["cyl"] + ORDER:
        if name not in data:
            continue
        for side, style in ((1, "-"), (-1, ":")):
            s, cp = curve(data[name], side)
            ax_a.plot(s, cp, style, color=colours[name], lw=1.3, zorder=3,
                      solid_capstyle="round")

    # flow reattachment points (solid circle, as in the reference figure) and
    # boundary-layer separation on the cylinder (open circle -- a different
    # critical point, so it must not read as the same symbol)
    for name, pts in reatt.items():
        for s0, cp0, _ in pts:
            ax_a.plot([s0], [cp0], "o", color=INK, ms=3.6, mec="white", mew=0.5,
                      zorder=6, clip_on=False)
    for name, pts in sep.items():
        for s0, cp0, _ in pts:
            ax_a.plot([s0], [cp0], "o", mfc="white", mec=INK, mew=0.9, ms=3.6,
                      zorder=6, clip_on=False)

    ax_a.set_xlim(-0.08, 5.15)
    # headroom at the top for the legend: the curves only reach Cp ~ 1 near
    # s/D = 0, so the upper right of the panel is free
    ax_a.set_ylim(-1.42, 1.62)
    ax_a.set_xlabel("$s/D$", labelpad=1)
    ax_a.set_ylabel("$C_p$")
    ax_a.set_yticks(np.arange(-1.0, 1.5, 0.5))
    ax_a.grid(True, color=GRID, lw=0.5, zorder=0)
    ax_a.set_axisbelow(True)
    ax_a.text(0.012, 0.955, "(a)", transform=ax_a.transAxes, va="top", fontsize=10)

    # cylinder / plate extents drawn under the axis
    y = -0.185
    for x0, x1, lab in ((0.0, S_JOIN, "Cylinder"), (S_JOIN, 5.0708, "Plate")):
        ax_a.annotate("", xy=(x0, y), xytext=(x1, y), xycoords=("data", "axes fraction"),
                      textcoords=("data", "axes fraction"), annotation_clip=False,
                      arrowprops=dict(arrowstyle="<->", color=INK, lw=0.7,
                                      shrinkA=0, shrinkB=0))
        ax_a.text(0.5 * (x0 + x1), y + 0.030, lab, transform=ax_a.get_xaxis_transform(),
                  ha="center", va="bottom", fontsize=8.5, color=INK, clip_on=False)
    for xv in (0.0, S_JOIN, 5.0708):
        ax_a.plot([xv, xv], [y - 0.028, y + 0.028], transform=ax_a.get_xaxis_transform(),
                  color=INK, lw=0.7, clip_on=False, zorder=5)

    # ---------------- legend ---------------------------------------------
    handles, labels = [], []
    for name in ["cyl"] + ORDER:
        if name not in data:
            continue
        lab = "cylinder" if name == "cyl" else (
            "thin plate" if name == "thin" else f"$t/D$ = {LABEL[name]}")
        handles.append(Line2D([], [], color=colours[name], lw=1.3))
        labels.append(lab)
    handles.append(Line2D([], [], color=MUTED, lw=1.3, ls="-"))
    labels.append("upper surface")
    handles.append(Line2D([], [], color=MUTED, lw=1.3, ls=":"))
    labels.append("lower surface")
    if reatt:
        handles.append(Line2D([], [], color="none", marker="o", mfc=INK,
                              mec="white", mew=0.5, ms=3.6))
        labels.append("reattachment")
    if sep:
        handles.append(Line2D([], [], color="none", marker="o", mfc="white",
                              mec=INK, mew=0.9, ms=3.6))
        labels.append("separation")
    # top-right: anywhere lower would sit on the suction peak (Cp ~ -1.25 near
    # s/D = 0.6), which an opaque legend would hide entirely
    # five columns, not four: the two extra marker entries would otherwise add a
    # fourth row and the legend would reach down over the inset
    ax_a.legend(handles, labels, ncol=5, loc="upper right", fontsize=7.2,
                frameon=True, framealpha=1.0, edgecolor=GRID, borderpad=0.5,
                handlelength=1.9, columnspacing=1.1, labelspacing=0.34,
                bbox_to_anchor=(0.996, 0.988))

    # ---------------- inset: the separation cluster -----------------------
    # every case separates within s/D = 0.951-0.986, a span 0.7% of the axis,
    # so in panel (a) the ten open circles fall inside one marker width.  The
    # inset is what makes them individually readable; the marks stay in the
    # main panel so it is still complete on its own.
    if sep:
        s_all = [p[0] for v in sep.values() for p in v]
        c_all = [p[1] for v in sep.values() for p in v]
        sx = 0.5 * (min(s_all) + max(s_all))
        x0, x1 = sx - 0.030, sx + 0.030
        y0, y1 = min(c_all) - 0.045, max(c_all) + 0.045

        # the only free rectangle in panel (a): under the legend and above the
        # t/D = 0.775 curve, which is the highest one over this span.  The x tick
        # labels hang BELOW the inset frame, so the bottom edge has to clear that
        # curve by more than the label height -- otherwise "0.99" is struck by the
        # red line, which is what a tighter placement did.
        axi = ax_a.inset_axes([0.435, 0.455, 0.345, 0.265])
        for name in ["cyl"] + ORDER:
            if name not in data:
                continue
            for side, style in ((1, "-"), (-1, ":")):
                s, cp = curve(data[name], side)
                m = (s >= x0 - 0.02) & (s <= x1 + 0.02)
                if m.any():
                    axi.plot(s[m], cp[m], style, color=colours[name], lw=1.1,
                             zorder=3)
        for name, pts in sep.items():
            for s0, cp0, _ in pts:
                axi.plot([s0], [cp0], "o", mfc="white", mec=INK, mew=0.9,
                         ms=4.0, zorder=6)
        axi.set_xlim(x0, x1)
        axi.set_ylim(y0, y1)
        axi.set_xticks([round(sx - 0.02, 2), round(sx + 0.02, 2)])
        axi.set_yticks([-1.0, -0.9, -0.8])
        axi.tick_params(labelsize=6.2, pad=1.5)
        axi.grid(True, color=GRID, lw=0.4, zorder=0)
        axi.set_axisbelow(True)
        for sp in axi.spines.values():
            sp.set_linewidth(0.7)
        # label inside, not as a title: a title would push the inset up into
        # the legend
        axi.text(0.5, 1.012, "separation on the cylinder", fontsize=6.8,
                 color=INK, ha="center", va="bottom", transform=axi.transAxes)
        ind = ax_a.indicate_inset_zoom(axi, edgecolor=MUTED, lw=0.6, alpha=1.0)
        # matplotlib's default pick sends one connector to the inset's BOTTOM-RIGHT
        # corner, and that line runs just under the inset's bottom edge -- straight
        # through the right-hand x tick label.  Terminate both connectors on the
        # left edge instead: the zoom rectangle is down-left of the inset, so the
        # two lines still fan out without crossing, and the tick labels are clear.
        for c, vis in zip(ind.connectors, (True, True, False, False)):  # ll ul lr ur
            c.set_visible(vis)

    # ---------------- panel (b): zoom on the plate ------------------------
    lo, hi = S_JOIN, 5.0708
    ymin, ymax = np.inf, -np.inf
    for name in ORDER:
        if name not in data:
            continue
        for side, style in ((1, "-"), (-1, ":")):
            s, cp = curve(data[name], side)
            m = (s >= lo - 1e-9) & (s <= hi + 1e-9)
            if not m.any():
                continue
            ax_b.plot(s[m], cp[m], style, color=colours[name], lw=1.3, zorder=3,
                      solid_capstyle="round")
            ymin, ymax = min(ymin, cp[m].min()), max(ymax, cp[m].max())

    for name, pts in reatt.items():
        if name not in ORDER:
            continue
        for s0, cp0, _ in pts:
            ax_b.plot([s0], [cp0], "o", color=INK, ms=4.2, mec="white", mew=0.6,
                      zorder=6)

    pad = 0.06 * (ymax - ymin)
    ax_b.set_xlim(lo - 0.03, hi + 0.03)
    ax_b.set_ylim(ymin - pad, ymax + pad)
    ax_b.set_xlabel("$s/D$", labelpad=1)
    ax_b.set_ylabel("$C_p$")
    ax_b.grid(True, color=GRID, lw=0.5, zorder=0)
    ax_b.set_axisbelow(True)
    ax_b.text(0.012, 0.955, "(b)", transform=ax_b.transAxes, va="top", fontsize=10)

    # direct end-labels, so the nine curves are identified by text not hue
    ends = []
    for name in ORDER:
        if name not in data:
            continue
        s, cp = curve(data[name], 1)
        m = s <= hi + 1e-9
        if m.any():
            ends.append((cp[m][-1], name))
    ends.sort()
    span = ax_b.get_ylim()[1] - ax_b.get_ylim()[0]
    prev = -np.inf
    for y_true, name in ends:
        yv = max(y_true, prev + 0.040 * span)      # de-collide stacked labels
        prev = yv
        # leader line back to the curve end, so a nudged label still points at
        # the curve it names
        ax_b.plot([hi + 0.02, hi + 0.13], [y_true, yv], "-", color=colours[name],
                  lw=0.5, clip_on=False, zorder=4)
        ax_b.text(hi + 0.17, yv, LABEL[name], fontsize=7.0, va="center",
                  ha="left", color=colours[name], clip_on=False)

    # plate extent under panel (b)
    y = -0.315
    ax_b.annotate("", xy=(lo, y), xytext=(hi, y), xycoords=("data", "axes fraction"),
                  textcoords=("data", "axes fraction"), annotation_clip=False,
                  arrowprops=dict(arrowstyle="<->", color=INK, lw=0.7,
                                  shrinkA=0, shrinkB=0))
    ax_b.text(0.5 * (lo + hi), y + 0.030, "Plate", transform=ax_b.get_xaxis_transform(),
              ha="center", va="bottom", fontsize=8.5, color=INK, clip_on=False)
    for xv in (lo, hi):
        ax_b.plot([xv, xv], [y - 0.028, y + 0.028], transform=ax_b.get_xaxis_transform(),
                  color=INK, lw=0.7, clip_on=False, zorder=5)

    fig.savefig(OUT, dpi=300, facecolor="white")
    print("saved:", OUT)

    # provenance table alongside the figure
    print(f"\n{'case':8s} {'D':>8s} {'t/D':>7s} {'regime':>9s} {'St':>7s} "
          f"{'window':>18s} {'n':>4s} {'Cp_stag':>8s} {'s_R/D':>8s} {'Cp(R)':>7s} "
          f"{'s_S/D':>8s} {'th_S':>7s} {'Cp(S)':>7s}")
    for name in ["cyl"] + ORDER:
        if name not in data:
            continue
        r = data[name]
        s, cp = curve(r, 1)
        up = [p for p in reatt.get(name, []) if p[2] == 1]
        rs = f"{up[0][0]:8.3f}" if up else f"{'--':>8s}"
        rc = f"{up[0][1]:7.3f}" if up else f"{'--':>7s}"
        sp = [p for p in sep.get(name, []) if p[2] == 1]
        # theta measured from the front stagnation point: s = R(pi - |th|), so
        # the angle turned through is 2 (s/D) radians
        ss = f"{sp[0][0]:8.3f}" if sp else f"{'--':>8s}"
        st = f"{np.degrees(2 * sp[0][0]):7.1f}" if sp else f"{'--':>7s}"
        sc = f"{sp[0][1]:7.3f}" if sp else f"{'--':>7s}"
        print(f"{name:8s} {float(r['D']):8.5f} {float(r['t_over_D']):7.4f} "
              f"{str(r['regime']):>9s} {float(r['St']):7.4f} "
              f"[{float(r['t0']):7.2f},{float(r['t1']):7.2f}] {int(r['nsnap']):4d} "
              f"{cp[0]:8.3f} {rs} {rc} {ss} {st} {sc}")


if __name__ == "__main__":
    main()
