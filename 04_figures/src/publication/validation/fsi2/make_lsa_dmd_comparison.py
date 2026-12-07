#!/usr/bin/env python3
"""LSA against DMD against DNS for the leading (shedding) mode -- 2 x 2.

    fig_lsa_dmd_comparison.pdf / .png

    (a) St vs Re, bare cylinder, FELiCS LSA about the steady BASE flow and about
        the DNS time-MEAN flow, against the experimental St-Re fits
    (b) St vs Re, DMD of the same DNS: GROWTH window (small-amplitude, the
        base-flow counterpart) and SATURATED window (limit cycle, the mean-flow
        counterpart), against the same fits
    (c) St vs h/D, cylinder + splitter plate, linearised about the DNS time-MEAN
        flow: mean-flow LSA, DMD of the saturated window, and DNS; the
        steady BASE-flow counterparts (blue, dashed): base-flow LSA and DMD of
        the growth window.  Here colour + line give the flow (red solid = mean,
        blue dashed = base) and the marker the method (circle LSA, square DMD);
        DNS is the one measured frequency
    (d) St vs Re, all four -- LSA base, LSA mean, DMD growth, DMD saturated

Style, colours and type follow flexible_final/make_summary_figure.py: STIX,
ticks in, none on the top spine, every piece of type at the size the caption
prints at (8.7 pt at the JFM text width), filled circles joined by thin lines,
blue / red / black.  Here blue = base flow (or its DMD counterpart), red = mean
flow (or its DMD counterpart), black = experiment / DNS.  LSA is drawn with
circles and solid lines, DMD with squares and dashed lines, so (d) reads
without the colour alone.

Data
----
base-flow LSA   FELiCS/workDir/thickness_analysis/leading_modes_lambda.csv
                (sweep 'reynolds', Re 44-125; case 'cylinder' is Re = 150)
mean-flow LSA   felics_meanflow_sweep.csv (FELiCS/workDir/mean_flow_sweep)
DMD, Re         dmd_results.csv (/media/iman/data/cylinder_Re_sweep)
mean-flow LSA   FELiCS/workDir/mean_flow_thickness/<case>/output_dir/spectrum.csv
    h/D         (omega = 2 pi St in D/U units); the shedding mode is the
                least-damped one within 25 % of the DNS St -- the thin case also
                has a low-frequency branch at St ~ 0.086 that is not shedding
base-flow LSA   leading_modes_lambda.csv, sweep 'thickness' (as for Re, the
    h/D         steady base flow), drawn only where it is unstable (lambda_r > 0)
DMD, h/D        dmd_thickness_meanflow.csv (copy of
                thickness_meanflow_sweep/dmd_thickness_results.csv): SATURATED
                window -> mean flow, GROWTH window (cycles at 2-10 % of the
                saturated lift amplitude; no bars in (c)) -> base flow
DNS, h/D        D / (lift period) of the same runs, averaged over >= 20 shedding
                periods (CASES in mean_flow_thickness/make_cases.py)
experiment      Williamson (1988) and Roshko (1954) St-Re fits

In (c) only the shedding thicknesses are drawn: in the steady band
0.23 < h/D < 0.75 there is no time-mean of an unsteady flow to linearise about.
The thin plate (h/D -> 0) is drawn at h/D = 0.  (c) is also written on its own
as fig_lsa_dmd_comparison_c.pdf / .png.  The base-flow version of (c) is kept
in make_lsa_dmd_comparison.py.pre_meanflow_c_20260929.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import csv
import math
import os

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
TA = P("/home/iman/FELICS/FELiCS/workDir/thickness_analysis")
OUT = os.path.join(HERE, "fig_lsa_dmd_comparison")

# ------------------------------------------------------------ style (summary)
INK = "#1a1a19"
BLUE = "#0343DF"
RED = "#FF0000"
FIG_W = 7.2
JFM_TEXT_W = 382.6 / 72.0
FS = 8.7 * FIG_W / JFM_TEXT_W                 # 11.8 pt drawn, 8.7 pt printed
MS = 6.0                                      # marker size
LW = 1.1
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": FS,
    "axes.linewidth": 0.9, "axes.edgecolor": INK, "axes.labelcolor": INK,
    "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": False, "ytick.right": True,
    "xtick.major.size": 5.6, "ytick.major.size": 5.6,
    "xtick.minor.size": 3.1, "ytick.minor.size": 3.1,
    "xtick.major.pad": 3.5, "ytick.major.pad": 3.5,
    "axes.labelpad": 3.0, "savefig.facecolor": "white",
})

# ---------------------------------------------------------------------- data
rows = list(csv.DictReader(open(os.path.join(TA, "leading_modes_lambda.csv"))))
base = [(float(r["parameter"]), float(r["strouhal"]), float(r["lambda_r"]))
        for r in rows if r["sweep"] == "reynolds"]
cyl = next(r for r in rows if r["case"] == "cylinder")          # Re = 150
base.append((150.0, float(cyl["strouhal"]), float(cyl["lambda_r"])))
base.sort()
Re_b, St_b, sig_b = map(np.array, zip(*base))

mf = np.genfromtxt(os.path.join(HERE, "felics_meanflow_sweep.csv"),
                   delimiter=",", names=True)
dm = np.genfromtxt(os.path.join(HERE, "dmd_results.csv"), delimiter=",",
                   names=True, dtype=None, encoding=None)
gr, sa = dm[dm["window"] == "growth"], dm[dm["window"] == "saturated"]

# thickness sweep
# thickness sweep, all about the DNS time-mean flow (Re = 151.5)
MFT = P("/home/iman/FELICS/FELiCS/workDir/mean_flow_thickness")
D_REF = 0.1
TH = {"thin": (0.0, 0.68430), "t0.1D": (0.1, 0.69342), "t0.2D": (0.2, 0.70442),
      "t0.775D": (0.775, 0.68483), "t1.0D": (1.0, 0.77921)}   # h/D, DNS period
th_dns, th_lsa = [], []
for name, (hd, period) in TH.items():
    st_dns = D_REF / period
    th_dns.append((hd, st_dns))
    om = np.loadtxt(os.path.join(MFT, name, "output_dir", "spectrum.csv"),
                    delimiter=",", skiprows=1, ndmin=2)
    st, sig = om[:, 0] / (2 * math.pi), om[:, 1]
    near = np.abs(st - st_dns) < 0.25 * st_dns
    k = np.flatnonzero(near)[np.argmax(sig[near])]
    th_lsa.append((hd, st[k], sig[k]))
_dt = list(csv.DictReader(open(os.path.join(HERE, "dmd_thickness_meanflow.csv"))))
th_dmd = [(float(r["hD"]), float(r["St"]), float(r["sigma"]))
          for r in _dt if r["window"] == "saturated"]
th_dmd_g = sorted((float(r["hD"]), float(r["St"]), float(r["St_lo"]),
                   float(r["St_hi"])) for r in _dt if r["window"] == "growth")
th_base = sorted((0.0 if r["case"] == "thin" else float(r["parameter"]),
                  float(r["strouhal"]), float(r["lambda_r"]))
                 for r in rows if r["sweep"] == "thickness"
                 and r["case"] != "cylinder" and not r["case"].endswith("_r1.5")
                 and float(r["lambda_r"]) > 0)
th_dns.sort(); th_lsa.sort(); th_dmd.sort()

# experiments
Re_w = np.linspace(47, 155, 200)
St_will = -3.3265 / Re_w + 0.1816 + 1.6e-4 * Re_w      # Williamson (1988)
Re_r = np.linspace(50, 150, 200)
St_rosh = 0.212 * (1.0 - 21.2 / Re_r)                   # Roshko (1954)


# ------------------------------------------------------------------- helpers
def lsa(ax, x, y, c, label):
    ax.plot(x, y, "-o", color=c, lw=LW, ms=MS, mec=c, label=label, zorder=4)


def dmd(ax, x, y, c, label, err=None):
    if err is not None:
        ax.errorbar(x, y, yerr=err, fmt="none", ecolor=c, elinewidth=0.8,
                    capsize=2.5, zorder=3)
    ax.plot(x, y, "--s", color=c, lw=LW, ms=MS - 0.6, mec=c, label=label,
            dashes=(4, 2), zorder=4)


def experiments(ax):
    ax.plot(Re_w, St_will, "-", color=INK, lw=1.0, label="Williamson (1988)",
            zorder=2)
    ax.plot(Re_r, St_rosh, ":", color=INK, lw=1.2, label="Roshko (1954)",
            zorder=2)


def re_axis(ax):
    ax.set_xlim(40, 156)
    ax.set_xticks([50, 75, 100, 125, 150])
    # headroom above the curves carries the legend
    ax.set_ylim(0.09, 0.262)
    ax.set_yticks([0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24])
    ax.set_xlabel(r"$Re$")
    ax.set_ylabel(r"$St$")
    ax.minorticks_on()


def legend(ax, **kw):
    kw.setdefault("loc", "upper left")
    ax.legend(frameon=False, fontsize=FS, handlelength=2.2, handletextpad=0.4,
              labelspacing=0.12, borderaxespad=0.3, **kw)


def panel_c(ax, with_legend=True):
    """St vs h/D about the time-mean flow; each shedding branch drawn apart."""
    for lo, hi in ((0.0, 0.25), (0.7, 1.01)):
        first = lo == 0.0
        pts = [p for p in th_lsa if lo <= p[0] <= hi]
        lsa(ax, [p[0] for p in pts], [p[1] for p in pts], RED,
            "LSA, mean flow" if first else None)
        pts = [p for p in th_dmd if lo <= p[0] <= hi]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "-s", color=RED,
                lw=LW, ms=MS - 0.6, mec=RED, zorder=4,
                label="DMD, mean flow (saturated)" if first else None)
        pts = [p for p in th_base if lo <= p[0] <= hi]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "--o", color=BLUE,
                lw=LW, ms=MS - 1.5, mec=BLUE, dashes=(4, 2), zorder=4,
                label="LSA, base flow" if first else None)
        pts = [p for p in th_dmd_g if lo <= p[0] <= hi]
        x, y = [p[0] for p in pts], [p[1] for p in pts]
        ax.plot(x, y, "--s", color=BLUE, lw=LW, ms=MS - 0.6, mec=BLUE,
                dashes=(4, 2), zorder=4, label="DMD, base flow (growth)" if first else None)
        pts = [p for p in th_dns if lo <= p[0] <= hi]
        # open, larger circles: DMD of the saturated flow lands on the DNS value
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "-o", color=INK,
                lw=LW, ms=MS + 3.0, mfc="none", mew=1.0,
                label="DNS" if first else None, zorder=5)
    ax.axvspan(0.225, 0.745, color="0.93", lw=0, zorder=0)
    ax.text(0.485, 0.1575, "no shedding", ha="center", va="top", fontsize=FS,
            color="0.35")
    ax.set_xlim(-0.04, 1.04)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_ylim(0.10, 0.16)
    ax.set_yticks([0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16])
    ax.set_xlabel(r"$h/D$")
    ax.set_ylabel(r"$St$")
    ax.minorticks_on()
    if with_legend:
        legend(ax, loc="lower center", bbox_to_anchor=(0.45, 0.02))


# -------------------------------------------------------------------- figure
def main():
    fig, axs = plt.subplots(2, 2, figsize=(FIG_W, 6.6))
    fig.subplots_adjust(left=0.105, right=0.985, top=0.955, bottom=0.085,
                        wspace=0.30, hspace=0.34)
    (a, b), (c, d) = axs

    # (a) LSA
    experiments(a)
    lsa(a, Re_b, St_b, BLUE, "LSA, base flow")
    lsa(a, mf["Re"], mf["St_mean"], RED, "LSA, mean flow")
    re_axis(a)
    legend(a, loc="upper left")

    # (b) DMD
    experiments(b)
    # 2026-09-30: no bar at Re = 150 (short growth window, wide spread)
    g = gr[gr["Re"] < 150]
    b.errorbar(g["Re"], g["St"], yerr=[g["St"] - g["St_lo"], g["St_hi"] - g["St"]],
               fmt="none", ecolor=BLUE, elinewidth=0.8, capsize=2.5, zorder=3)
    dmd(b, gr["Re"], gr["St"], BLUE, "DMD, base flow (growth)")
    dmd(b, sa["Re"], sa["St"], RED, "DMD, mean flow (saturated)")
    re_axis(b)
    legend(b, loc="upper left")

    # (c) thickness, about the time-mean flow
    panel_c(c)

    # (d) all four; the experimental fits are left to (a) and (b)
    lsa(d, Re_b, St_b, BLUE, "LSA, base flow")
    lsa(d, mf["Re"], mf["St_mean"], RED, "LSA, mean flow")
    dmd(d, gr["Re"], gr["St"], BLUE, "DMD, base flow (growth)")
    dmd(d, sa["Re"], sa["St"], RED, "DMD, mean flow (saturated)")
    re_axis(d)
    legend(d, loc="upper left")

    for ax, lab in zip(axs.ravel(), "abcd"):
        ax.text(0.0, 1.015, f"({lab})", transform=ax.transAxes, ha="left",
                va="bottom", fontsize=FS)

    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}.{ext}", dpi=400 if ext == "png" else None,
                    bbox_inches="tight")
        print("wrote", f"{OUT}.{ext}")

    # (c) on its own, one panel of the 2 x 2 at the same type size
    fc, axc = plt.subplots(figsize=(FIG_W / 2, 3.1))
    panel_c(axc)
    for ext in ("pdf", "png"):
        fc.savefig(f"{OUT}_c.{ext}", dpi=400 if ext == "png" else None,
                   bbox_inches="tight")
        print("wrote", f"{OUT}_c.{ext}")

    # ------------------------------------------------------------------- report
    print("\nRe   LSA-base  LSA-mean  DMD-growth  DMD-sat   Williamson")
    for i, Re in enumerate(mf["Re"]):
        sb = np.interp(Re, Re_b, St_b)
        print(f"{Re:4.0f}  {sb:.4f}    {mf['St_mean'][i]:.4f}    "
              f"{gr['St'][i]:.4f}      {sa['St'][i]:.4f}    "
              f"{-3.3265 / Re + 0.1816 + 1.6e-4 * Re:.4f}")
    print("\nh/D    DNS      DMD-sat  LSA-mean  sigma-LSA  DMD-growth  LSA-base")
    base_at = {round(h, 3): st for h, st, _ in th_base}
    for (h, sd), (_, sm, _), (_, sl, gl), (_, sg, _, _) in zip(th_dns, th_dmd, th_lsa,
                                                               th_dmd_g):
        print(f"{h:5.3f}  {sd:.4f}   {sm:.4f}   {sl:.4f}    {gl:+.4f}    {sg:.4f}"
              f"      {base_at.get(round(h, 3), float('nan')):.4f}")


if __name__ == "__main__":
    main()
