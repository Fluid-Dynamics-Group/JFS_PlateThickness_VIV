#!/usr/bin/env python3
"""Fig. 4 (draft fig4_stability_pod), revised for JFS.

Same panels and data (make_fig4_stability_pod.py is imported for its data:
base-flow LSA, linearised DMD, mean-flow LSA / DMD, DNS, and the fig11 mode
crops).  Changes asked for:
  * (a) the 14-entry discrete legend replaced by a rainbow h/D colour bar
    with a black line and a coloured name per case; all plates as circles,
    the bare cylinder keeps its star and is named on the panel;
  * stable band 0.23 <= h/D <= 0.74 in (b), (c) (draft: 0.226-0.744, the
    exact LSA zero crossings, which round to these);
  * "Thin plate" -> "Thin"; mode colour bar labelled omega_z D/U_inf (FELiCS
    works in D = 1, U = 1 units, so the values are unchanged).
The DMD point at h/D = 0.4 in (b) is kept as drafted; see the note in the
report (it is a non-oscillating mode, St = 0.014, not the shedding branch).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import math
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
from matplotlib.lines import Line2D

import jfs_style as js

sys.path.insert(0, P("/home/iman/publication/paper_figures"))
import make_fig4_stability_pod as d4                   # noqa: E402  data
js.apply()

LSA_C, DMD_C, DNS_C = d4.LSA_C, d4.DMD_C, d4.DNS_C
MS_SQ, MS_TRI, MS_DNS = 3.6, 4.4, 5.0
DASH = (3, 1.5)
f9 = d4.f9


def face(c, filled):
    return c if filled is True else ("none" if filled is None else "white")


def line(ax, xs, ys, c, m, ms, filled, dashed=False, z=3):
    kw = dict(dashes=DASH) if dashed else {}
    ax.plot(xs, ys, "-", color=c, lw=js.LW, marker=m, ms=ms,
            mfc=face(c, filled), mec=c, mew=0.7, zorder=z, **kw)


def point(ax, x, y, c, m, ms, filled, z=4):
    ax.plot([x], [y], ls="none", color=c, marker=m, ms=ms,
            mfc=face(c, filled), mec=c, mew=0.7, zorder=z)


def h_axis(ax):
    js.stable_band(ax, label=False)
    js.cyl_axis(ax, majors=(0, 0.2, 0.4, 0.6, 0.8, 1.0))
    ax.set_xticklabels(["Cyl.", "0", "0.2", "0.4", "0.6", "0.8", "1"])


def stable_word(ax, y):
    ax.text(0.5 * sum(js.BAND), y, "stable", ha="center", va="center",
            transform=ax.get_xaxis_transform(), zorder=6)


def fmt2(ax, axis="y"):
    getattr(ax, f"{axis}axis").set_major_formatter(plt.FuncFormatter(
        lambda v, _: "0" if abs(v) < 1e-9 else js.minus(round(v, 2), "{:.2f}")))


KEY = {
    "lsa_b": Line2D([], [], color=LSA_C, lw=js.LW, marker="s", ms=MS_SQ,
                    mfc="white", mew=0.7),
    "dmd_b": Line2D([], [], color=DMD_C, lw=js.LW, marker="^", ms=MS_TRI,
                    mfc="white", mew=0.7),
    "dns": Line2D([], [], color=DNS_C, lw=js.LW, marker="o", ms=MS_DNS,
                  mfc="white", mew=0.7),
    "lsa_m": Line2D([], [], color=LSA_C, lw=js.LW, marker="s", ms=MS_SQ,
                    dashes=DASH),
    "dmd_m": Line2D([], [], color=DMD_C, lw=js.LW, marker="^", ms=MS_TRI - 0.6,
                    dashes=DASH),
}


def hd_of(lab):
    return 0.0 if lab == "thin" else float(lab)


def panel_a(ax):
    modes = f9.read_leading_modes()
    ax.axvline(0.0, color="0.35", ls="--", lw=0.5, zorder=1)
    cases = []
    for case, lab in f9.PLATE_CASES:
        g, st = modes[case]
        h = hd_of(lab)
        ax.plot(g, st, "o", ms=js.MS, color=js.HD_CMAP(js.HD_NORM(h)),
                mec="black", mew=0.4, zorder=3)
        cases.append((h, "Thin" if lab == "thin" else lab))
    g, st = modes[f9.REFERENCE_CASE[0]]
    ax.plot(g, st, ls="none", marker=f9.REFERENCE_MARKER, ms=js.MS + 2,
            color="black", mec="black", mew=0.4, zorder=4)
    ax.annotate("Cyl.", (g, st), xytext=(-4, 3), textcoords="offset points",
                ha="right", va="bottom")
    ax.set_xlim(-0.055, 0.185)
    ax.set_ylim(0.1015, 0.152)
    ax.xaxis.set_major_locator(MultipleLocator(0.05))
    ax.xaxis.set_minor_locator(MultipleLocator(0.025))
    ax.yaxis.set_major_locator(MultipleLocator(0.01))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    fmt2(ax, "x")
    ax.grid(True, color="0.88", ls=":", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel(r"$\mathcal{R}(\lambda)$")
    ax.set_ylabel(r"$St$")
    return cases


def panel_b(ax):
    h_axis(ax)
    ax.axhline(0.0, color="0.35", ls="--", lw=0.5, zorder=1)
    line(ax, [p[0] for p in d4.plate], [p[1] for p in d4.plate], LSA_C, "s",
         MS_SQ, False)
    line(ax, [p[0] for p in d4.dmd], [p[1] for p in d4.dmd], DMD_C, "^",
         MS_TRI, False)
    point(ax, js.CYL_X, d4.cyl_lsa[1], LSA_C, "s", MS_SQ, False)
    point(ax, js.CYL_X, d4.cyl_dmd[0], DMD_C, "^", MS_TRI, False)
    ax.set_ylim(-0.125, 0.28)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    fmt2(ax)
    ax.set_ylabel(r"$\mathcal{R}(\lambda)$")
    stable_word(ax, 0.45)
    ax.legend([KEY["lsa_b"], KEY["dmd_b"]], ["LSA, base flow", "DMD, base flow"],
              loc="upper left", borderaxespad=0.2)


def panel_c(ax):
    h_axis(ax)
    for pts, c, m, ms in ((d4.plate, LSA_C, "s", MS_SQ),
                          (d4.dmd, DMD_C, "^", MS_TRI)):
        for _, xs, ys in d4.runs([(p[0], p[2] if p[1] > 0 else 0.0, p[1] > 0)
                                  for p in pts]):
            line(ax, xs, ys, c, m, ms, False)
    for _, xs, ys in d4.runs([(h, s, s > 0) for h, s in d4.DNS]):
        line(ax, xs, ys, DNS_C, "o", MS_DNS, False, z=3)
    for lo, hi in ((0.0, 0.25), (0.7, 1.01)):
        p = [q for q in d4.lsa_mean if lo <= q[0] <= hi]
        line(ax, [q[0] for q in p], [q[1] for q in p], LSA_C, "s", MS_SQ, True,
             dashed=True, z=4)
        p = [q for q in d4.dmd_mean if lo <= q[0] <= hi]
        line(ax, [q[0] for q in p], [q[1] for q in p], DMD_C, "^",
             MS_TRI - 0.6, True, dashed=True, z=4)
    point(ax, js.CYL_X, d4.cyl_lsa[2], LSA_C, "s", MS_SQ, False)
    point(ax, js.CYL_X, d4.cyl_dmd[1], DMD_C, "^", MS_TRI, False)
    point(ax, js.CYL_X, d4.DNS_CYL, DNS_C, "o", MS_DNS, False, z=3)
    point(ax, js.CYL_X, d4.cyl_lsa_mean, LSA_C, "s", MS_SQ, True)
    point(ax, js.CYL_X, d4.cyl_dmd_mean, DMD_C, "^", MS_TRI - 0.6, True)
    ax.set_ylim(-0.02, 0.29)
    ax.yaxis.set_major_locator(MultipleLocator(0.05))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    fmt2(ax)
    ax.set_ylabel(r"$St$")
    stable_word(ax, 0.30)
    ax.legend([KEY[k] for k in ("lsa_b", "lsa_m", "dmd_b", "dmd_m", "dns")],
              ["LSA, base", "LSA, mean", "DMD, base", "DMD, mean", "DNS"],
              ncol=2, loc="upper left", handlelength=1.5, handletextpad=0.25,
              columnspacing=0.5, borderaxespad=0.2)


def main():
    W = js.W2
    ML, MR, T = 0.40, 0.04, 0.16
    TOP_H, TOP_XL = 1.75, 0.36
    CB_A = 0.62                         # (a) colour bar + names
    G = 0.48
    tw = (W - ML - MR - CB_A - 2 * G) / 3
    PG, CAP = 0.10, 0.17
    pw = (W - ML - MR - 2 * PG) / 3
    ph = pw * d4.F11["PANEL_H"] / d4.F11["PANEL_W"]
    y_pod = T + TOP_H + TOP_XL + CAP
    y_cb = y_pod + ph + 0.10
    H = y_cb + 0.07 + 0.30
    fig = plt.figure(figsize=(W, H))

    def box(x, y, w, h):
        return [x / W, 1 - (y + h) / H, w / W, h / H]

    xa = ML
    xb = xa + tw + CB_A + G
    xc = xb + tw + G
    aa = fig.add_axes(box(xa, T, tw, TOP_H))
    cases = panel_a(aa)
    js.hd_colorbar(fig, box(xa + tw + 0.08, T + 0.12, 0.07, TOP_H - 0.12),
                   cases, marks=False)
    ab = fig.add_axes(box(xb, T, tw, TOP_H))
    panel_b(ab)
    ac = fig.add_axes(box(xc, T, tw, TOP_H))
    panel_c(ac)
    for i, ax in enumerate((aa, ab, ac)):
        js.letter(ax, f"({'abc'[i]})", dy=2)

    mods = [("thin", "Thin"), ("t0.3D", r"$h/D = 0.3$"),
            ("t0.775D", r"$h/D = 0.775$")]
    for i, (case, lab) in enumerate(mods):
        ax = fig.add_axes(box(ML + i * (pw + PG), y_pod, pw, ph))
        ax.imshow(np.asarray(d4.F11["crop_panel"](case)),
                  interpolation="lanczos", aspect="auto", rasterized=True)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(np.array(d4.F11["FRAME"]) / 255)
            sp.set_linewidth(0.5)
        js.letter(ax, f"({'def'[i]})  {lab}", dy=1.5)

    strip = d4.F11["legend_gradient"]()[::-1][None, :, :].astype(np.uint8)
    cw = 0.40 * (W - ML - MR)
    js.hbar(fig, box(ML + 0.5 * (W - ML - MR - cw), y_cb, cw, 0.07), None, 2,
            r"$\omega_z D/U_\infty\ (\times 10^{-4})$",
            ticks=[-2, -1, 0, 1, 2], image=strip)
    js.save(fig, "fig4_stability_pod")


if __name__ == "__main__":
    main()
