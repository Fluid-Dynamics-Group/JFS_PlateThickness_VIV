"""Shared style for the JFS figure set (reviewer feedback of 2026-10-27).

Every figure script imports this module, so the rules below cannot drift apart:

  * figures are drawn AT PRINT SIZE: 190 mm (7.48 in) two-column, 90 mm
    (3.54 in) one-column, text 8 pt serif (STIX), data lines 0.75-1.0 pt,
    axes 0.5 pt, markers 4-5 pt;
  * non-dimensional everything: x/D, y/D, tU/D, fD/U, omega_z D/U;
  * one vorticity range per figure type (VORT_RANGE);
  * one stable band, 0.23 <= h/D <= 0.74 from the LSA sign change, light grey,
    no edge lines, italic "stable" (stable_band);
  * the bare cylinder is a categorical "Cyl." tick left of h/D = 0 behind a
    dotted separator (cyl_tick);
  * h/D series coloured by a sequential map with a colourbar (HD_CMAP);
  * PDF output with only the field layers rasterised, 300 dpi (save).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

MM = 1 / 25.4
W2 = 190 * MM                   # two-column width, in
W1 = 90 * MM                    # one-column width, in
PT = 8.0

BAND = (0.23, 0.74)             # LSA sign change of the base-flow eigenvalue
BAND_GREY = "0.88"
VORT_CMAP = "RdBu_r"
# The reviewer proposed +/-10, read off the old panels -- but those were
# +/-10 1/s (= +/-1 in omega_z D/U for D = 0.1 m).  In omega_z D/U the
# saturated wakes have |omega| 99th percentile ~2.7, so +/-10 washes them
# out; +/-3 is the one range for both instantaneous and mean fields.
VORT_RANGE = {"wake": 3.0, "mean": 3.0, "mode": 1.0}
HD_CMAP = "viridis"
HD_NORM = Normalize(0.0, 1.0)
CYL_X = -0.14                   # abscissa of the categorical "Cyl." tick
SEP_X = -0.07                   # dotted separator between Cyl. and h/D = 0
CYL_COLOR = "#B2182B"
# #444 at 60 % alpha, flattened: alpha on overlapping streamline segments
# leaves seams where streamplot joins its trajectories.
STREAM = dict(color="#8F8F8F", linewidth=0.3, density=0.7, arrowstyle="-")
STREAM_ALPHA = 1.0

RC = {
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "STIX Two Text", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": PT,
    "axes.labelsize": PT, "axes.titlesize": PT,
    "xtick.labelsize": PT, "ytick.labelsize": PT, "legend.fontsize": PT,
    "legend.frameon": False, "legend.handlelength": 1.6,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0,
    "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "lines.linewidth": 0.9, "lines.markersize": 4.5,
    "lines.markeredgewidth": 0.6,
    "savefig.dpi": 300, "figure.dpi": 150,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": None,
}


def apply():
    """(Re)set the style -- call after importing an old builder, which sets
    its own rcParams on import."""
    plt.rcParams.update(RC)


apply()


def letter(ax, i, dx=-0.02, dy=0.01, inside=False):
    """(a), (b), ... upper-left, outside the axes unless inside=True."""
    s = f"({chr(ord('a') + i)})"
    if inside:
        return ax.text(0.015, 0.97, s, transform=ax.transAxes, ha="left",
                       va="top", fontsize=PT,
                       bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.8))
    return ax.text(dx, 1 + dy, s, transform=ax.transAxes, ha="right",
                   va="bottom", fontsize=PT)


def stable_band(ax, lo=BAND[0], hi=BAND[1], label=True, y=0.92,
                axis="x"):
    """The one stable band: light grey, no edges, italic 'stable'."""
    if axis == "x":
        ax.axvspan(lo, hi, color=BAND_GREY, lw=0, zorder=0)
        if label:
            ax.text(0.5 * (lo + hi), y, "stable", style="italic",
                    transform=ax.get_xaxis_transform(), ha="center",
                    va="top", fontsize=PT)
    else:
        ax.axhspan(lo, hi, color=BAND_GREY, lw=0, zorder=0)
        if label:
            ax.text(y, 0.5 * (lo + hi), "stable", style="italic",
                    transform=ax.get_yaxis_transform(), ha="center",
                    va="center", fontsize=PT)


def cyl_tick(ax, ticks=(0, 0.2, 0.4, 0.6, 0.8, 1.0), xmax=1.04):
    """Categorical 'Cyl.' tick left of h/D = 0, dotted separator."""
    ax.set_xlim(CYL_X - 0.07, xmax)
    ax.axvline(SEP_X, color="0.3", lw=0.5, ls=":", zorder=1)
    ax.set_xticks([CYL_X] + list(ticks))
    ax.set_xticklabels(["Cyl."] + [f"{t:g}" for t in ticks])
    ax.set_xlabel(r"$h/D$")


def vort_field(ax, x, y, w, kind="wake"):
    """omega_z D/U on a structured (x, y) grid; rasterised pcolormesh."""
    v = VORT_RANGE[kind]
    return ax.pcolormesh(x, y, w, cmap=VORT_CMAP, vmin=-v, vmax=v,
                         shading="auto", rasterized=True, linewidth=0)


def vort_colorbar(fig, mappable, rect, kind="wake", label=None):
    """One horizontal colourbar below the panels."""
    v = VORT_RANGE[kind]
    cax = fig.add_axes(rect)
    cb = fig.colorbar(mappable, cax=cax, orientation="horizontal",
                      ticks=[-v, -v / 2, 0, v / 2, v])
    cb.ax.xaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(lambda t, _: f"{t:g}".replace("-", "\u2212")))
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(length=2, width=0.5)
    cb.set_label(label or (r"$\omega_z D/U_\infty$" if kind != "mode"
                           else r"$\hat\omega_z/\max|\hat\omega_z|$"))
    return cb


def save(fig, name, png=True):
    """Vector PDF (fields rasterised at 300 dpi) + PNG for the Word copy."""
    kw = dict(dpi=300, bbox_inches="tight", pad_inches=0.02,
              facecolor="white")
    fig.savefig(f"{name}.pdf", **kw)
    if png:
        fig.savefig(f"{name}.png", **kw)
    w, h = fig.get_size_inches()
    print(f"saved {name}.pdf  ({w / MM:.0f} x {h / MM:.0f} mm canvas)")
