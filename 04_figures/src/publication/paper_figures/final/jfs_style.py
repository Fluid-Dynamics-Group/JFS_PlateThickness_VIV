"""Shared print-size style for the revised first-draft figures (JFS).

  * width 190 mm (two-column); height <= 1.15 x width;
  * STIX serif 8 pt everywhere; data lines 0.75-1.0 pt, axes 0.5 pt,
    markers 4-5 pt;
  * non-dimensional axes: x/D, y/D, tU_inf/D, fD/U_inf, omega_z D/U_inf
    with D = 0.1 m, U_inf = 1 m/s;
  * one stable band, 0.23 <= h/D <= 0.74, same shade in every figure;
  * bare cylinder as a categorical "Cyl." tick left of h/D = 0, dotted
    separator, same marker and colour as the plate series;
  * PDF with only the field layers rasterised (dpi = 300) + a 600 dpi PNG.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MM = 1 / 25.4
W2 = 190 * MM
HMAX = 1.15 * W2
PT = 8.0
LW = 0.9                         # data lines
MS = 4.5                         # markers
D, U = 0.1, 1.0                  # m, m/s

BAND = (0.23, 0.74)
SHADE = (240 / 255, 239 / 255, 233 / 255)     # the drafts' stable shade
CYL_X, SEP_X = -0.14, -0.07

RC = {
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": PT, "axes.labelsize": PT, "axes.titlesize": PT,
    "xtick.labelsize": PT, "ytick.labelsize": PT, "legend.fontsize": PT,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0,
    "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
    "xtick.major.pad": 2.5, "ytick.major.pad": 2.5,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "axes.labelpad": 2.0,
    "lines.linewidth": LW, "lines.markersize": MS,
    "lines.markeredgewidth": 0.5,
    "legend.frameon": False, "legend.handlelength": 1.8,
    "legend.borderaxespad": 0.3, "legend.labelspacing": 0.25,
    "legend.handletextpad": 0.4, "legend.columnspacing": 0.8,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": None, "figure.dpi": 150,
    "axes.unicode_minus": True,
}


def apply():
    plt.rcParams.update(RC)


apply()


def minus(v, fmt="{:g}"):
    return fmt.format(v).replace("-", "−")


def letter(ax, s, dx=0.0, dy=3.0, **kw):
    """Panel letter + optional title, left-aligned just above the frame."""
    return ax.annotate(s, (0, 1), xycoords="axes fraction",
                       xytext=(dx, dy), textcoords="offset points",
                       ha="left", va="bottom", fontsize=PT, **kw)


def stable_band(ax, label=True, y=0.92, italic=False):
    ax.axvspan(*BAND, color=SHADE, lw=0, zorder=0)
    if label:
        ax.text(0.5 * sum(BAND), y, "stable", ha="center", va="top",
                style="italic" if italic else "normal",
                transform=ax.get_xaxis_transform(), zorder=6)


def cyl_axis(ax, majors=(0, 0.2, 0.4, 0.6, 0.8, 1.0), minors=True,
             xmax=1.05, fmt="{:g}"):
    """Categorical 'Cyl.' tick left of h/D = 0 behind a dotted separator."""
    ax.set_xlim(CYL_X - 0.07, xmax)
    ax.axvline(SEP_X, color="0.3", lw=0.5, ls=(0, (1, 1.5)), zorder=1)
    ax.set_xticks([CYL_X] + list(majors))
    ax.set_xticklabels(["Cyl."] + [fmt.format(t) for t in majors])
    if minors:
        ax.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9], minor=True)
    ax.set_xlabel(r"$h/D$")


def hbar(fig, rect, cmap, vmax, label, ticks=None, fmt="{:g}", image=None):
    """Horizontal colour bar below the panels (as Fig. 3 of the draft)."""
    cax = fig.add_axes(rect)
    if image is None:
        image = np.linspace(-1, 1, 512)[None, :]
        cax.imshow(image, aspect="auto", cmap=cmap, extent=[-vmax, vmax, 0, 1],
                   rasterized=True)
    else:
        cax.imshow(image, aspect="auto", extent=[-vmax, vmax, 0, 1],
                   interpolation="bilinear", rasterized=True)
    cax.set_yticks([])
    ticks = ticks if ticks is not None else [-vmax, -vmax / 2, 0, vmax / 2, vmax]
    cax.set_xticks(ticks)
    cax.set_xticklabels([minus(t, fmt) for t in ticks])
    cax.tick_params(axis="x", direction="out", top=False, length=2.5,
                    width=0.5, pad=1.5)
    for sp in cax.spines.values():
        sp.set_linewidth(0.5)
    cax.set_xlabel(label, labelpad=1.5)
    return cax


def save(fig, name):
    """PDF (vector, rasterised field layers at 300 dpi) + 600 dpi PNG."""
    w, h = fig.get_size_inches()
    assert h <= HMAX + 1e-6, f"{name}: {h / MM:.0f} mm tall > {HMAX / MM:.0f} mm"
    out = os.path.join(HERE, name)
    fig.savefig(out + ".pdf", dpi=300, facecolor="white")
    fig.savefig(out + ".png", dpi=600, facecolor="white")
    print(f"saved {out}.pdf/.png  {w / MM:.0f} x {h / MM:.0f} mm "
          f"(h/w = {h / w:.2f})")


def body(ax, hD, L=4.0, lw=0.5, fc="white", z=4):
    """Cylinder (D = 1) + rear plate of thickness hD to x/D = L, one outline."""
    from matplotlib.patches import Circle, Rectangle
    ax.add_patch(Circle((0, 0), 0.5, fc=fc, ec="none", zorder=z))
    if not hD:
        th = np.linspace(0, 2 * np.pi, 200)
        ax.plot(0.5 * np.cos(th), 0.5 * np.sin(th), color="black", lw=lw,
                zorder=z + 1)
        return
    ax.add_patch(Rectangle((0, -hD / 2), L, hD, fc=fc, ec="none", zorder=z))
    a = np.arcsin(min(hD, 1.0) / 2 / 0.5)
    th = np.linspace(a, 2 * np.pi - a, 200)
    xs = np.r_[L, 0.5 * np.cos(th), L, L]
    ys = np.r_[hD / 2, 0.5 * np.sin(th), -hD / 2, hD / 2]
    xs[0] = L
    ax.plot(np.r_[L, 0.5 * np.cos(a), 0.5 * np.cos(th)[1:-1],
                  0.5 * np.cos(a), L, L],
            np.r_[hD / 2, hD / 2, 0.5 * np.sin(th)[1:-1], -hD / 2, -hD / 2,
                  hD / 2], color="black", lw=lw, zorder=z + 1,
            solid_joinstyle="miter")


from matplotlib.colors import Normalize  # noqa: E402
HD_CMAP = plt.get_cmap("rainbow")
HD_NORM = Normalize(0.0, 1.0)


def hd_colorbar(fig, rect, cases, marks=True):
    """Vertical rainbow bar; a black line and the case name, in its colour,
    for every h/D drawn.  Names are spread where they would collide and tied
    to their line by a short leader."""
    cax = fig.add_axes(rect)
    cax.imshow(np.linspace(0, 1, 256)[:, None], aspect="auto", origin="lower",
               cmap=HD_CMAP, extent=[0, 1, 0, 1], rasterized=True)
    cax.set_xlim(0, 1)
    cax.set_ylim(0, 1)
    cax.set_xticks([])
    cax.set_yticks([])
    for sp in cax.spines.values():
        sp.set_linewidth(0.5)
    vals = [h for h, _ in cases]
    if marks:
        for h in vals:
            cax.plot([0, 1], [HD_NORM(h)] * 2, color="black", lw=0.8)
    # label positions: spread to a minimum spacing (axes fraction)
    hgt = rect[3] * fig.get_size_inches()[1]
    gap = (PT + 1.0) / 72.0 / hgt
    y = np.array([HD_NORM(h) for h in vals], float)
    pos = y.copy()
    for _ in range(200):
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < gap:
                m = 0.5 * (pos[i] + pos[i - 1])
                pos[i - 1], pos[i] = m - gap / 2, m + gap / 2
        pos = np.clip(pos, gap / 2 - 0.02, 1.02 - gap / 2)
    for (h, name), yy, py in zip(cases, y, pos):
        c = HD_CMAP(HD_NORM(h))
        cax.plot([1.0, 1.6, 2.2], [yy, yy, py], color="0.4", lw=0.4,
                 clip_on=False, transform=cax.transAxes)
        cax.text(2.4, py, name, color=c, va="center", ha="left",
                 transform=cax.transAxes, clip_on=False)
    cax.set_title(r"$h/D$", fontsize=PT, pad=3, loc="left")
    return cax
