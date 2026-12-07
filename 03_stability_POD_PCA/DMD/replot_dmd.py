#!/usr/bin/env python3
"""
Fast replot of the all-cases DMD figures from the saved per-case spectra
(<tag>/data/DMD_growth.npy, DMD_freq.npy, DMD_amp.npy) — no raw OpenFOAM
re-read.  Regenerates:
    DMD_frequency_vs_growthrate_allcases.png/.pdf
    DMD_spectra_panels_allcases.png
Run dmd_all_cases.py first (it writes the .npy spectra); then this for quick
restyling.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_ROOT = P("/home/iman/POD_real_velocity")
TAGS = ["0.1D_base_flow", "0.2D_simplefoam", "0.3D_simpleFoam", "0.4D_simplefoam",
        "0.5D_simplefoam", "0.6D_simpleFoam", "0.7D", "0.775D_stability",
        "thin_stability"]
MARKERS = ["o", "s", "^", "v", "D", "P", "X", "*", "h"]
COLORS  = plt.cm.viridis(np.linspace(0, 0.92, len(TAGS)))


def nsnap_from_summary(tag):
    """Read Nsnap for a tag from the dominant-mode table in the summary file."""
    p = os.path.join(OUT_ROOT, "DMD_all_cases_summary.txt")
    if not os.path.isfile(p):
        return None
    for ln in open(p):
        m = re.match(rf"\s*{re.escape(tag)}\s+\w+\s+\d+\s+(\d+)\s", ln)
        if m:
            return int(m.group(1))
    return None


def most_unstable(growth, freq, amp, tol_abs=0.02, tol_rel=0.05):
    """Mode with the largest growth rate (most unstable / least stable) of a case.
    This is what gets filled in the figure so that any sigma>0 mode is obvious,
    regardless of how little DMD energy it carries.

    Growth rates often come in near-degenerate clusters where the true maximum is a
    zero-energy spurious mode (and its conjugate can sit off-plot in f).  Among all
    modes within `tol` of the max growth we therefore pick the highest-amplitude one,
    and return the +|f| representative so the filled marker stays in the upper half
    (on top of its open conjugate) and never gets clipped by the y-limits."""
    gmax = float(np.max(growth))
    tol = max(tol_abs, tol_rel * abs(gmax))
    cand = np.where(growth >= gmax - tol)[0]
    j = cand[int(np.argmax(amp[cand]))]
    return float(growth[j]), float(abs(freq[j]))


def load(tag):
    d = os.path.join(OUT_ROOT, tag, "data")
    g = np.load(os.path.join(d, "DMD_growth.npy"))
    f = np.load(os.path.join(d, "DMD_freq.npy"))
    a = np.load(os.path.join(d, "DMD_amp.npy"))
    return g, f, a


def main():
    data = []
    for tag in TAGS:
        g, f, a = load(tag)
        sd, fd = most_unstable(g, f, a)
        data.append(dict(tag=tag, g=g, f=f, a=a, r=len(g),
                         ns=nsnap_from_summary(tag), sd=sd, fd=fd))

    # ---- combined frequency vs growth-rate ----
    plt.figure(figsize=(10.5, 7.5))
    for k, D in enumerate(data):
        s = 25 + 170 * (D["a"] / D["a"].max())
        lbl = D["tag"].split("_")[0].rstrip("D")   # numeric t/D ratio (keeps 'thin')
        plt.scatter(D["g"], D["f"], s=s, marker=MARKERS[k], facecolors="none",
                    edgecolors=COLORS[k], linewidths=1.3, alpha=0.8, label=lbl)
    for k, D in enumerate(data):
        plt.scatter([D["sd"]], [D["fd"]], s=300, marker=MARKERS[k],
                    facecolors=COLORS[k], edgecolors="k", linewidths=1.6, zorder=6)
    plt.axvline(0, ls="--", color="k", lw=1.2); plt.axhline(0, color="0.6", lw=0.6)
    plt.xlim(-2.5, 1.0); plt.ylim(-3.5, 4.3)
    plt.xlabel(r"Growth rate  $\sigma=\mathrm{Re}(\omega)$  [1/s]  (unstable if $>0$)")
    plt.ylabel(r"Frequency  $f=\mathrm{Im}(\omega)/2\pi$  [Hz]")
    plt.title("DMD spectrum — Frequency vs Growth Rate (all cases)\n"
              "filled = most-unstable (largest-$\\sigma$) mode of each case  "
              "(filled marker right of dashed line ⇒ case is unstable)")
    leg = plt.legend(loc="upper right", fontsize=8, framealpha=0.9,
                     title="Flap thickness to cylinder\ndiameter ratio  $t/D$",
                     markerscale=0.65, handletextpad=0.8, labelspacing=0.35,
                     borderpad=1.0, handlelength=2.4, borderaxespad=0.6,
                     alignment="center")
    leg.get_title().set_fontsize(9)
    leg.get_title().set_fontweight("bold")
    for txt in leg.get_texts():
        txt.set_fontweight("bold")
    plt.grid(True, ls=":", alpha=0.5); plt.tight_layout()
    out = os.path.join(OUT_ROOT, "DMD_frequency_vs_growthrate_allcases.png")
    plt.savefig(out, dpi=220); plt.savefig(out.replace(".png", ".pdf")); plt.close()
    print("saved", out)

    # ---- per-case panels ----
    ncol = 3; nrow = int(np.ceil(len(data) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(15, 4.0 * nrow), squeeze=False)
    for k, D in enumerate(data):
        ax = axes[k // ncol][k % ncol]
        s = 20 + 180 * (D["a"] / D["a"].max())
        ax.scatter(D["g"], D["f"], s=s, marker=MARKERS[k], facecolors="none",
                   edgecolors=COLORS[k], linewidths=1.2, alpha=0.85)
        ax.scatter([D["sd"]], [D["fd"]], s=240, marker=MARKERS[k],
                   facecolors=COLORS[k], edgecolors="k", linewidths=1.5, zorder=6)
        ax.axvline(0, ls="--", color="k", lw=1.0)
        ax.set_title(f"{D['tag'].split('_')[0]}\n"
                     rf"most unstable: $\sigma$={D['sd']:+.3f}/s,  $f$={D['fd']:.2f} Hz",
                     fontsize=10)
        ax.set_xlabel(r"$\sigma$ [1/s]"); ax.set_ylabel(r"$f$ [Hz]")
        ax.grid(True, ls=":", alpha=0.5)
    for k in range(len(data), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    fig.suptitle("DMD spectra per case — frequency vs growth rate "
                 "(marker size ~ DMD amplitude)", fontsize=13, y=1.005)
    plt.tight_layout()
    out2 = os.path.join(OUT_ROOT, "DMD_spectra_panels_allcases.png")
    plt.savefig(out2, dpi=200, bbox_inches="tight"); plt.close()
    print("saved", out2)


if __name__ == "__main__":
    main()
