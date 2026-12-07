#!/usr/bin/env python3
"""
DMD growth-rate vs frequency comparison of the three cases
==========================================================
For each case the real OpenFOAM velocity snapshots are read, the ensemble
mean removed, and standard (exact) DMD is performed on the fluctuation
matrix.  Each discrete DMD eigenvalue lambda is mapped to continuous time

        omega = ln(lambda) / dt
        growth rate  sigma = Re(omega)        [1/s]   (>0 -> unstable)
        frequency    f     = Im(omega)/(2*pi) [Hz]

All DMD modes of the three cases are plotted on one  Frequency vs Growth-Rate
diagram (one marker per case).  The MOST UNSTABLE mode of every case
(max growth rate) is highlighted with a large marker and annotated sigma_max.

Truncation: the SVD rank is chosen per case to retain ENERGY_KEEP of the
fluctuation energy (so only physically meaningful modes enter DMD; the
saturated limit-cycle cases are essentially rank 2, the transient 0.775D
case is much richer).
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

import os, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import fluidfoam

OUT_ROOT     = P("/home/iman/POD_real_velocity")
ENERGY_KEEP  = 0.9999      # SVD energy fraction retained before DMD
SV_FLOOR     = 1e-8        # ignore singular values below this (relative)
TARGET_SNAPS = 250

CASES = [
    dict(tag="0.2D_simplefoam",
         path=P("/media/iman/Expansion2/ubuntu_system/0.2D_simplefoam"),
         dt=0.025, use_times_file=True,
         marker="s", color="tab:red"),
    dict(tag="0.1D_base_flow",
         path=P("/media/iman/data/stability_analysis/simpleFoam_base_flow_0.1D"),
         dt=0.025, use_times_file=True,
         marker="o", color="tab:blue"),
    dict(tag="0.3D_simpleFoam",
         path=P("/media/iman/data/stability_analysis/0.3D_simpleFoam"),
         dt=0.025, use_times_file=False,
         marker="^", color="tab:purple"),
    dict(tag="0.775D_stability",
         path=P("/media/iman/Expansion2/ubuntu_system/0.775D_stability"),
         dt=0.005, use_times_file=False,
         marker="D", color="tab:green"),
]


def select_times(cfg):
    case = cfg["path"]
    if cfg["use_times_file"] and os.path.isfile(os.path.join(case, "times.txt")):
        times = [ln.strip() for ln in open(os.path.join(case, "times.txt")) if ln.strip()]
    else:
        times = [os.path.basename(d) for d in glob.glob(os.path.join(case, "*"))
                 if os.path.isdir(d) and os.path.basename(d).replace('.', '', 1).isdigit()]
        times.sort(key=float)
    times = [t for t in times if float(t) > 0 and os.path.isdir(os.path.join(case, t))]
    eff_dt = cfg["dt"]
    if len(times) > TARGET_SNAPS:
        stride = int(np.ceil(len(times) / TARGET_SNAPS))
        times, eff_dt = times[::stride], cfg["dt"] * stride
    return times, eff_dt


def load_fluctuations(cfg):
    case = cfg["path"]
    times, dt = select_times(cfg)
    x, y, z = fluidfoam.readmesh(case)
    n = x.size
    B = np.empty((2 * n, len(times)))
    for i, t in enumerate(times):
        U = fluidfoam.readvector(case, time_name=t, name="U")
        B[:n, i] = U[0]; B[n:, i] = U[1]
    B -= B.mean(axis=1, keepdims=True)
    return B, dt, len(times)


def energy_growth_slope(B, dt):
    """Rank-independent global growth rate = d/dt ln||u'(t)||  [1/s]."""
    e = np.linalg.norm(B, axis=0)
    tt = np.arange(B.shape[1]) * dt
    return float(np.polyfit(tt, np.log(e), 1)[0])


def dmd_dominant(B, dt):
    """Dominant vortex-shedding DMD mode, selected uniformly for all cases as
    the MOST UNSTABLE (largest growth rate) oscillatory (positive-frequency)
    mode of the full energy-truncated DMD spectrum.  Returns (sigma[1/s],
    f[Hz]).

    For the saturated limit-cycle cases (rank 2) this is identical to picking
    the single shedding pair; for the full-transient cases (0.3D, 0.775D) it
    correctly isolates the ~1.4 Hz shedding mode instead of the slow, highly
    energetic mean-field drift that a fixed rank-2 truncation would return."""
    growth, freq, amp, r = dmd(B, dt)
    osc = freq > 1e-6                              # +frequency members only
    g, f = growth[osc], freq[osc]
    j = int(np.argmax(g))                          # most unstable oscillatory
    return float(g[j]), float(f[j])


def dmd(B, dt):
    """Exact DMD. Returns (growth[1/s], freq[Hz], amplitude, rank)."""
    X, Y = B[:, :-1], B[:, 1:]
    U, S, Vh = np.linalg.svd(X, full_matrices=False)
    # rank by retained energy, ignoring near-zero singular values
    cume = np.cumsum(S**2) / np.sum(S**2)
    r = int(np.searchsorted(cume, ENERGY_KEEP) + 1)
    r = min(r, int(np.sum(S / S[0] > SV_FLOOR)))
    r = max(r, 2)
    Ur, Sr, Vr = U[:, :r], S[:r], Vh[:r].conj().T
    Atilde = Ur.conj().T @ Y @ Vr @ np.diag(1.0 / Sr)
    lam, W = np.linalg.eig(Atilde)
    Phi = Y @ Vr @ np.diag(1.0 / Sr) @ W          # exact DMD modes
    b = np.linalg.lstsq(Phi, X[:, 0], rcond=None)[0]
    omega = np.log(lam.astype(complex)) / dt
    growth = omega.real
    freq = omega.imag / (2.0 * np.pi)
    return growth, freq, np.abs(b), r


def main():
    plt.figure(figsize=(9.5, 7))
    summary = []
    for cfg in CASES:
        print(f"--- {cfg['tag']} ---")
        B, dt, ns = load_fluctuations(cfg)
        slope = energy_growth_slope(B, dt)
        growth, freq, amp, r = dmd(B, dt)            # full spectrum (cloud)
        sig_dom, f_dom = dmd_dominant(B, dt)         # dominant shedding mode
        summary.append((cfg, growth, freq, amp, r, ns, sig_dom, f_dom, slope))
        sizes = 25 + 160 * (amp / amp.max())
        plt.scatter(growth, freq, s=sizes, marker=cfg["marker"],
                    facecolors="none", edgecolors=cfg["color"], linewidths=1.3,
                    alpha=0.85, label=f"{cfg['tag']}  (rank {r}, N={ns})")
        print(f"    rank={r}  dominant shedding mode: sigma={sig_dom:+.4f} 1/s, "
              f"f={f_dom:.4f} Hz  (energy-slope check {slope:+.4f}/s)")

    # highlight the dominant unstable mode of each case (filled marker)
    box_lines = []
    for cfg, growth, freq, amp, r, ns, sig_dom, f_dom, slope in summary:
        plt.scatter([sig_dom], [f_dom], s=340, marker=cfg["marker"],
                    facecolors=cfg["color"], edgecolors="k", linewidths=1.7,
                    zorder=6)
        box_lines.append((cfg, sig_dom, f_dom))

    # color-coded summary box (avoids overlapping inline labels)
    ax = plt.gca()
    ax.text(0.985, 0.97, "Dominant unstable mode", transform=ax.transAxes,
            ha="right", va="top", fontsize=10, fontweight="bold")
    for i, (cfg, sig_dom, f_dom) in enumerate(box_lines):
        ax.text(0.985, 0.92 - 0.055 * i,
                rf"{cfg['tag']}:  $\sigma_{{max}}$={sig_dom:.3f} 1/s,  $f$={f_dom:.2f} Hz",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=9.5, fontweight="bold", color=cfg["color"])

    plt.axvline(0, ls="--", color="k", lw=1.2)
    plt.axhline(0, color="0.6", lw=0.6)
    plt.xlim(-2.0, 0.85)
    plt.ylim(-3.5, 3.5)
    plt.xlabel("Growth rate  $\\sigma = \\mathrm{Re}(\\omega)$  [1/s]   (unstable if $>0$)")
    plt.ylabel("Frequency  $f = \\mathrm{Im}(\\omega)/2\\pi$  [Hz]")
    plt.title("DMD spectrum — Frequency vs Growth Rate\n(filled = dominant unstable mode of each case)")
    plt.legend(loc="lower left", fontsize=9, framealpha=0.9)
    plt.grid(True, ls=":", alpha=0.5)
    plt.tight_layout()
    out = os.path.join(OUT_ROOT, "DMD_frequency_vs_growthrate.png")
    plt.savefig(out, dpi=220)
    plt.savefig(out.replace(".png", ".pdf"))
    print("saved", out)

    with open(os.path.join(OUT_ROOT, "DMD_most_unstable_summary.txt"), "w") as f:
        f.write("Dominant unstable DMD mode per case\n")
        f.write("=" * 74 + "\n")
        f.write(f"{'case':20s}{'rank':>5}{'Nsnap':>7}{'sigma[1/s]':>12}"
                f"{'f[Hz]':>9}{'E-slope[1/s]':>14}\n")
        for cfg, growth, freq, amp, r, ns, sig_dom, f_dom, slope in summary:
            f.write(f"{cfg['tag']:20s}{r:5d}{ns:7d}{sig_dom:12.4f}"
                    f"{f_dom:9.4f}{slope:14.4f}\n")
        f.write("\nsigma = Re(omega) growth rate (>0 unstable); f = Im(omega)/2pi.\n")
        f.write("E-slope = independent d/dt ln||u'|| growth-rate check.\n")
        f.write("Dominant mode = most-unstable oscillatory (f>0) mode of the full DMD\n")
        f.write("spectrum (uniform rule for all cases); all four shed at ~1.4 Hz.\n")
        f.write("NOTE: growth rate depends on the analysis time window. 0.1D's window\n")
        f.write("captures strong linear growth (~20x); 0.2D/0.775D sit near saturation;\n")
        f.write("0.3D spans the full t=0-10 transient and is net-decaying in this window.\n")
    print("summary written")


if __name__ == "__main__":
    main()
