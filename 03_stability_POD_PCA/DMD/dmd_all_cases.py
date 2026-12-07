#!/usr/bin/env python3
"""
DMD of the real OpenFOAM velocity field — ALL thickness cases
=============================================================
Extends dmd_compare.py (which covered only 0.1D / 0.2D / 0.3D / 0.775D) to the
full set of nine cases present under /home/iman/POD_real_velocity.

For each case the fluctuation matrix  B = U(x,t) - <U(x)>  (u,v stacked) is
built and standard (exact) DMD is performed:

        omega = ln(lambda)/dt
        growth rate  sigma = Re(omega)        [1/s]   (>0 -> unstable)
        frequency    f     = Im(omega)/(2*pi) [Hz]
        amplitude    |b|   (projection of first snapshot onto DMD modes)

Two data sources (chosen automatically per case):
  * source="raw"  : read the raw OpenFOAM time directories (same time window /
                    sub-sampling as the saved POD, so DMD and POD are consistent).
  * source="pod"  : the raw time series is no longer on disk (0.2D_simplefoam,
                    0.775D_stability live on an unmounted/cleared drive), so the
                    fluctuation field is reconstructed from the 10 saved POD
                    spatial modes  B = Phi @ a  (POD-subspace DMD).  These two
                    cases are (near-)saturated limit cycles, so 10 modes carry
                    ~99-100 % of the energy.

Outputs (under OUT_ROOT):
  DMD_frequency_vs_growthrate_allcases.png/.pdf   one freq-vs-growth diagram, 9 cases
  DMD_spectra_panels_allcases.png                 3x3 grid, one DMD spectrum per case
  DMD_all_cases_summary.txt                        dominant-mode table + top-15 modes/case
  <tag>/data/DMD_growth.npy, DMD_freq.npy, DMD_amp.npy   full spectrum per case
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
MAX_VALID_T  = 1000.0
MODES_WANTED = 15          # always expose up to this many leading DMD modes

# ordered by flap/plate thickness; thin last
CASES = [
    dict(tag="0.1D_base_flow",  source="raw",
         path=P("/media/iman/data/stability_analysis/simpleFoam_base_flow_0.1D"),
         use_times_file=True),
    dict(tag="0.2D_simplefoam", source="pod", dt=0.025),
    dict(tag="0.3D_simpleFoam", source="raw",
         path=P("/media/iman/data/stability_analysis/0.3D_simpleFoam")),
    dict(tag="0.4D_simplefoam", source="raw",
         path=P("/media/iman/data/stability_analysis/0.4D_simplefoam")),
    dict(tag="0.5D_simplefoam", source="raw",
         path=P("/media/iman/Expansion/ubuntu_system/0.5D_simplefoam")),
    dict(tag="0.6D_simpleFoam", source="raw",
         path=P("/media/iman/Expansion/ubuntu_system/0.6D_simpleFoam")),
    dict(tag="0.7D",            source="raw",
         path=P("/media/iman/Expansion/ubuntu_system/0.7D")),
    dict(tag="0.775D_stability", source="pod", dt=0.06),
    dict(tag="thin_stability",  source="raw",
         path=P("/home/iman/thin_stability")),
]

MARKERS = ["o", "s", "^", "v", "D", "P", "X", "*", "h"]
COLORS  = plt.cm.viridis(np.linspace(0, 0.92, len(CASES)))


# --------------------------------------------------------------------------- #
#  data loading
# --------------------------------------------------------------------------- #
def _has_U(case, tn):
    d = os.path.join(case, tn)
    return os.path.isfile(os.path.join(d, "U")) or os.path.isfile(os.path.join(d, "U.gz"))


def select_times(cfg):
    case = cfg["path"]
    if cfg.get("use_times_file") and os.path.isfile(os.path.join(case, "times.txt")):
        names = [ln.strip() for ln in open(os.path.join(case, "times.txt")) if ln.strip()]
        times = [(float(n), n) for n in names
                 if 0.0 < float(n) <= MAX_VALID_T and _has_U(case, n)]
    else:
        times = []
        for d in glob.glob(os.path.join(case, "*")):
            b = os.path.basename(d)
            if not os.path.isdir(d):
                continue
            try:
                tv = float(b)
            except ValueError:
                continue
            if 0.0 < tv <= MAX_VALID_T and _has_U(case, b):
                times.append((tv, b))
    times.sort(key=lambda p: p[0])
    if len(times) > TARGET_SNAPS:
        stride = int(np.ceil(len(times) / TARGET_SNAPS))
        times = times[::stride]
    tvals  = np.array([p[0] for p in times])
    tnames = [p[1] for p in times]
    eff_dt = float(np.median(np.diff(tvals))) if len(tvals) > 1 else 0.0
    return tnames, tvals, eff_dt


def load_raw(cfg):
    case = cfg["path"]
    times, tvals, dt = select_times(cfg)
    x, y, z = fluidfoam.readmesh(case)
    n = x.size
    B = np.empty((2 * n, len(times)))
    for i, t in enumerate(times):
        U = fluidfoam.readvector(case, time_name=t, name="U")
        B[:n, i] = U[0]; B[n:, i] = U[1]
    B -= B.mean(axis=1, keepdims=True)
    return B, dt, len(times)


def load_pod(cfg):
    """Reconstruct fluctuation field from saved POD modes: B = Phi @ a."""
    d   = os.path.join(OUT_ROOT, cfg["tag"], "data")
    Phi = np.load(os.path.join(d, "POD_modes.npy"))        # (2n, k)
    a   = np.load(os.path.join(d, "POD_time_coeffs.npy"))  # (k, Nsnap)
    B   = Phi @ a                                           # already mean-removed
    return B, cfg["dt"], a.shape[1]


# --------------------------------------------------------------------------- #
#  DMD
# --------------------------------------------------------------------------- #
def dmd(B, dt, rank_min=2):
    """Exact DMD. Returns growth[1/s], freq[Hz], amplitude |b|, rank."""
    X, Y = B[:, :-1], B[:, 1:]
    U, S, Vh = np.linalg.svd(X, full_matrices=False)
    cume = np.cumsum(S**2) / np.sum(S**2)
    r = int(np.searchsorted(cume, ENERGY_KEEP) + 1)
    r_avail = int(np.sum(S / S[0] > SV_FLOOR))
    r = min(max(r, rank_min), r_avail)
    Ur, Sr, Vr = U[:, :r], S[:r], Vh[:r].conj().T
    Atilde = Ur.conj().T @ Y @ Vr @ np.diag(1.0 / Sr)
    lam, W = np.linalg.eig(Atilde)
    Phi = Y @ Vr @ np.diag(1.0 / Sr) @ W
    b = np.linalg.lstsq(Phi, X[:, 0], rcond=None)[0]
    omega = np.log(lam.astype(complex)) / dt
    return omega.real, omega.imag / (2.0 * np.pi), np.abs(b), r


def energy_growth_slope(B, dt):
    e = np.linalg.norm(B, axis=0)
    tt = np.arange(B.shape[1]) * dt
    return float(np.polyfit(tt, np.log(e), 1)[0])


def leading_modes(growth, freq, amp, nmax=MODES_WANTED):
    """Return indices of the nmax highest-amplitude modes, amplitude-sorted."""
    order = np.argsort(amp)[::-1]
    return order[:nmax]


def dominant_shedding(growth, freq, amp):
    """Energy-dominant oscillatory mode = highest-AMPLITUDE positive-frequency
    DMD mode.  (Amplitude, not max-growth: in the transient windows the
    max-growth rule latches onto spurious low-amplitude high-/low-frequency
    modes; the highest-amplitude oscillatory mode is the physically dominant
    coherent structure.)"""
    osc = freq > 1e-6
    if not np.any(osc):
        j = int(np.argmax(amp))
        return float(growth[j]), float(abs(freq[j]))
    idx = np.where(osc)[0]
    j = idx[int(np.argmax(amp[osc]))]
    return float(growth[j]), float(freq[j])


# --------------------------------------------------------------------------- #
#  main
# --------------------------------------------------------------------------- #
def main():
    results = []
    for cfg in CASES:
        print(f"--- {cfg['tag']}  (source={cfg['source']}) ---", flush=True)
        # retain enough modes to always expose up to MODES_WANTED leading ones
        if cfg["source"] == "raw":
            B, dt, ns = load_raw(cfg)
        else:
            B, dt, ns = load_pod(cfg)
        # force rank high enough to give up to MODES_WANTED modes when available
        # (capped internally by SV_FLOOR, so genuinely rank-2 cases stay rank 2)
        growth, freq, amp, r = dmd(B, dt, rank_min=min(MODES_WANTED, B.shape[1] - 1))
        slope = energy_growth_slope(B, dt)
        sig_dom, f_dom = dominant_shedding(growth, freq, amp)
        lead = leading_modes(growth, freq, amp)
        results.append(dict(cfg=cfg, growth=growth, freq=freq, amp=amp, r=r, ns=ns,
                            dt=dt, sig_dom=sig_dom, f_dom=f_dom, slope=slope, lead=lead))
        # save spectra
        dd = os.path.join(OUT_ROOT, cfg["tag"], "data")
        os.makedirs(dd, exist_ok=True)
        np.save(os.path.join(dd, "DMD_growth.npy"), growth)
        np.save(os.path.join(dd, "DMD_freq.npy"), freq)
        np.save(os.path.join(dd, "DMD_amp.npy"), amp)
        print(f"    rank={r}  N={ns}  dt={dt:.4g}  dominant: "
              f"sigma={sig_dom:+.4f} 1/s  f={f_dom:.4f} Hz  (E-slope {slope:+.4f}/s)",
              flush=True)

    # ---------- combined frequency vs growth-rate plot ----------
    plt.figure(figsize=(10.5, 7.5))
    for k, R in enumerate(results):
        cfg = R["cfg"]
        a = R["amp"]; sizes = 25 + 170 * (a / a.max())
        plt.scatter(R["growth"], R["freq"], s=sizes, marker=MARKERS[k],
                    facecolors="none", edgecolors=COLORS[k], linewidths=1.3,
                    alpha=0.8, label=f"{cfg['tag']} (rank {R['r']}, N={R['ns']})")
    for k, R in enumerate(results):
        plt.scatter([R["sig_dom"]], [R["f_dom"]], s=300, marker=MARKERS[k],
                    facecolors=COLORS[k], edgecolors="k", linewidths=1.6, zorder=6)
    plt.axvline(0, ls="--", color="k", lw=1.2)
    plt.axhline(0, color="0.6", lw=0.6)
    plt.xlim(-2.5, 1.0); plt.ylim(-3.5, 3.5)
    plt.xlabel(r"Growth rate  $\sigma=\mathrm{Re}(\omega)$  [1/s]  (unstable if $>0$)")
    plt.ylabel(r"Frequency  $f=\mathrm{Im}(\omega)/2\pi$  [Hz]")
    plt.title("DMD spectrum — Frequency vs Growth Rate (all cases)\n"
              "filled = dominant unstable (shedding) mode of each case")
    plt.legend(loc="lower left", fontsize=8, framealpha=0.9, ncol=1)
    plt.grid(True, ls=":", alpha=0.5)
    plt.tight_layout()
    out = os.path.join(OUT_ROOT, "DMD_frequency_vs_growthrate_allcases.png")
    plt.savefig(out, dpi=220); plt.savefig(out.replace(".png", ".pdf"))
    plt.close()
    print("saved", out)

    # ---------- per-case spectra panels ----------
    ncol = 3
    nrow = int(np.ceil(len(results) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(15, 4.0 * nrow), squeeze=False)
    for k, R in enumerate(results):
        ax = axes[k // ncol][k % ncol]
        cfg = R["cfg"]; a = R["amp"]
        sizes = 20 + 180 * (a / a.max())
        ax.scatter(R["growth"], R["freq"], s=sizes, marker=MARKERS[k],
                   facecolors="none", edgecolors=COLORS[k], linewidths=1.2, alpha=0.85)
        ax.scatter([R["sig_dom"]], [R["f_dom"]], s=240, marker=MARKERS[k],
                   facecolors=COLORS[k], edgecolors="k", linewidths=1.5, zorder=6)
        ax.axvline(0, ls="--", color="k", lw=1.0)
        ax.set_title(f"{cfg['tag']}  (rank {R['r']}, N={R['ns']})\n"
                     rf"$\sigma_{{max}}$={R['sig_dom']:+.3f}/s,  $f$={R['f_dom']:.2f} Hz",
                     fontsize=10)
        ax.set_xlabel(r"$\sigma$ [1/s]"); ax.set_ylabel(r"$f$ [Hz]")
        ax.grid(True, ls=":", alpha=0.5)
    for k in range(len(results), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    fig.suptitle("DMD spectra per case — frequency vs growth rate "
                 "(marker size ~ DMD amplitude)", fontsize=13, y=1.005)
    plt.tight_layout()
    out2 = os.path.join(OUT_ROOT, "DMD_spectra_panels_allcases.png")
    plt.savefig(out2, dpi=200, bbox_inches="tight"); plt.close()
    print("saved", out2)

    # ---------- text summary ----------
    with open(os.path.join(OUT_ROOT, "DMD_all_cases_summary.txt"), "w") as f:
        f.write("DMD analysis — all cases\n")
        f.write("=" * 78 + "\n\n")
        f.write("Dominant (highest-amplitude oscillatory) DMD mode per case\n")
        f.write("-" * 78 + "\n")
        f.write(f"{'case':20s}{'src':>5}{'rank':>6}{'Nsnap':>7}{'dt[s]':>8}"
                f"{'sigma[1/s]':>12}{'f[Hz]':>9}{'E-slope':>10}\n")
        for R in results:
            cfg = R["cfg"]
            f.write(f"{cfg['tag']:20s}{cfg['source']:>5}{R['r']:6d}{R['ns']:7d}"
                    f"{R['dt']:8.4g}{R['sig_dom']:12.4f}{R['f_dom']:9.4f}"
                    f"{R['slope']:10.4f}\n")
        f.write("\nsigma>0 => globally unstable in the analysis window.\n")
        f.write("E-slope = independent d/dt ln||u'|| growth-rate check [1/s].\n")
        f.write("src=pod: raw series unavailable; reconstructed from 10 saved POD modes.\n\n")

        f.write("=" * 78 + "\n")
        f.write("Leading DMD modes per case (amplitude-ranked, up to 15)\n")
        f.write("=" * 78 + "\n")
        for R in results:
            cfg = R["cfg"]
            a = R["amp"]; etot = np.sum(a**2); amax = a.max()
            f.write(f"\n### {cfg['tag']}  (source={cfg['source']}, rank={R['r']}, "
                    f"N={R['ns']}, dt={R['dt']:.4g}s)\n")
            f.write(f"{'#':>3}{'amp(rel)':>11}{'energy[%]':>11}"
                    f"{'sigma[1/s]':>12}{'f[Hz]':>10}{'period[s]':>11}\n")
            for rank, j in enumerate(R["lead"], 1):
                fr = R["freq"][j]; per = (1.0 / abs(fr)) if abs(fr) > 1e-9 else np.inf
                f.write(f"{rank:3d}{a[j]/amax:11.4f}{100*a[j]**2/etot:11.4f}"
                        f"{R['growth'][j]:12.4f}{fr:10.4f}"
                        f"{(per if np.isfinite(per) else 0):11.4f}\n")
    print("summary written:", os.path.join(OUT_ROOT, "DMD_all_cases_summary.txt"))


if __name__ == "__main__":
    main()
