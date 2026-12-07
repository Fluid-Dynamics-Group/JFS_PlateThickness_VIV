#!/usr/bin/env python3
"""
POD (method of snapshots) of the REAL OpenFOAM velocity field U
================================================================
Runs the same analysis on several cases and reports, for each case, the
highest-energy POD mode plus the first 10 spatial modes and the energy
spectrum.

For each snapshot time t_i the full unstructured volVectorField U is read.
Fluctuation:  u'(x,t) = U(x,t) - <U(x)>   (<U> = ensemble/time mean).
Snapshots stacked column-wise into B (2*Ncells x Nsnap, using u and v;
the 2-D cases have w = 0).  Method of snapshots:

    C = (1/Nsnap) B^T B ,   C a_k = lambda_k a_k
    Phi = B A   (unit-normalised spatial modes)
    a_k(t) = Phi_k^T u'(t)

Outputs per case (under OUT_ROOT/<case tag>/):
  data/POD_eigenvalues.npy   data/POD_modes.npy   data/POD_time_coeffs.npy
  data/POD_mean_field.npy    data/cell_centers.npy
  POD_energy_spectrum.png    POD_time_coefficients.png
  modes/mode_01.png ... mode_10.png
  SUMMARY.txt
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

import os, time, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
import fluidfoam

OUT_ROOT     = P("/home/iman/POD_real_velocity")
N_MODES_SAVE = 10
TARGET_SNAPS = 250          # max snapshots to load when sub-sampling is needed

# --- spatial smoothing of the plotted modes (removes speckle / blurriness) -- #
SMOOTH_MODES = True         # set False to plot raw unstructured modes
SMOOTH_GRID_NX = 1400       # regular-grid resolution in x used for smoothing
SMOOTH_SIGMA_PX = 1.6       # Gaussian filter sigma in grid pixels (raise=smoother)


def smooth_to_grid(x, y, vals, nx=SMOOTH_GRID_NX, sigma=SMOOTH_SIGMA_PX):
    """Resample an unstructured field onto a regular grid and Gaussian-smooth it.

    Returns (Xg, Yg, Zmasked).  A normalised convolution is used so the filter
    does not bleed the domain edge inward; out-of-domain cells stay masked.
    """
    dx = (x.max() - x.min()) / nx
    ny = max(2, int(round((y.max() - y.min()) / dx)))
    xi = np.linspace(x.min(), x.max(), nx)
    yi = np.linspace(y.min(), y.max(), ny)
    Xg, Yg = np.meshgrid(xi, yi)

    g = griddata((x, y), vals, (Xg, Yg), method="linear")
    mask = np.isfinite(g)
    num = gaussian_filter(np.where(mask, g, 0.0),  sigma=sigma, mode="nearest")
    den = gaussian_filter(mask.astype(float),      sigma=sigma, mode="nearest")
    out = np.where(den > 1e-6, num / np.maximum(den, 1e-6), np.nan)
    out[~mask] = np.nan
    return Xg, Yg, np.ma.masked_invalid(out)

# --------------------------------------------------------------------------- #
#  Case definitions
# --------------------------------------------------------------------------- #
CASES = [
    dict(tag="0.2D_simplefoam",
         path=P("/media/iman/Expansion2/ubuntu_system/0.2D_simplefoam"),
         dt=0.025, use_times_file=True),
    dict(tag="0.1D_base_flow",
         path=P("/media/iman/data/stability_analysis/simpleFoam_base_flow_0.1D"),
         dt=0.025, use_times_file=True),
    dict(tag="0.3D_simpleFoam",
         path=P("/media/iman/data/stability_analysis/0.3D_simpleFoam"),
         dt=0.025, use_times_file=False),   # no times.txt -> glob + subsample
    dict(tag="0.775D_stability",
         path=P("/media/iman/Expansion2/ubuntu_system/0.775D_stability"),
         dt=0.005, use_times_file=False),   # no times.txt -> glob + subsample
]


def select_times(cfg):
    """Return (list_of_time_strings, effective_dt)."""
    case = cfg["path"]
    if cfg["use_times_file"] and os.path.isfile(os.path.join(case, "times.txt")):
        with open(os.path.join(case, "times.txt")) as f:
            times = [ln.strip() for ln in f if ln.strip()]
    else:
        # glob numeric time directories
        times = []
        for d in glob.glob(os.path.join(case, "*")):
            b = os.path.basename(d)
            if os.path.isdir(d):
                try:
                    float(b); times.append(b)
                except ValueError:
                    pass
        times.sort(key=float)

    # drop the base/initial field t = 0 and keep only existing dirs
    times = [t for t in times
             if float(t) > 0.0 and os.path.isdir(os.path.join(case, t))]

    # sub-sample if there are too many snapshots
    eff_dt = cfg["dt"]
    if len(times) > TARGET_SNAPS:
        stride = int(np.ceil(len(times) / TARGET_SNAPS))
        times  = times[::stride]
        eff_dt = cfg["dt"] * stride
    return times, eff_dt


def run_case(cfg):
    case   = cfg["path"]
    outdir = os.path.join(OUT_ROOT, cfg["tag"])
    os.makedirs(os.path.join(outdir, "modes"), exist_ok=True)
    os.makedirs(os.path.join(outdir, "data"),  exist_ok=True)

    print("\n" + "=" * 70)
    print(f"CASE  {cfg['tag']}   ({case})")
    print("=" * 70)

    times, dt = select_times(cfg)
    Nsnap = len(times)
    print(f"[1] {Nsnap} snapshots  ({times[0]} ... {times[-1]})  effective dt={dt}")

    print("[2] Reading mesh ...")
    x, y, z = fluidfoam.readmesh(case)
    Ncells  = x.size
    print(f"    {Ncells} cells,  x[{x.min():.2f},{x.max():.2f}] "
          f"y[{y.min():.2f},{y.max():.2f}]")
    np.save(os.path.join(outdir, "data", "cell_centers.npy"), np.vstack([x, y]))

    Ndof = 2 * Ncells
    B = np.empty((Ndof, Nsnap), dtype=np.float64)
    print(f"[3] Reading {Nsnap} velocity snapshots -> {B.shape} ...")
    t0 = time.time()
    for i, tn in enumerate(times):
        U = fluidfoam.readvector(case, time_name=tn, name="U")
        B[:Ncells, i] = U[0]
        B[Ncells:, i] = U[1]
        if (i + 1) % 50 == 0 or i == Nsnap - 1:
            print(f"    {i+1:4d}/{Nsnap}  ({time.time()-t0:5.1f}s)")

    mean_field = B.mean(axis=1, keepdims=True)
    B -= mean_field
    np.save(os.path.join(outdir, "data", "POD_mean_field.npy"),
            mean_field.reshape(2, Ncells))
    print("[4] Ensemble mean removed")

    print("[5] Snapshot eigenproblem ...")
    C = (B.T @ B) / Nsnap
    eigval, eigvec = np.linalg.eigh(C)
    order  = np.argsort(eigval)[::-1]
    eigval = np.clip(eigval[order], 0.0, None)
    eigvec = eigvec[:, order]

    Phi   = B @ eigvec
    norms = np.linalg.norm(Phi, axis=0); norms[norms < 1e-12] = 1.0
    Phi  /= norms
    coeffs = Phi.T @ B

    np.save(os.path.join(outdir, "data", "POD_eigenvalues.npy"), eigval)
    np.save(os.path.join(outdir, "data", "POD_modes.npy"),       Phi[:, :N_MODES_SAVE])
    np.save(os.path.join(outdir, "data", "POD_time_coeffs.npy"), coeffs[:N_MODES_SAVE])

    energy = eigval / eigval.sum() * 100.0
    cum    = np.cumsum(energy)
    top    = int(np.argmax(eigval))            # highest-energy mode index
    print(f"[6] Highest-energy mode: MODE {top+1}  ({energy[top]:.2f}% of energy)")
    for k in range(min(10, Nsnap)):
        print(f"    Mode {k+1:2d}: {energy[k]:10.4e} %   (cum {cum[k]:8.4f} %)")

    # ---- energy spectrum figure ----
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    nshow = min(20, Nsnap)
    ax[0].bar(np.arange(1, nshow + 1), energy[:nshow], color="tab:blue")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("Mode"); ax[0].set_ylabel("Energy [%] (log)")
    ax[0].set_title(f"{cfg['tag']} — modal energy")
    ax[1].plot(np.arange(1, nshow + 1), cum[:nshow], "-o", color="k",
               markerfacecolor="white")
    ax[1].axhline(99, ls="--", color="r", lw=1)
    ax[1].set_xlabel("Mode"); ax[1].set_ylabel("Cumulative energy [%]")
    ax[1].set_title("Cumulative energy"); ax[1].set_ylim(top=101)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "POD_energy_spectrum.png"), dpi=200)
    plt.close(fig)

    # ---- spatial modes (u-component) ----
    print("[7] Plotting spatial modes ...")
    tri = Triangulation(x, y)
    for k in range(min(N_MODES_SAVE, Nsnap)):
        mu  = Phi[:Ncells, k]
        lim = np.percentile(np.abs(mu), 99.5) or (np.abs(mu).max() or 1.0)
        fig, ax = plt.subplots(figsize=(9, 3.2))
        levels = np.linspace(-lim, lim, 41)
        if SMOOTH_MODES:
            Xg, Yg, Zg = smooth_to_grid(x, y, mu)
            tcf = ax.contourf(Xg, Yg, Zg, levels=levels,
                              cmap="seismic", extend="both")
        else:
            tcf = ax.tricontourf(tri, mu, levels=levels,
                                 cmap="seismic", extend="both")
        ax.set_aspect("equal")
        smode = " (smoothed)" if SMOOTH_MODES else ""
        ax.set_title(f"{cfg['tag']} — POD mode {k+1} (u)  "
                     f"{energy[k]:.2f}% energy{smode}")
        ax.set_xlabel("x"); ax.set_ylabel("y")
        fig.colorbar(tcf, ax=ax, shrink=0.85, pad=0.02).set_label("amplitude")
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "modes", f"mode_{k+1:02d}.png"), dpi=200)
        plt.close(fig)

    # ---- temporal coefficients ----
    tt = np.arange(Nsnap) * dt
    fig, ax = plt.subplots(figsize=(9, 4))
    for k in range(min(6, Nsnap)):
        ax.plot(tt, coeffs[k], label=f"a{k+1}")
    ax.set_xlabel("time [s]"); ax.set_ylabel("modal coefficient")
    ax.set_title(f"{cfg['tag']} — temporal POD coefficients")
    ax.legend(ncol=3, fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "POD_time_coefficients.png"), dpi=200)
    plt.close(fig)

    # ---- text summary ----
    with open(os.path.join(outdir, "SUMMARY.txt"), "w") as f:
        f.write(f"Case: {cfg['tag']}\nPath: {case}\n")
        f.write(f"Snapshots used: {Nsnap}  ({times[0]} ... {times[-1]})  "
                f"effective dt={dt}\nCells: {Ncells}\n\n")
        f.write(f"HIGHEST-ENERGY MODE: Mode {top+1}  ({energy[top]:.4f} %)\n\n")
        f.write("Mode   Energy[%]        Cumulative[%]\n")
        for k in range(min(15, Nsnap)):
            f.write(f"{k+1:4d}   {energy[k]:12.6e}   {cum[k]:10.4f}\n")

    return dict(tag=cfg["tag"], top_mode=top + 1, top_energy=energy[top],
                Nsnap=Nsnap, Ncells=Ncells,
                e1=energy[0], e2=energy[1] if Nsnap > 1 else 0.0)


if __name__ == "__main__":
    results = [run_case(c) for c in CASES]
    print("\n" + "#" * 70)
    print("OVERALL SUMMARY — highest-energy POD mode per case")
    print("#" * 70)
    for r in results:
        print(f"  {r['tag']:20s}  highest-energy = Mode {r['top_mode']} "
              f"({r['top_energy']:.2f}%)   [mode1={r['e1']:.2f}%, "
              f"mode2={r['e2']:.2f}%, Nsnap={r['Nsnap']}, cells={r['Ncells']}]")
