#!/usr/bin/env python3
"""
POD (method of snapshots) of the REAL OpenFOAM velocity field U
================================================================
Same analysis as pod_analysis.py, extended to the additional thickness cases
0.4D, 0.5D, 0.6D, 0.7D and the thin case.

For each snapshot time t_i the full unstructured volVectorField U is read.
Fluctuation:  u'(x,t) = U(x,t) - <U(x)>   (<U> = ensemble/time mean).
Snapshots stacked column-wise into B (2*Ncells x Nsnap, using u and v).
Method of snapshots:

    C = (1/Nsnap) B^T B ,   C a_k = lambda_k a_k
    Phi = B A   (unit-normalised spatial modes)
    a_k(t) = Phi_k^T u'(t)

Outputs per case (under OUT_ROOT/<case tag>/):
  data/POD_eigenvalues.npy   data/POD_modes.npy   data/POD_time_coeffs.npy
  data/POD_mean_field.npy    data/cell_centers.npy   data/times.npy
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
import fluidfoam

OUT_ROOT     = P("/home/iman/POD_real_velocity")
N_MODES_SAVE = 10
TARGET_SNAPS = 250          # max snapshots to load when sub-sampling is needed
MAX_VALID_T  = 1000.0       # drop stray steady-state iteration dumps (e.g. 8000, 6000)

# --------------------------------------------------------------------------- #
#  Case definitions  (all glob-based: on-disk dirs are the source of truth;
#  the thin case has a stale times.txt, several cases have stray dump dirs)
# --------------------------------------------------------------------------- #
CASES = [
    dict(tag="0.4D_simplefoam",
         path=P("/media/iman/data/stability_analysis/0.4D_simplefoam")),
    dict(tag="0.5D_simplefoam",
         path=P("/media/iman/Expansion/ubuntu_system/0.5D_simplefoam")),
    dict(tag="0.6D_simpleFoam",
         path=P("/media/iman/Expansion/ubuntu_system/0.6D_simpleFoam")),
    dict(tag="0.7D",
         path=P("/media/iman/Expansion/ubuntu_system/0.7D")),
    dict(tag="thin_stability",
         path=P("/home/iman/thin_stability")),
]


def _has_U(case, tn):
    d = os.path.join(case, tn)
    return (os.path.isfile(os.path.join(d, "U")) or
            os.path.isfile(os.path.join(d, "U.gz")))


def select_times(cfg):
    """Return (list_of_time_strings, actual_time_values, effective_dt)."""
    case = cfg["path"]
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

    # sub-sample if there are too many snapshots
    if len(times) > TARGET_SNAPS:
        stride = int(np.ceil(len(times) / TARGET_SNAPS))
        times  = times[::stride]

    tvals  = np.array([p[0] for p in times])
    tnames = [p[1] for p in times]
    eff_dt = float(np.median(np.diff(tvals))) if len(tvals) > 1 else 0.0
    return tnames, tvals, eff_dt


def run_case(cfg):
    case   = cfg["path"]
    outdir = os.path.join(OUT_ROOT, cfg["tag"])
    os.makedirs(os.path.join(outdir, "modes"), exist_ok=True)
    os.makedirs(os.path.join(outdir, "data"),  exist_ok=True)

    print("\n" + "=" * 70)
    print(f"CASE  {cfg['tag']}   ({case})")
    print("=" * 70)

    times, tvals, dt = select_times(cfg)
    Nsnap = len(times)
    print(f"[1] {Nsnap} snapshots  ({times[0]} ... {times[-1]})  median dt={dt}")

    print("[2] Reading mesh ...")
    x, y, z = fluidfoam.readmesh(case)
    Ncells  = x.size
    print(f"    {Ncells} cells,  x[{x.min():.2f},{x.max():.2f}] "
          f"y[{y.min():.2f},{y.max():.2f}]")
    np.save(os.path.join(outdir, "data", "cell_centers.npy"), np.vstack([x, y]))
    np.save(os.path.join(outdir, "data", "times.npy"), tvals)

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
        tcf = ax.tricontourf(tri, mu, levels=np.linspace(-lim, lim, 41),
                             cmap="seismic", extend="both")
        ax.set_aspect("equal")
        ax.set_title(f"{cfg['tag']} — POD mode {k+1} (u)  {energy[k]:.2f}% energy")
        ax.set_xlabel("x"); ax.set_ylabel("y")
        fig.colorbar(tcf, ax=ax, shrink=0.85, pad=0.02).set_label("amplitude")
        plt.tight_layout()
        plt.savefig(os.path.join(outdir, "modes", f"mode_{k+1:02d}.png"), dpi=200)
        plt.close(fig)

    # ---- temporal coefficients (vs actual snapshot times) ----
    fig, ax = plt.subplots(figsize=(9, 4))
    for k in range(min(6, Nsnap)):
        ax.plot(tvals, coeffs[k], label=f"a{k+1}")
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
                f"median dt={dt}\nCells: {Ncells}\n\n")
        f.write(f"HIGHEST-ENERGY MODE: Mode {top+1}  ({energy[top]:.4f} %)\n\n")
        f.write("Mode   Energy[%]        Cumulative[%]\n")
        for k in range(min(15, Nsnap)):
            f.write(f"{k+1:4d}   {energy[k]:12.6e}   {cum[k]:10.4f}\n")

    return dict(tag=cfg["tag"], top_mode=top + 1, top_energy=energy[top],
                Nsnap=Nsnap, Ncells=Ncells,
                e1=energy[0], e2=energy[1] if Nsnap > 1 else 0.0)


if __name__ == "__main__":
    results = []
    for c in CASES:
        try:
            results.append(run_case(c))
        except Exception as exc:
            print(f"!! CASE {c['tag']} FAILED: {exc}")
            import traceback; traceback.print_exc()
    print("\n" + "#" * 70)
    print("OVERALL SUMMARY — highest-energy POD mode per case")
    print("#" * 70)
    for r in results:
        print(f"  {r['tag']:20s}  highest-energy = Mode {r['top_mode']} "
              f"({r['top_energy']:.2f}%)   [mode1={r['e1']:.2f}%, "
              f"mode2={r['e2']:.2f}%, Nsnap={r['Nsnap']}, cells={r['Ncells']}]")
