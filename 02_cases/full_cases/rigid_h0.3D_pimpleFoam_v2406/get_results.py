#!/usr/bin/env python3
"""Extract C_D(t), C_L(t) from this case after (or during) a run and compare with the original run.

    python3 get_results.py

Reads   postProcessing/forces/<start time>/force*.dat   (one folder per (re)start; later folders win)
Writes  results/force_coefficients.csv                 (t, C_D, C_L; same format as reference_results/)
Prints  statistics of the last 20 s and the difference from reference_results/ at the common times.

C = F / (0.5 rho U^2 D span), rho = 1000 (rhoInf of the forces function object), U = 1 m/s,
D = 0.1 m, span = 0.2 m (mesh depth), i.e. C = F / 10. F = total (pressure + viscous) force on the
cylinder and plate. Only numpy is needed.
"""
import glob
import gzip
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCALE = 1.0 / (0.5 * 1000.0 * 1.0 ** 2 * 0.1 * 0.2)


def read_forces():
    base = os.path.join(HERE, "postProcessing", "forces")
    segs = []
    for d in sorted(os.listdir(base), key=float):
        best = None
        for f in glob.glob(os.path.join(base, d, "force*.dat")):
            a = np.loadtxt(f, comments="#", usecols=(0, 1, 2), ndmin=2)
            if len(a) and (best is None or a[-1, 0] > best[-1, 0]):
                best = a
        if best is not None:
            segs.append(best)
    out = []
    for i, a in enumerate(segs):                      # a restart overrides what came before it
        if i + 1 < len(segs):
            a = a[a[:, 0] < segs[i + 1][0, 0] - 1e-9]
        out.append(a)
    a = np.vstack(out)
    return np.column_stack([a[:, 0], a[:, 1] * SCALE, a[:, 2] * SCALE])


def stats(c, label):
    w = c[c[:, 0] >= c[-1, 0] - 20.0]
    print(f"{label:10s} t = {c[0, 0]:.4g} .. {c[-1, 0]:.4g} s | last {w[-1, 0] - w[0, 0]:.1f} s: "
          f"C_D mean {w[:, 1].mean():.4f}, C_D rms {w[:, 1].std():.3e}, "
          f"C_L mean {w[:, 2].mean():.3e}, C_L rms {w[:, 2].std():.3e}")


def main():
    c = read_forces()
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", "force_coefficients.csv")
    np.savetxt(out, c, fmt="%.6g", delimiter=",", header="t [s], C_D, C_L")
    print("wrote", out)
    stats(c, "this run")

    ref_file = os.path.join(HERE, "reference_results", "force_coefficients_every10steps.csv.gz")
    with gzip.open(ref_file, "rt") as f:
        ref = np.loadtxt(f, delimiter=",")
    stats(ref, "reference")
    i = np.searchsorted(c[:, 0], ref[:, 0])
    ok = (i < len(c)) & (np.abs(c[np.minimum(i, len(c) - 1), 0] - ref[:, 0]) < 1e-7)
    if ok.any():
        d = np.abs(c[i[ok], 1:] - ref[ok, 1:])
        print(f"common times: {ok.sum()} (t <= {ref[ok, 0].max():.4g} s); max |dC_D| = {d[:, 0].max():.3e}, "
              f"max |dC_L| = {d[:, 1].max():.3e}")
    print("Note: the original run had no-slip top/bottom walls for t < 13.1 s (see ../README.md), so compare\n"
          "the final steady state (C_D = 0.898, C_L rms < 1e-7), not the start-up transient.")


if __name__ == "__main__":
    main()
