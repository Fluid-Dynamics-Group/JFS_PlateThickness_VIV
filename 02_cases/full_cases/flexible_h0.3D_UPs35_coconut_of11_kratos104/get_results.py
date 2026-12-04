#!/usr/bin/env python3
"""Extract the tip displacement and C_D, C_L from this case after (or during) a run, and compare
with the original run.

    python3 get_results.py          # in the CoCoNuT environment (PYTHONPATH=<repository>/01_solvers)

Reads   case_results.pickle                          (CoCoNuT: displacement of the plate end face)
        CFD/postProcessing/forces/*/forces.dat       (OpenFOAM: forces on the whole body)
Writes  results/tip_and_forces.csv                   (t, u_x tip, u_y tip [m], C_D, C_L; same format
                                                      as reference_results/)
Prints  Y_tip = max|u_y|/D after the kick release (t > 4 s; Table 2 of the paper) and the difference
        from reference_results/ at the common times.

Tip = mean displacement of the nodes of the plate end face (model part plateEnd_input).
C = F / (0.5 rho U^2 D span), rho = 1000, U = 1 m/s, D = 0.1 m, span = 0.01 m (2D mesh depth);
F = pressure + viscous force on the cylinder and plate, unfiltered.
The run writes case_results.pickle every 1000 steps (parameters.json, "write_results").
"""
import glob
import gzip
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 0.1
SCALE = 2.0 / (1000.0 * 1.0 ** 2 * D * 0.01)
NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def tip_history():
    from coconut.examples.post_processing.post_processing import PostProcess
    pp = PostProcess(os.path.join(HERE, "case_results.pickle"))
    sub = pp.add_subset(interface="interface_x", model_part="plateEnd_input")
    ux = np.mean(sub.get_values("displacement", component="x"), axis=1)
    uy = np.mean(sub.get_values("displacement", component="y"), axis=1)
    return np.asarray(sub.get_all_times()), ux, uy


def force_history():
    rows = []
    for f in sorted(glob.glob(os.path.join(HERE, "CFD", "postProcessing", "forces", "*", "forces.dat"))):
        for line in open(f):
            if line.startswith("#"):
                continue
            n = [float(v) for v in NUM.findall(line)]
            if len(n) >= 13:                       # t + 2 force vectors + 2 moment vectors
                rows.append((n[0], n[1] + n[4], n[2] + n[5]))
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(a[:, 0], return_index=True)  # restarts overlap: one row per time
    a = a[keep]
    return a[:, 0], a[:, 1] * SCALE, a[:, 2] * SCALE


def main():
    tt, ux, uy = tip_history()
    tf, cd, cl = force_history()
    i = np.searchsorted(tt, tf - 1e-9)
    ok = (i < len(tt)) & (np.abs(tt[np.minimum(i, len(tt) - 1)] - tf) < 1e-7)
    m = np.column_stack([tf[ok], ux[i[ok]], uy[i[ok]], cd[ok], cl[ok]])
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", "tip_and_forces.csv")
    np.savetxt(out, m, fmt="%.7g", delimiter=",", header="t [s], u_x tip [m], u_y tip [m], C_D, C_L")
    print("wrote", out, f"({len(m)} rows, t = {m[0, 0]:.4g} .. {m[-1, 0]:.4g} s)")

    with gzip.open(os.path.join(HERE, "reference_results", "tip_and_forces_every10steps.csv.gz"), "rt") as f:
        ref = np.loadtxt(f, delimiter=",")
    for c, label in ((m, "this run"), (ref, "reference")):
        w = c[c[:, 0] > 4.0]
        if len(w):
            print(f"{label:10s} Y_tip = max|u_y|/D (t > 4 s) = {np.abs(w[:, 2]).max() / D:.4f}, "
                  f"mean C_D = {w[:, 3].mean():.4f}, C_L rms = {w[:, 4].std():.4f}")
        else:
            print(f"{label:10s} not past the kick release (t = 4 s) yet")
    j = np.searchsorted(m[:, 0], ref[:, 0] - 1e-9)
    ok = (j < len(m)) & (np.abs(m[np.minimum(j, len(m) - 1), 0] - ref[:, 0]) < 1e-7)
    if ok.any():
        d = np.abs(m[j[ok], 1:] - ref[ok, 1:])
        print(f"common times: {ok.sum()} (t <= {ref[ok, 0].max():.4g} s); max |du_y| = {d[:, 1].max():.3e} m, "
              f"max |dC_D| = {d[:, 2].max():.3e}, max |dC_L| = {d[:, 3].max():.3e}")
    print("Reference (Table 2 of the paper, U_p* = 35): Y_tip = 0.8151")


if __name__ == "__main__":
    main()
