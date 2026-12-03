#!/usr/bin/env python3
"""Bubble circulation Gamma/(U D) of the mean flow, from fields/rigid_*.npz.

Upper half only (the mean flow is symmetric).  psi = int_0^y u dy' from the
centreline with u = 0 in the body, so psi = 0 on the body and on the dividing
streamline, and the recirculating fluid is psi < 0.  The two bubbles are the
closed psi = 0 streamlines

  C_front  psi < 0, upstream of the plate tip (x/D < 4): the shoulder bubble
           over the plate;
  C_rear   psi < 0, downstream of the plate tip: the wake-closure bubble.

The bare cylinder has a single bubble, the wake closure behind the base, and
it is counted as C_rear (Gamma_front = 0 by definition).
Gamma = |int omega_z dA| over each region, non-dimensional (U_inf = 1, D = 1).
Writes fields/circulation.csv.
"""
import glob
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
X_TIP = 4.0


def gamma(path):
    d = np.load(path)
    gx, gy = d["gx"], d["gy"]
    u = np.nan_to_num(d["um"].astype(float))
    w = np.nan_to_num(d["w_mean"].astype(float))
    dx, dy = gx[1] - gx[0], gy[1] - gy[0]
    j0 = int(np.abs(gy).argmin())
    psi = np.zeros_like(u)
    for j in range(j0 + 1, len(gy)):
        psi[j] = psi[j - 1] + 0.5 * (u[j] + u[j - 1]) * dy
    X, Y = np.meshgrid(gx, gy)
    rec = (psi < -1e-6) & (Y > 0) & ~d["mask"]
    hD = float(d["hD"])
    if np.isnan(hD):                    # bare cylinder: one bubble, the rear
        front = np.zeros_like(rec)
    else:
        front = rec & (X < X_TIP)
    rear = rec & ~front
    gf = abs(w[front].sum()) * dx * dy
    gr = abs(w[rear].sum()) * dx * dy
    return hD, gf, gr


if __name__ == "__main__":
    rows = []
    for p in sorted(glob.glob(f"{HERE}/rigid_*.npz")):
        tag = os.path.basename(p)[6:-4]
        hD, gf, gr = gamma(p)
        rows.append((tag, hD, gf, gr))
        print(f"{tag:7s} h/D={hD:5}  G_front={gf:.4f}  G_rear={gr:.4f}")
    with open(f"{HERE}/circulation.csv", "w") as fh:
        fh.write("tag,hD,gamma_front,gamma_rear\n")
        for r in rows:
            fh.write(f"{r[0]},{r[1]},{r[2]:.6f},{r[3]:.6f}\n")
