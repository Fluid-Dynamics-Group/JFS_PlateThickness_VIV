#!/usr/bin/env python3
"""Mean-flow critical points of the upper half, from fields/rigid_*.npz.

  S     wake-closure saddle: downstream end of u < 0 on the centreline;
  R_u   reattachment on the plate's upper face: downstream end of u < 0 at
        y = h/2 + 0.02 D, when it lies short of the tip (h/D >= 0.4);
  V_1u  focus of the shoulder bubble: min psi upstream of the tip (x/D < 4);
  V_2u  focus of the wake-closure bubble: min psi downstream of the tip
        (the bare cylinder's only bubble is reported as V_2u).

psi as in circulation.py.  Writes fields/critical_points.csv (x/D, y/D).
Agrees with the hand-measured Tecplot set (fig3_src/crit_Ru.py) to
0.01-0.35 D, except its bare-cylinder S = 2.66, which is a unit slip (the
field gives 1.56, i.e. L_r = 1.06 D behind the base).
"""
import glob
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
X_TIP = 4.0


def stream(u, gy):
    dy = gy[1] - gy[0]
    j0 = int(np.abs(gy).argmin())
    psi = np.full_like(u, np.nan)
    psi[j0] = 0.0
    for j in range(j0 + 1, len(gy)):
        psi[j] = psi[j - 1] + 0.5 * (u[j] + u[j - 1]) * dy
    return psi


def points(path):
    d = np.load(path)
    gx, gy = d["gx"], d["gy"]
    um = d["um"].astype(float)
    hD = float(d["hD"])
    cyl = np.isnan(hD)
    out = {}
    j = int(np.abs(gy).argmin())
    x0 = 0.5 if cyl else X_TIP
    sel = np.where((gx > x0) & np.isfinite(um[j]))[0]
    neg = sel[um[j][sel] < 0]
    if len(neg):
        out["S"] = (gx[neg.max() + 1], 0.0)
    if not cyl and hD > 0:
        jj = int(np.abs(gy - (hD / 2 + 0.02)).argmin())
        s2 = np.where((gx > 0.3) & (gx < X_TIP) & np.isfinite(um[jj]))[0]
        neg = s2[um[jj][s2] < 0]
        if len(neg) and gx[neg.max()] < X_TIP - 0.05:
            out["R_u"] = (gx[neg.max() + 1], hD / 2)
    psi = stream(np.nan_to_num(um), gy)
    psi[d["mask"]] = np.nan
    X, Y = np.meshgrid(gx, gy)
    for name, reg in (("V_1u", X < X_TIP), ("V_2u", X >= X_TIP)):
        if cyl:
            reg = np.ones_like(X, bool) if name == "V_2u" else np.zeros_like(X, bool)
        p = np.where(reg & (Y > 0) & (psi < -1e-5), psi, np.nan)
        if np.isfinite(p).any():
            k = np.unravel_index(np.nanargmin(p), p.shape)
            out[name] = (gx[k[1]], gy[k[0]])
    return hD, out


if __name__ == "__main__":
    rows = []
    for p in sorted(glob.glob(f"{HERE}/rigid_*.npz")):
        tag = os.path.basename(p)[6:-4]
        hD, cp = points(p)
        for k, (x, y) in cp.items():
            rows.append((tag, hD, k, x, y))
        print(tag, {k: (round(x, 3), round(y, 3)) for k, (x, y) in cp.items()})
    with open(f"{HERE}/critical_points.csv", "w") as fh:
        fh.write("tag,hD,point,x,y\n")
        for r in rows:
            fh.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.4f},{r[4]:.4f}\n")
