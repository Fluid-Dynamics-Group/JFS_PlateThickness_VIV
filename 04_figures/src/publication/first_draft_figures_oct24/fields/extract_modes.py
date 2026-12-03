#!/usr/bin/env python3
"""LSA leading eigenmode omega_z (real part) from FELiCS, on the fields grid.

Source: FELiCS/workDir/thickness_analysis/<case>/vorticityz/vorticity_z.dat
(Tecplot FE-triangle, BLOCK packing: x, y, omega_z_real, ...).  The mode is
interpolated onto (x/D, y/D) and normalised to unit max |omega_z| over the
plotted window, so every panel shares one +/-1 scale (an eigenvector has no
amplitude).  Writes fields/mode_<case>.npz.
"""
import os
import sys
import numpy as np
from matplotlib.tri import Triangulation, LinearTriInterpolator

TA = "/home/iman/FELICS/FELiCS/workDir/thickness_analysis"
HERE = os.path.dirname(os.path.abspath(__file__))
XL, XR, YB, YT, DX = -1.5, 16.0, -3.0, 3.0, 0.0125


def read_dat(path):
    with open(path) as fh:
        head = [fh.readline() for _ in range(3)]
        nv = head[1].count('"')// 2
        z = head[2]
        nn = int(z.split("NODES=")[1].split(",")[0])
        ne = int(z.split("ELEMENTS=")[1].split(",")[0])
        raw = np.fromstring(fh.read(), sep=" ")
    vals = raw[:nv * nn].reshape(nv, nn)
    conn = raw[nv * nn:nv * nn + 3 * ne].reshape(ne, 3).astype(int) - 1
    return vals, conn


def run(case):
    vals, conn = read_dat(f"{TA}/{case}/vorticityz/vorticity_z.dat")
    x, y, w = vals[0], vals[1], vals[2]
    # FELiCS meshes are already in D, cylinder centred at the origin; the
    # body is the hole in the mesh and comes out NaN.
    print(f"[{case}] x [{x.min():.3f}, {x.max():.3f}]  y [{y.min():.3f}, "
          f"{y.max():.3f}]  nodes {x.size}")
    tri = Triangulation(x, y, conn)
    gx = np.arange(XL, XR + DX / 2, DX)
    gy = np.arange(YB, YT + DX / 2, DX)
    GX, GY = np.meshgrid(gx, gy)
    W = LinearTriInterpolator(tri, w)(GX, GY)
    W = np.ma.filled(W, np.nan)
    W /= np.nanmax(np.abs(W))
    np.savez_compressed(f"{HERE}/mode_{case}.npz", gx=gx, gy=gy,
                        w=W.astype(np.float32))
    print(f"[{case}] written")


if __name__ == "__main__":
    if sys.argv[1] == "inspect":
        for c in sys.argv[2:]:
            vals, conn = read_dat(f"{TA}/{c}/vorticityz/vorticity_z.dat")
            x, y = vals[0], vals[1]
            near = np.abs(y) < 0.6
            print(c, "x", x.min(), x.max(), "y", y.min(), y.max(),
                  "min x near axis", x[near].min())
    else:
        for c in sys.argv[1:]:
            run(c)
