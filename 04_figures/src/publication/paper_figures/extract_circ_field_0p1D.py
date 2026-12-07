#!/usr/bin/env python3
"""Mean flow of the h/D = 0.1 case on a regular (x/D, y/D) grid, for the
circulation-definition panel of Fig. 3.

The case is in the stable (steady) regime, so the last written time (t = 15)
IS the mean flow.  Cylinder centre (0.2, 0.2), D = 0.1, plate 0.04 thick to
x = 0.6 (x/D = 4).  Writes data/circ_field_0p1D.npz: x, y (in D), u, v, body
mask, the stream function psi (integrated from the symmetry line, u = 0 in the
body) and the vorticity.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import numpy as np
import fluidfoam
from scipy.interpolate import griddata

CASE = P("/media/iman/Expansion2/thickness_analysis/force_element/0.1D")
TIMES = [f"{30 + 0.1 * i:g}" for i in range(51)]   # t = 30 .. 35, as rms_final
XC, YC, D, H = 0.2, 0.2, 0.1, 0.1
OUT = P("/home/iman/publication/paper_figures/data/circ_field_0p1D.npz")

x, y, _ = fluidfoam.readmesh(CASE, verbose=False)
# h/D = 0.1 sheds, so the mean flow is the average of the 51 snapshots over
# the window the RMS fields use (rms_final/rms_data/0.1D.npz: t = 30 .. 35)
U = np.zeros((3, x.size))
for t in TIMES:
    U += fluidfoam.readvector(CASE, t, "U", verbose=False)
U /= len(TIMES)
print("cells", x.size, " snapshots", len(TIMES))

xd, yd = (x - XC) / D, (y - YC) / D
gx = np.arange(-0.9, 6.6 + 1e-9, 0.01)
gy = np.arange(-1.5, 1.5 + 1e-9, 0.01)
X, Y = np.meshgrid(gx, gy)
sel = (xd > -1.5) & (xd < 7.5) & (np.abs(yd) < 2.0)
pts = np.column_stack((xd[sel], yd[sel]))
u = griddata(pts, U[0][sel], (X, Y), method="linear")
v = griddata(pts, U[1][sel], (X, Y), method="linear")

body = (X**2 + Y**2 <= 0.25) | ((X >= 0) & (X <= 4.0) & (np.abs(Y) <= H / 2))
u[body] = 0.0
v[body] = 0.0
u, v = np.nan_to_num(u), np.nan_to_num(v)

# psi = int_0^y u dy' from the symmetry line (dy in D units, U_inf = 1)
dy = gy[1] - gy[0]
j0 = int(np.argmin(np.abs(gy)))
psi = np.zeros_like(u)
for j in range(j0 + 1, len(gy)):
    psi[j] = psi[j - 1] + 0.5 * (u[j] + u[j - 1]) * dy
for j in range(j0 - 1, -1, -1):
    psi[j] = psi[j + 1] - 0.5 * (u[j] + u[j + 1]) * dy
dvdx = np.gradient(v, gx, axis=1)
dudy = np.gradient(u, gy, axis=0)
omega = dvdx - dudy
omega[body] = 0.0
np.savez_compressed(OUT, x=gx, y=gy, u=u, v=v, body=body, psi=psi,
                    omega=omega, h=H, time=float(TIMES[-1]))
print("wrote", OUT)

# reverse-flow extent just above the plate (front bubble) and on y = 0 behind it
row = int(np.argmin(np.abs(gy - (H / 2 + 0.03))))
neg = gx[(u[row] < 0) & (gx > 0) & (gx < 4)]
print("front bubble u<0 above plate: x/D %.2f .. %.2f" % (neg.min(), neg.max()))
row = int(np.argmin(np.abs(gy - 0.0)))
neg = gx[(u[row] < 0) & (gx > 4)]
print("rear bubble u<0 on centreline: x/D %.2f .. %.2f" % (neg.min(), neg.max()))
