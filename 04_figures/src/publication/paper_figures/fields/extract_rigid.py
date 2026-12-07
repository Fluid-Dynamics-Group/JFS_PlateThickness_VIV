#!/usr/bin/python3
"""Rigid-case fields on one (x/D, y/D) grid, non-dimensional, for Figs. 3 and 4.

Same runs as rms_final/compute_rms.py (the cases behind the force row and the
old ParaView panels; drive labels as currently mounted).  For each case, over
the last T_WIN seconds of the run:

  w_inst   omega_z D/U at the snapshot of maximum v at the probe (x/D, y/D) =
           (PROBE) -- one phase convention for every shedding case;
  um, vm   mean velocity / U;   w_mean   omega_z D/U of the mean field.

omega_z is taken by central differences on the interpolated grid (dx = DX D).
The body is located from its own patch (centre, D) -- the bare cylinder has
D = 0.04 m, the plate series D = 0.1 m.  U_inf = 1 m/s in every case.

Run with /usr/bin/python3 (fluidfoam).  Output: fields/rigid_<tag>.npz
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import re
import sys
import numpy as np
import fluidfoam
from scipy.spatial import Delaunay
from scipy.interpolate import LinearNDInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
E2 = P("/media/iman/Expansion2/thickness_analysis")
E3 = P("/media/iman/Expansion/ubuntu_system")

# tag -> (case, h/D (None = bare cylinder))
CASES = {
    "cyl":    (f"{E2}/force_element/cylinder_RMS", None),
    "thin":   (f"{E2}/thickness_analysis/force_element/thin_RMS", 0.0),
    "0.1D":   (f"{E2}/force_element/0.1D", 0.1),
    "0.2D":   (f"{E2}/force_element/0.2D", 0.2),
    "0.3D":   (f"{E2}/force_element/0.3_rms", 0.3),
    "0.4D":   (f"{E2}/force_element/0.4D", 0.4),
    "0.5D":   (f"{E2}/thickness_analysis/force_element/0.5d-rms", 0.5),
    "0.6D":   (f"{E2}/thickness_analysis/force_element/0.6D", 0.6),
    "0.7D":   (f"{E3}/0.7D", 0.7),
    "0.775D": (f"{E3}/0.775D", 0.775),
    "1.0D":   (P("/media/iman/Expansion/full_cylinder_head"), 1.0),
}
U_INF = 1.0
X_TIP = 4.0
XL, XR, YB, YT, DX = -1.5, 16.0, -3.0, 3.0, 0.0125
PROBE = (6.0, 0.0)
T_WIN = 5.0                     # s for D = 0.1 m, i.e. 50 convective units
NMAX = 60
# The bare cylinder sheds at T = 0.21 s and is written every 0.1 s: over the
# default 2 s window 20 samples alias the mean.  Use its last 10 s, unthinned.
WINDOW = {"cyl": (10.0, 200)}


def time_dirs(case):
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if os.path.isfile(os.path.join(case, d, "U")):
            out.append((t, d))
    return sorted(out)


def body(case):
    """Cylinder centre and D from the body patch(es), mesh units."""
    names = re.findall(r"^\s{4}(\w+)$",
                       open(f"{case}/constant/polyMesh/boundary").read(), re.M)
    pts = []
    for p in ("cylinder", "obstacle", "flap"):
        if p in names:
            bx, by, _ = fluidfoam.readmesh(case, boundary=p, verbose=False)
            pts.append(np.column_stack([bx, by]))
    P = np.vstack(pts)
    ymin, ymax = P[:, 1].min(), P[:, 1].max()
    D = ymax - ymin                      # no plate is thicker than D
    return P[:, 0].min() + D / 2, 0.5 * (ymin + ymax), D


def mask(GX, GY, hD):
    m = GX ** 2 + GY ** 2 <= 0.25
    if hD:
        m |= (GX >= 0) & (GX <= X_TIP) & (np.abs(GY) <= hD / 2)
    return m


def curl(u, v):
    return np.gradient(v, DX, axis=1) - np.gradient(u, DX, axis=0)


def run(tag):
    case, hD = CASES[tag]
    xc, yc, D = body(case)
    times = time_dirs(case)
    t_end = times[-1][0]
    win, nmax = WINDOW.get(tag, (T_WIN * D / 0.1, NMAX))
    use = [(t, d) for t, d in times if t >= t_end - win]
    if len(use) > nmax:
        use = use[::int(np.ceil(len(use) / nmax))]
    print(f"[{tag}] centre ({xc:.4f},{yc:.4f}) D={D:.4f}; "
          f"{len(use)} snapshots t={use[0][0]:g}..{use[-1][0]:g}", flush=True)

    x, y, _ = fluidfoam.readmesh(case, verbose=False)
    X, Y = (x - xc) / D, (y - yc) / D
    keep = (X > XL - .5) & (X < XR + .5) & (Y > YB - .5) & (Y < YT + .5)
    tri = Delaunay(np.column_stack([X[keep], Y[keep]]))
    gx = np.arange(XL, XR + DX / 2, DX)
    gy = np.arange(YB, YT + DX / 2, DX)
    GX, GY = np.meshgrid(gx, gy)
    ip = (np.abs(gy - PROBE[1]).argmin(), np.abs(gx - PROBE[0]).argmin())
    ncell = len(x)

    def grid(f):
        return LinearNDInterpolator(tri, f)(GX, GY)

    su = np.zeros(keep.sum()); sv = np.zeros(keep.sum())
    best, vbest, m = None, -np.inf, 0
    for t, d in use:
        U = fluidfoam.readvector(case, d, "U", verbose=False)
        if U.shape[1] != ncell:
            continue
        u, v = U[0][keep] / U_INF, U[1][keep] / U_INF
        su += u; sv += v; m += 1
        vp = LinearNDInterpolator(tri, v)(*PROBE)
        if vp > vbest:
            vbest, best = vp, (t, u, v)
    t_i, u_i, v_i = best
    ug, vg = grid(u_i), grid(v_i)
    um, vm = grid(su / m), grid(sv / m)
    M = mask(GX, GY, hD)
    w_inst, w_mean = curl(ug, vg), curl(um, vm)
    for a in (ug, vg, um, vm, w_inst, w_mean):
        a[M] = np.nan
    np.savez_compressed(
        f"{HERE}/rigid_{tag}.npz", gx=gx, gy=gy, mask=M,
        w_inst=w_inst.astype(np.float32), w_mean=w_mean.astype(np.float32),
        u_inst=ug.astype(np.float32), v_inst=vg.astype(np.float32),
        um=um.astype(np.float32), vm=vm.astype(np.float32),
        hD=np.nan if hD is None else hD, D=D, t_inst=t_i,
        t0=use[0][0], t1=use[-1][0], n=m, case=case)
    print(f"[{tag}] done: t_inst={t_i:g}  |w_inst|99%="
          f"{np.nanpercentile(np.abs(w_inst), 99):.2f}  "
          f"|w_mean|99%={np.nanpercentile(np.abs(w_mean), 99):.2f}", flush=True)


if __name__ == "__main__":
    for tg in sys.argv[1:] or list(CASES):
        try:
            run(tg)
        except Exception as e:
            print(f"[{tg}] FAILED: {type(e).__name__}: {e}", flush=True)
