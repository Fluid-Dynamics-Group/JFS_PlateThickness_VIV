#!/usr/bin/env python3
"""Mean-flow stability cases of the cylinder + splitter plate for the thickness sweep.

The thickness counterpart of ../mean_flow_sweep (bare cylinder, Re sweep): per
shedding thickness, a FELiCS modal case linearised about the time-mean of the
saturated OpenFOAM DNS in /media/iman/Expansion2/thickness_meanflow_sweep/<case>.

Differences from the cylinder sweep, all forced by these DNS runs:

  * the DNS is dimensional (D = 0.1 m, U = 1 m/s, nu = 0.00066 -> Re = 151.5);
    FELiCS works in D = U = 1, so coordinates are shifted to the cylinder centre
    and divided by D.  U = 1 m/s, so velocity and kinematic pressure need no scaling;
  * the body sits at (0.2, 0.2) m in thin / 0.1D / 0.2D / 0.775D (Turek layout) and
    at the origin in 1.0D (measured from the zero-velocity points of each mean);
  * one mesh PER CASE -- the geometry changes -- from the thickness study's
    generator (splitter_mesh), with the plate (tip at x/D = 4, i.e. 3.5 D) and the
    domain set to that DNS's box pulled in by 0.1 D on every side, so every FELiCS
    node lies inside the data (the Delaunay interpolator returns NaN outside it).
    Refinement boxes as in ../mean_flow_cylinder.

Shift-invert guesses: the DNS shedding frequency (from the saturated period in
sweep.log) with zero growth, plus the base-flow branch of the thickness study.

Usage:  python make_cases.py [thin t0.1D ...]      (default: all five)
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(WORK, "thickness_analysis", "tools"))
sys.path.insert(0, os.path.join(WORK, "mean_flow_cylinder", "tools"))
import splitter_mesh                                    # noqa: E402
import make_mean_flow_case as cyl                       # noqa: E402  write_json
from make_cases import BOUNDARY_CONDITIONS_MODAL, felics_settings   # noqa: E402

DNS = P("/media/iman/Expansion2/thickness_meanflow_sweep")
D = 0.1
NU = 0.00066
REYNOLDS = 1.0 * D / NU                                 # 151.5
NUMBER_OF_SOLUTIONS = 25

# name -> (h/D, cylinder centre x_c, y_c [m], DNS domain x0, x1, y0, y1 [m],
#          saturated shedding period T [s] from sweep.log)
CASES = {
    "thin":    (0.0,   0.2, 0.2, -3.0, 4.0, -0.8, 1.2, 0.68430),
    "t0.1D":   (0.1,   0.2, 0.2, -3.0, 4.0, -0.8, 1.2, 0.69342),
    "t0.2D":   (0.2,   0.2, 0.2, -3.0, 4.0, -0.8, 1.2, 0.70442),
    "t0.775D": (0.775, 0.2, 0.2, -3.0, 4.0, -0.8, 1.2, 0.68483),
    "t1.0D":   (1.0,   0.0, 0.0, -3.0, 4.0, -1.0, 1.0, 0.77921),
}


def build_mesh(hd, xc, yc, x0, x1, y0, y1, path):
    """Plate mesh on this DNS's domain, in D units about the cylinder centre."""
    splitter_mesh.MIN_X = (x0 - xc) / D + 0.1
    splitter_mesh.MAX_X = (x1 - xc) / D - 0.1
    splitter_mesh.MIN_Y = (y0 - yc) / D + 0.1
    splitter_mesh.MAX_Y = (y1 - yc) / D - 0.1
    # boxes as in mean_flow_cylinder (they fit inside every domain here: y +-9.9)
    splitter_mesh.MID_MIN_X, splitter_mesh.MID_MAX_X = -8.0, 30.0
    splitter_mesh.MID_MIN_Y, splitter_mesh.MID_MAX_Y = -8.0, 8.0
    splitter_mesh.FINE_MIN_X, splitter_mesh.FINE_MAX_X = -2.0, 22.0
    splitter_mesh.FINE_MIN_Y, splitter_mesh.FINE_MAX_Y = -4.0, 4.0
    splitter_mesh.WAKE_REFINEMENT_BOXES = [
        (splitter_mesh.FINE_MIN_X, 12.0, 2.0, 0.050),
        (12.0, splitter_mesh.FINE_MAX_X, 2.0, 0.075),
    ]
    return splitter_mesh.build_mesh(hd, path, hasPlate=True)


def write_mean_flow(vtu, xc, yc, path):
    """DNS time-mean -> FELiCS point cloud, shifted and scaled to D = U = 1."""
    import h5py
    import pyvista
    grid = pyvista.read(vtu)
    p = grid.points
    plane = p[:, 2] == p[:, 2].min()
    u = grid.point_data["UMean"][plane]
    with h5py.File(path, "w") as f:
        f.create_dataset("/MeanFlow/x", data=((p[plane, 0] - xc) / D).astype(np.float64))
        f.create_dataset("/MeanFlow/y", data=((p[plane, 1] - yc) / D).astype(np.float64))
        f.create_dataset("/MeanFlow/ux", data=u[:, 0].astype(np.float64))
        f.create_dataset("/MeanFlow/uy", data=u[:, 1].astype(np.float64))
        f.create_dataset("/MeanFlow/p", data=grid.point_data["pMean"][plane].astype(np.float64))
    return int(plane.sum())


def make(name):
    hd, xc, yc, x0, x1, y0, y1, period = CASES[name]
    vtu = os.path.join(DNS, name, "timeAverage", f"{name}_timeAverage.vtu")
    case = os.path.join(HERE, name)
    os.makedirs(case, exist_ok=True)
    nodes = build_mesh(hd, xc, yc, x0, x1, y0, y1, os.path.join(case, "mesh.msh"))
    npts = write_mean_flow(vtu, xc, yc, os.path.join(case, "mean_flow_for_FELiCS.fel"))
    st = D / (1.0 * period)
    w = 2.0 * np.pi * st
    guesses = ["%.4f+0.0000j" % w, "%.4f+0.0300j" % (0.9 * w), "0.6000+0.0500j"]
    cyl.write_json(os.path.join(case, "bc_modal.json"), BOUNDARY_CONDITIONS_MODAL)
    s = felics_settings("Modal", "bc_modal.json", "mesh.msh", "mean_flow_for_FELiCS.fel",
                        "output_dir", guesses, NUMBER_OF_SOLUTIONS)
    s["Case"]["MolVisc"] = 1.0 / REYNOLDS
    cyl.write_json(os.path.join(case, "modal.json"), s)
    print(f"{name}: h/D={hd}  mesh {nodes} nodes  mean {npts} pts  DNS St={st:.4f}  "
          f"guesses {guesses} -> {case}", flush=True)


if __name__ == "__main__":
    for n in (sys.argv[1:] or list(CASES)):
        make(n)
