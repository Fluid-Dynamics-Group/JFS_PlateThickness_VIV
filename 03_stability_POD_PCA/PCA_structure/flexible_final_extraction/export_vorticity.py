#!/usr/bin/env pvbatch
"""Export omega_z on a uniform grid, one instant per flexible case.

Run under pvbatch (ParaView's python), which is the only interpreter here that
can read the decomposed OpenFOAM case:

    pvbatch export_vorticity.py [tag ...]
    pvbatch export_vorticity.py UP5=50.0 UP15=42.0     # pin the instant [s]

The solver writes U and p only, so omega_z is computed with a Gradient filter,
exactly as make_t03d_vorticityZ_frames.py does for the flip-book.  The field is
then resampled onto ONE fixed (x, y) grid, common to every case, and written to
vort/<tag>.npz together with the validity mask that ResampleToImage produces.

That mask is the body: points that fall inside the cylinder or the flag have no
fluid cell to interpolate from, so they come back invalid.  Drawing its 0.5
contour gives the outline of the cylinder and of the deformed flag AT THAT
INSTANT, taken from the same deformed mesh as the flow field, with no separate
geometry export to keep in sync.

Which instant
-------------
The one where the flag tip is farthest from the centreline within the converged
tail of that case -- the choice Sahu, Furquan & Mittal (2019, figure 13) make --
read from shapes/<tag>.npz and snapped to the nearest written time directory.
For the cases that never leave the suppressed state the tip trace is flat and
the instant is effectively arbitrary, which is fine: so is their wake.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys

import numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from paraview.numpy_support import vtk_to_numpy

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "vort")
TUREK = P("/media/iman/data/coconut/examples/turek")
# UP5 and UP15 ran on (and were stopped on 2026-09-22 from) the Expansion3 disk;
# the copies under TUREK are stale at t ~ 37 s.
from drives import EXP as EXP3, UP30 as UP30_DIR, UP90_FIELDS as UP90_DIR   # noqa: E402

D = 0.1
XC, YC = 0.2, 0.2                 # cylinder centre [m]
T_REL, WIN = 4.0, 5.0             # release, converged tail

# the exported window, in diameters from the cylinder centre; generous, so the
# figure can be cropped without going back to ParaView
X0, X1 = -1.5, 20.0
Y0, Y1 = -4.0, 4.0
RES = 0.015                       # grid spacing [D]

CASES = {
    "UP5":   f"{EXP3}/openfoam2d_kratos_structure2d_t03d_UP5",
    "UP15":  f"{EXP3}/openfoam2d_kratos_structure2d_t03d_UP15",
    "UP25":  f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP25",
    "UP30":  UP30_DIR,
    "UP35":  f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP35",
    "UP50":  f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP50",
    "UP70":  f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP70",
    "UP100": f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP100",
    "UP90":  UP90_DIR,
    # U_p* = 25 thickness sweep (JFS Fig. 7), as extract_shapes.py
    "t01d":  f"{TUREK}/revised_reynolds/0.1D_seed_fe35",
    "t02d":  f"{TUREK}/revised_reynolds/0.2D_rampU",
}


def target_time(tag):
    """Instant of largest tip excursion in the converged tail [s]."""
    d = np.load(os.path.join(HERE, "shapes", f"{tag}.npz"))
    t, uy = d["t_tip"], d["uy_tip"]
    m = t >= max(T_REL, t[-1] - WIN)
    return float(t[m][np.argmax(np.abs(uy[m]))])


def export(tag, want=None):
    foam = os.path.join(CASES[tag], "CFD", "a.foam")
    r = OpenFOAMReader(FileName=foam)
    r.CaseType = "Decomposed Case"
    r.MeshRegions = ["internalMesh"]
    r.CellArrays = ["U", "p"]
    r.UpdatePipelineInformation()

    if want is None:
        want = target_time(tag)
    t = min(r.TimestepValues, key=lambda a: abs(a - want))

    g = Gradient(Input=r)
    g.ScalarArray = ["POINTS", "U"]
    g.ComputeGradient = 0
    g.ComputeVorticity = 1
    g.VorticityArrayName = "Vorticity"

    nx = int(round((X1 - X0) / RES)) + 1
    ny = int(round((Y1 - Y0) / RES)) + 1
    s = ResampleToImage(Input=g)
    s.UseInputBounds = 0
    s.SamplingBounds = [XC + X0 * D, XC + X1 * D,
                        YC + Y0 * D, YC + Y1 * D, 0.0, 0.0]
    s.SamplingDimensions = [nx, ny, 1]
    s.UpdatePipeline(t)

    img = sm.Fetch(s)
    pd = img.GetPointData()
    wz = vtk_to_numpy(pd.GetArray("Vorticity"))[:, 2].reshape(ny, nx)
    ok = vtk_to_numpy(pd.GetArray("vtkValidPointMask")).reshape(ny, nx)

    os.makedirs(OUT, exist_ok=True)
    np.savez_compressed(os.path.join(OUT, f"{tag}.npz"),
                        wz=wz.astype(np.float32), mask=ok.astype(np.uint8),
                        extent=np.array([X0, X1, Y0, Y1]), t=t, t_want=want)
    fluid = wz[ok > 0]
    print(f"{tag:6s} t={t:7.3f} (wanted {want:7.3f})  grid {nx}x{ny}  "
          f"body {100 * (1 - ok.mean()):.1f}%  "
          f"omega_z*D/U in [{fluid.min() * D:+.2f}, {fluid.max() * D:+.2f}]",
          flush=True)
    Delete(s); Delete(g); Delete(r)


# "tag" uses target_time(); "tag=T" pins the instant to T seconds, for when
# shapes/<tag>.npz predates the end of the run
for arg in (sys.argv[1:] or list(CASES)):
    tag, _, t = arg.partition("=")
    export(tag, float(t) if t else None)
