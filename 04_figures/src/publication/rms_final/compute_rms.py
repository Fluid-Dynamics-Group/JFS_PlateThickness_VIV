#!/usr/bin/env python3
"""Compute the RMS velocity field for every rigid thickness case.

The wake panels of the earlier figure were composited from Tecplot screenshots,
each at its own zoom.  Here the fields are recomputed from the OpenFOAM
snapshots instead, so every case is resampled onto ONE Cartesian grid in
(x/D, y/D) with the cylinder centre at the origin -- the cylinder and the plate
then come out at exactly the same scale in every panel, by construction rather
than by calibration.

    u_rms = sqrt( < (u - <u>)^2 + (v - <v>)^2 > )

non-dimensionalised by the free-stream speed (U_inf = 1 in these cases) and
averaged over the last T_WIN time units of each run, which is where every case
has settled into its final state.  "Settled" means different things across the
sweep and that is the physics the figure is for: t/D < 0.3 and t/D >= 1.0 are
globally unstable and reach a saturated limit cycle, while 0.3 <= t/D <= 0.7
are stable and their fluctuations decay to zero -- the same banding as panel
(a) of critical_points_vs_thickness.

Geometry is NOT the same in every case and must not be assumed.  Nine of the
ten cases were meshed with

    cylinder centre  (x, y) = (0.2, 0.2)
    diameter         D      = 0.1
    plate tip        x      = 0.6      ->  x/D = 4

but the t/D = 1 case was transformPoints-translated after meshing and sits at
the origin instead -- obstacle patch bbox x [-0.05, 0.40], y [-0.05, 0.05], the
same body, just moved by (-0.2, -0.2).  This is the same case and the same
translation the published vorticity panel uses (vorticity_final/
make_fullD_panel.py).  Every centre below was read back off that case's own
`obstacle`/`flap` patch, so the shift is applied per case rather than assumed;
getting it wrong puts the whole wake 1.5D upstream and 2D low in the panel.

The interpolation frame is deliberately wider than any frame the figure is
likely to want, so the panels can be cropped at plot time without recomputing.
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
from scipy.interpolate import LinearNDInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "rms_data")
os.makedirs(OUT, exist_ok=True)

E2 = P("/media/iman/Expansion2/thickness_analysis")
E3 = P("/media/iman/Expansion3/ubuntu_system")
LOC = P("/home/iman/thickness_analysis/New_anlysis_new_mesh")

# tag -> (case directory, plate thickness in diameters, cylinder centre x, y)
#
# These are the unsteady runs.  Anything ending _simplefoam / _simpleFoam is a
# steady SIMPLE solve and carries no fluctuation at all, so it is not used.
#
# t/D = 1 is NOT New_anlysis_new_mesh/full_D.  That mesh carries a different
# body -- a flat-nosed rectangle running x [0, 0.35], i.e. no cylinder head and
# a tip at x/D = 3 -- so it is neither the geometry of the other nine cases nor
# the one behind the published vorticity panel.  full_cylinder_head is: 180000
# cells and a 660-face obstacle patch, matching fullD_t79.8.vtu exactly.
CASES = {
    "thin":   (f"{E2}/thickness_analysis/force_element/thin_RMS", 0.0,   0.2, 0.2),
    "0.1D":   (f"{E2}/force_element/0.1D",                        0.1,   0.2, 0.2),
    "0.2D":   (f"{E2}/force_element/0.2D",                        0.2,   0.2, 0.2),
    "0.3D":   (f"{E2}/force_element/0.3_rms",                     0.3,   0.2, 0.2),
    "0.4D":   (f"{E2}/force_element/0.4D",                        0.4,   0.2, 0.2),
    "0.5D":   (f"{E2}/thickness_analysis/force_element/0.5d-rms",  0.5,  0.2, 0.2),
    "0.6D":   (f"{E2}/thickness_analysis/force_element/0.6D",      0.6,  0.2, 0.2),
    "0.7D":   (f"{E3}/0.7D",                                       0.7,  0.2, 0.2),
    "0.775D": (f"{E3}/0.775D",                                     0.775, 0.2, 0.2),
    "D":      (P("/media/iman/Expansion3/full_cylinder_head"),        1.0,   0.0, 0.0),
}

DIA = 0.1                            # cylinder diameter, mesh units
X_TIP_D = 4.0                        # plate tip, in diameters from the centre

# Interpolation frame, in diameters -- wider than the figure needs on purpose.
XL, XR = -2.00, 30.00
YB, YT = -5.00, 5.00
NX, NY = 2000, 640

T_WIN = 5.0                          # time units averaged, from the end of the run
NMAX = 150                           # cap on snapshots (long runs get subsampled)


def time_dirs(case):
    """Sorted numeric time directories of a case that actually carry U."""
    out = []
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        p = os.path.join(case, d)
        if os.path.isfile(os.path.join(p, "U")) or \
           os.path.isfile(os.path.join(p, "U.gz")):
            out.append((t, d))
    out.sort()
    return out


def body_mask(XD, YD, t_over_D):
    """True inside the solid: the cylinder, plus the plate when it has one.

    The thin plate has no resolvable thickness, so it masks nothing -- it shows
    up in the field itself as the line the two shear layers straddle.
    """
    inside = (XD ** 2 + YD ** 2) <= 0.25 + 1e-9            # cylinder, radius D/2
    if t_over_D > 0:
        half = t_over_D / 2.0
        plate = (XD >= 0.0) & (XD <= X_TIP_D) & (np.abs(YD) <= half)
        inside |= plate
    return inside


def check_geometry(case, tag, xc, yc, t_over_D):
    """Assert the body really is where the table says it is.

    The t/D = 1 case sits at the origin and the other nine at (0.2, 0.2); a
    silent mismatch here is invisible in the .npz and only shows up in the
    figure as a wake in the wrong half of the panel, so it is checked rather
    than trusted.  Returns the body-patch bbox in diameters for the log.
    """
    names = []
    bnd = os.path.join(case, "constant", "polyMesh", "boundary")
    if os.path.isfile(bnd):
        names = re.findall(r"^\s{4}(\w+)$", open(bnd).read(), re.M)
    patches = [p for p in ("obstacle", "cylinder", "flap") if p in names]
    if not patches:
        print(f"[{tag}] WARNING: no body patch found, geometry unchecked")
        return None

    lo = np.array([np.inf, np.inf])
    hi = -lo
    for p in patches:
        bx, by, _ = fluidfoam.readmesh(case, boundary=p, verbose=False)
        lo = np.minimum(lo, [bx.min(), by.min()])
        hi = np.maximum(hi, [bx.max(), by.max()])
    lo = (lo - [xc, yc]) / DIA
    hi = (hi - [xc, yc]) / DIA

    # Face centres, so the nose sits at -0.5, the tip at X_TIP_D and the top of
    # the cylinder at +0.5 exactly -- the cylinder sets the y extent for every
    # case, since no plate here is thicker than D.
    bad = (abs(lo[0] + 0.5) > 0.05 or abs(hi[0] - X_TIP_D) > 0.05 or
           abs(max(-lo[1], hi[1]) - 0.5) > 0.05)
    tap = "/".join(patches)
    msg = (f"[{tag}] body patch {tap}: x/D [{lo[0]:.3f}, {hi[0]:.3f}]  "
           f"y/D [{lo[1]:.3f}, {hi[1]:.3f}]")
    if bad:
        raise RuntimeError(msg + "  <-- does not match centre "
                           f"({xc}, {yc}) with t/D = {t_over_D}")
    print(msg, flush=True)
    return lo, hi


def run_case(tag):
    case, t_over_D, XC, YC = CASES[tag]
    check_geometry(case, tag, XC, YC, t_over_D)
    times = time_dirs(case)
    if not times:
        raise RuntimeError(f"{tag}: no time directories with U in {case}")

    t_end = times[-1][0]
    use = [(t, d) for t, d in times if t >= t_end - T_WIN]
    if len(use) > NMAX:                          # thin out, keeping both ends
        use = use[:: int(np.ceil(len(use) / NMAX))]
    print(f"[{tag}] {len(times)} snapshots available, averaging "
          f"t = {use[0][0]:g} .. {use[-1][0]:g} ({len(use)} fields)", flush=True)

    x, y, _ = fluidfoam.readmesh(case, verbose=False)
    ncell = len(x)

    # Only cells that can land in the frame are ever needed; carrying the whole
    # 20D x 70D domain into the triangulation is what makes this slow.
    XDc = (x - XC) / DIA
    YDc = (y - YC) / DIA
    keep = (XDc > XL - 0.5) & (XDc < XR + 0.5) & \
           (YDc > YB - 0.5) & (YDc < YT + 0.5)

    n = int(keep.sum())
    s1u = np.zeros(n); s1v = np.zeros(n)
    s2u = np.zeros(n); s2v = np.zeros(n)
    m = 0
    for k, (_, d) in enumerate(use):
        U = fluidfoam.readvector(case, d, "U", verbose=False)
        if U.shape[1] != ncell:                  # a uniform-field write, skip it
            continue
        u, v = U[0][keep], U[1][keep]
        s1u += u; s1v += v
        s2u += u * u; s2v += v * v
        m += 1
        if (k + 1) % 50 == 0:
            print(f"    {k + 1}/{len(use)}", flush=True)
    if m < 5:
        raise RuntimeError(f"{tag}: only {m} usable snapshots")

    var = np.maximum(s2u / m - (s1u / m) ** 2, 0.0) + \
          np.maximum(s2v / m - (s1v / m) ** 2, 0.0)
    urms = np.sqrt(var)

    gx = np.linspace(XL, XR, NX)
    gy = np.linspace(YB, YT, NY)
    GX, GY = np.meshgrid(gx, gy)
    F = LinearNDInterpolator(np.column_stack([XDc[keep], YDc[keep]]), urms)
    G = F(GX, GY)

    mask = body_mask(GX, GY, t_over_D)
    G[mask] = np.nan

    np.savez_compressed(
        os.path.join(OUT, f"{tag}.npz"),
        urms=G.astype(np.float32), mask=mask,
        gx=gx, gy=gy, t_over_D=t_over_D,
        t_start=use[0][0], t_end=use[-1][0], n_snap=m,
        case=case, xc=XC, yc=YC)          # provenance: which case, which origin
    print(f"[{tag}] done: u_rms max = {np.nanmax(G):.4f}  "
          f"(99th pct {np.nanpercentile(G, 99):.4f})", flush=True)


if __name__ == "__main__":
    tags = sys.argv[1:] or list(CASES)
    for t in tags:
        try:
            run_case(t)
        except Exception as e:
            print(f"[{t}] FAILED: {type(e).__name__}: {e}", flush=True)
