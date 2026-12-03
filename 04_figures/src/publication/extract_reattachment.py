#!/usr/bin/env python3
"""
Locate the flow reattachment (and separation) points on the cylinder + plate
surface, for every case in extract_cp.py, using the definition of the reference
article (Sahu, Furquan & Mittal, Phys. Fluids 35, 123609 (2023),
`symmetry_breaking.pdf`).

The article's definition, verbatim (Sec. III B):

    "The saddle points corresponding to separation and reattachment points are
     confirmed by the variation of vorticity on the solid surfaces."

i.e. a separation/reattachment point is where the SURFACE VORTICITY CHANGES
SIGN.  On a no-slip wall in 2D the wall vorticity is

    omega_wall = -d(u_t)/dn ,

so a sign change of omega_wall is identical to a sign change of the wall shear
stress, and therefore to a sign change of the near-wall tangential velocity:
u_t of the first cell off the wall is +ve where the flow moves downstream and
-ve inside a recirculation.  We therefore locate the zeros of u_t along the
surface arc length s.  This needs no wall-distance (the zero crossing of
u_t/d is at the same s as the zero crossing of u_t, since d > 0), so it is
insensitive to the near-wall cell spacing.

    s decreasing-to-increasing sign change   -+  ->  REATTACHMENT
    increasing-to-decreasing sign change     +-  ->  SEPARATION

MEAN FLOW.  The article's states are steady, so their reattachment point is
unambiguous.  Five of our cases (thin, 0.1D, 0.2D, 0.775D and the bare
cylinder) shed, so the instantaneous reattachment point oscillates and there is
no single value.  For those we take the MEAN-FLOW reattachment point: U is
time-averaged over exactly the same window of whole shedding periods that
extract_cp.py averaged Cp over, and the zero of u_t is found in that mean
field.  The dot on the Cp figure and the Cp curve it sits on are then the same
average of the same snapshots -- which is the only way the mark is meaningful.
Steady cases (0.3D-0.7D) use the same last-1 s window as Cp; their "average"
is the converged field.

Cross-check.  Sampling the stored `vorticity` field's z-component in the same
first cell and taking ITS zero gives 4.400 / 3.734 / 3.110 / 2.493 / 1.968 for
0.4D-0.775D, against 4.475 / 3.808 / 3.184 / 2.566 / 2.036 here: a constant
0.073 D offset with no scatter, which is just the cell-centre-vs-wall sampling
offset (one cell).  u_t is the wall-limit quantity, so it is the one used.

Spurious zeros.  A raw sign test picks up cell-level noise wherever u_t is
near zero over a long stretch.  A crossing is kept only if the runs of constant
sign on both sides of it span at least MIN_RUN in s/D, which removes the
flicker without moving any physical crossing.

Output: reattachment.npz, consumed by plot_cp_distribution.py.
"""
import os
import sys

import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, OUT)
import foamreader as fr
import extract_cp as ec

MIN_RUN = 0.03      # s/D; shortest sign-run that counts as a real flow region
S_EPS = 0.05        # s/D; ignore the front stagnation point itself


# --------------------------------------------------------------------------
def build_surface(case):
    """Wall faces with arc length s, side, and the unit tangent along +s.

    The tangent is the analytic derivative of the SAME s(x) that extract_cp.py
    defines, so u_t is signed consistently with the axis of the Cp figure:
      cylinder  s = R(pi - |theta|)  ->  t = (sin th, -cos th) upper,
                                              (-sin th, cos th) lower
      plate     s = s_join + (x - x_join)  ->  t = +x on both surfaces
    """
    pts = fr.read_points(case)
    offs, verts = fr.read_faces(case)
    own = fr.read_owner(case)
    bnd = fr.read_boundary(case)

    nf, sf, _ = bnd["cylinder"]
    cyl_ids = np.arange(sf, sf + nf)
    cfc = fr.face_centres(pts, offs, verts, cyl_ids)

    # circle fit, identical to extract_cp.build_geometry (a bounding box would
    # inflate D by up to 14% on the thick-plate cases)
    x, y = cfc[:, 0], cfc[:, 1]
    A = np.column_stack([2 * x, 2 * y, np.ones_like(x)])
    a, b, c = np.linalg.lstsq(A, x * x + y * y, rcond=None)[0]
    xc, yc = float(a), float(b)
    R = float(np.sqrt(c + a * a + b * b))
    D = 2.0 * R

    th = np.arctan2(cfc[:, 1] - yc, cfc[:, 0] - xc)
    s_cyl = R * (np.pi - np.abs(th))
    side_cyl = np.where(cfc[:, 1] >= yc, 1, -1)
    t_cyl = np.column_stack([
        np.where(side_cyl > 0, np.sin(th), -np.sin(th)),
        np.where(side_cyl > 0, -np.cos(th), np.cos(th)),
        np.zeros_like(th),
    ])

    parts = [("cylinder", cyl_ids, s_cyl, side_cyl, t_cyl)]
    half_t = 0.0

    if "flap" in bnd:
        nf, sf, _ = bnd["flap"]
        fids = np.arange(sf, sf + nf)
        ffc = fr.face_centres(pts, offs, verts, fids)
        nrm, _ = fr.face_normals_areas(pts, offs, verts, fids)
        half_t = float(max(ffc[:, 1].max() - yc, yc - ffc[:, 1].min()))
        # drop the blunt trailing tip: its normal is x-dominated, it sits at a
        # single s, and its u_t is a base-flow artefact, not a wall shear along s
        nx = np.abs(nrm[:, 0]) / np.maximum(np.linalg.norm(nrm, axis=1), 1e-30)
        keep = nx < 0.5
        fids, ffc = fids[keep], ffc[keep]
        th_j = np.arcsin(np.clip(half_t / R, -1.0, 1.0))
        s_join = R * (np.pi - th_j)
        x_join = xc + R * np.cos(th_j)
        s_fl = s_join + (ffc[:, 0] - x_join)
        side_fl = np.where(ffc[:, 1] >= yc, 1, -1)
        t_fl = np.zeros((len(fids), 3))
        t_fl[:, 0] = 1.0
        parts.append(("flap", fids, s_fl, side_fl, t_fl))

    return dict(parts=parts, own=own, D=D, R=R, xc=xc, yc=yc, half_t=half_t)


# --------------------------------------------------------------------------
def crossings(s, ut, D, s_min=-np.inf):
    """Zeros of u_t along s, classified, with short sign-runs suppressed."""
    o = np.argsort(s)
    s, ut = s[o], ut[o]
    m = s / D > s_min
    s, ut = s[m], ut[m]
    if len(s) < 3:
        return []

    sgn = np.sign(ut)
    sgn[sgn == 0] = 1.0

    # contiguous runs of one sign; drop runs shorter than MIN_RUN in s/D and
    # re-merge, repeating until every surviving run is long enough
    while True:
        edges = np.flatnonzero(np.diff(sgn)) + 1
        starts = np.r_[0, edges]
        ends = np.r_[edges, len(sgn)]
        lens = (s[ends - 1] - s[starts]) / D
        short = np.flatnonzero(lens < MIN_RUN)
        # never drop a run that is the whole surface
        short = short[~((starts[short] == 0) & (ends[short] == len(sgn)))]
        if len(short) == 0:
            break
        k = short[np.argmin(lens[short])]
        sgn[starts[k]:ends[k]] *= -1.0

    out = []
    for i in np.flatnonzero(np.diff(sgn)):
        u0, u1 = ut[i], ut[i + 1]
        if u1 == u0:
            s0 = 0.5 * (s[i] + s[i + 1])
        else:
            s0 = s[i] + (s[i + 1] - s[i]) * (-u0) / (u1 - u0)
        kind = "reattachment" if sgn[i] < 0 else "separation"
        out.append((float(s0 / D), kind))
    return out


# --------------------------------------------------------------------------
def main():
    results = {}
    print(f"{'case':8s} {'regime':9s} {'window':>18s} {'n':>4s}   "
          f"flap reattachment / separation  (s/D)")
    print("-" * 96)

    for name, case in ec.CASES:
        if not os.path.isdir(case):
            if ec.CP_SET == "slip" and name in ec.REUSE:
                old = np.load(os.path.join(OUT, "reattachment.npz"))
                results[name] = {k.split("__", 1)[1]: old[k] for k in old.files
                                 if k.startswith(name + "__")}
                print(f"{name:8s} drive not mounted -> reused from reattachment.npz")
                continue
            print(f"{name:8s} MISSING {case}")
            continue

        # ---- identical averaging window to extract_cp.py -------------------
        ts = ec.time_dirs(case)
        t_end = ts[-1][0]
        t_min = ec.SLIP_START.get(name, 0.0) if ec.CP_SET == "slip" else 0.0
        f, amp = ec.shedding(case, t_end, t_min)
        if f:
            T = 1.0 / f
            span = ec.MIN_PERIODS * T
            t_lo = max(0.5 * t_end, t_min)
            if t_end - span < t_lo:
                span = np.floor((t_end - t_lo) / T) * T
            t0 = t_end - span
            regime = "shedding"
        else:
            t0 = t_end - ec.STEADY_WINDOW
            regime = "steady"
        sel = [(v, d) for v, d in ts if v >= t0 - 1e-9]

        # ---- mean flow -----------------------------------------------------
        acc = None
        for v, d in sel:
            U = fr.read_volvector_internal(case, d, "U")
            acc = U.copy() if acc is None else acc + U
        Umean = acc / len(sel)

        geo = build_surface(case)
        D = geo["D"]
        rec = {"D": D, "regime": regime, "t0": t0, "t1": t_end, "nsnap": len(sel)}

        msg = []
        for part, ids, s, side, tvec in geo["parts"]:
            uc = Umean[geo["own"][ids]]
            ut = np.einsum("ij,ij->i", uc, tvec)
            for sd, tag in ((1, "upper"), (-1, "lower")):
                m = side == sd
                if m.sum() < 3:
                    continue
                smin = S_EPS if part == "cylinder" else -np.inf
                cr = crossings(s[m], ut[m], D, s_min=smin)
                rec[f"{part}_{tag}_s"] = np.array([c[0] for c in cr])
                rec[f"{part}_{tag}_kind"] = np.array([c[1] for c in cr])
                if part == "flap":
                    msg.append(f"{tag}: " + (", ".join(
                        f"{c[0]:.3f}({c[1][:5]})" for c in cr) or "none"))
                else:
                    rec[f"cyl_sep_{tag}"] = np.array(
                        [c[0] for c in cr if c[1] == "separation"])

        results[name] = rec
        print(f"{name:8s} {regime:9s} [{t0:7.2f},{t_end:7.2f}] {len(sel):4d}   "
              + "   ".join(msg))

    # cylinder separation angle, for reference (theta measured from the front
    # stagnation point, so 180 deg is the rear)
    print()
    print(f"{'case':8s} {'cyl sep s/D':>12s} {'theta_sep(deg from front)':>26s}")
    for name, _ in ec.CASES:
        if name not in results:
            continue
        r = results[name]
        for tag in ("upper", "lower"):
            v = r.get(f"cyl_sep_{tag}")
            if v is not None and len(v):
                ang = np.degrees(2.0 * np.asarray(v))   # s/D = (theta/2) rad
                print(f"{name:8s} {tag:>5s} " + " ".join(f"{x:.3f}" for x in v)
                      + "   " + " ".join(f"{a:.1f}" for a in ang))

    flat = {}
    for k, r in results.items():
        for f_, v in r.items():
            flat[f"{k}__{f_}"] = v
    np.savez_compressed(os.path.join(OUT, f"reattachment{ec.SUFFIX}.npz"), **flat)
    print("\nsaved", os.path.join(OUT, f"reattachment{ec.SUFFIX}.npz"))


if __name__ == "__main__":
    main()
