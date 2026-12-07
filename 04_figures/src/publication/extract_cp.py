#!/usr/bin/env python3
"""
Extract the surface pressure coefficient Cp(s/D) for every thickness case.

Sampling policy (this is the part that has to be defensible):

  * Cp is a TIME MEAN over an integer number of shedding periods at the end of
    each run, not a snapshot.  The cases have wildly different shedding periods
    (T = 0.66 s for the plate cases, 5.0 s for the bare cylinder), so a common
    wall-clock sample time would compare different phases of different cycles.
    Averaging over whole periods removes the phase entirely, so every case is
    compared in the same state: saturated, cycle-averaged.  It also matches the
    reference figure, which marks mean-flow reattachment points.
  * The fluctuating coefficient Cp' = rms of Cp about that mean is taken over
    the SAME snapshots, so the mean and rms panels describe one window.
  * Cases with no shedding (0.3D-0.7D) are steady, so their "mean" is just the
    converged field; we still average the last 1 s to damp residual transients.

Normalisation (the other trap):

  * p is kinematic in every case (dimensions [0 2 -2]) and U = 1 at every inlet,
    so Cp = (p - p_inf) / (0.5 U^2) = 2 (p - p_inf).
  * p_inf IS NOT ZERO.  Each case pins p = 0 at its OUTLET, so the body's drag
    sets the upstream level and the free-stream pressure differs from case to
    case: inlet p-bar runs from +0.027 (0.3D, cyl) to +0.149 (0.4D).  Taking
    p_inf = 0 would shift Cp by up to 0.24 between cases and wreck the
    comparison -- stagnation Cp came out 1.09 to 1.28 instead of ~1.  p_inf is
    therefore the area-weighted mean p over the INLET patch of that case, at
    the same instant, which collapses every stagnation point onto Cp ~ 1.0.
  * Wall p is zeroGradient in every case, so p_wall = p of the owner cell.
  * D IS NOT THE SAME IN EVERY CASE.  The plate cases have the cylinder patch
    on x,y in [0.15,0.25] -> D = 0.1, centre (0.2,0.2).  cylinder_Re150 has it
    on [-0.5,0.5] -> D = 1.0, centre (0,0), with nu scaled by 10 to keep
    Re = 150.  D is therefore measured per case from the patch, never assumed.

Arc-length coordinate s/D, matching the reference figure:

    s = 0 at the upstream stagnation point, running back along the cylinder,
    then along the plate.  Cylinder: s = R (pi - theta), so s/D goes 0 -> pi/2
    = 1.5708 at the rear.  Plate: s continues from where the plate meets the
    circle.  Upper and lower surfaces are split by y vs the cylinder centre.

    s is ARC LENGTH, not streamwise distance: front-to-rear is 1D in x but
    pi/2 = 1.571 D around the semicircle.  With a 3.5D plate the axis therefore
    ends at 1.5708 + 3.5 = 5.0708 -- it is not a 5D plate.

    The junction is NOT at pi/2 for a thick plate: the flat face meets the
    circle at theta_j = arcsin(half_t/R) = arcsin(t/D) ahead of the rear point,
    so s_join/D = (pi - arcsin(t/D))/2 -- 1.567 (thin) down to 1.131 (0.775D).
    That is what s_join below computes, per case, from the fitted R and half_t.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os
import sys
import glob
import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, OUT)
import foamreader as fr

CASES = [
    ("thin",   P("/media/iman/Expansion/thickness_analysis/thickness_analysis/force_element/thin_RMS")),
    ("cyl",    P("/media/iman/Expansion3/ubuntu_system/cylinder_Re150")),
    ("0.1D",   P("/media/iman/Expansion/thickness_analysis/force_element/0.1D")),
    ("0.2D",   P("/media/iman/Expansion/thickness_analysis/force_element/0.2D")),
    ("0.3D",   P("/home/iman/thickness_analysis/New_anlysis_new_mesh/0.3D")),
    ("0.4D",   P("/home/iman/thickness_analysis/New_anlysis_new_mesh/0.4D")),
    ("0.5D",   P("/home/iman/thickness_analysis/New_anlysis_new_mesh/0.5D")),
    ("0.6D",   P("/home/iman/thickness_analysis/New_anlysis_new_mesh/0.6D")),
    ("0.7D",   P("/home/iman/thickness_analysis/New_anlysis_new_mesh/0.7D")),
    ("0.775D", P("/media/iman/Expansion3/ubuntu_system/0.775D")),
]

# The three external drives are all labelled "Expansion", so which one mounts as
# /media/iman/Expansion vs Expansion2 depends on plug-in order.  Resolve a
# missing /media/iman/Expansion/... path against the other mount names.
def _resolve(path):
    if os.path.isdir(path) or not path.startswith(P("/media/iman/Expansion/")):
        return path
    rest = path[len(P("/media/iman/Expansion/")):]
    for m in ("Expansion1", "Expansion2"):
        alt = os.path.join(P("/media/iman"), m, rest)
        if os.path.isdir(alt):
            return alt
    return path


CASES = [(n, _resolve(p)) for n, p in CASES]

# CP_SET=slip selects the all-slip-wall sweep instead (the default set above
# mixes no-slip and slip channel walls -- see plot_cp_avg_vs_thickness.py).
# New slip runs are read from Expansion3 once the queue has copied them there,
# from the local run directory before that.  Output files get SUFFIX.
CP_SET = os.environ.get("CP_SET", "")
SUFFIX = "_slip" if CP_SET == "slip" else ""
if CP_SET == "slip":
    _E3 = P("/media/iman/Expansion2/ubuntu_system/slip_wall_thickness")
    _RUN = P("/home/iman/slip_wall_thickness_runs")

    def _slip(n):
        e = os.path.join(_E3, n)
        return e if os.path.isdir(os.path.join(e, "constant")) else os.path.join(_RUN, n)

    _orig = dict(CASES)
    CASES = [(n, _orig[n] if n in ("cyl", "0.3D", "0.775D") else _slip(n))
             for n, _ in CASES]
    # 0.7D: reconstructPar failed on the full root disk; p and U for the last
    # window were reconstructed into a symlinked copy on /media/iman/data.
    _R07 = P("/media/iman/data/cp_slip_0.7D_recon")
    if os.path.isdir(os.path.join(_R07, "115")):
        CASES = [(n, _R07 if n == "0.7D" else p) for n, p in CASES]

# time at which each slip run was switched from no-slip walls; the shedding
# frequency is estimated from the slip part of the lift signal only
SLIP_START = {"thin": 14.3, "0.1D": 35.0, "0.2D": 150.0, "0.3D": 13.1,
              "0.4D": 15.0, "0.5D": 15.0, "0.6D": 15.0, "0.7D": 15.0}

# cyl and 0.775D were slip-walled in the original set already; if their drive is
# not mounted, the slip set reuses their records from the default cp_data.npz
REUSE = ("cyl", "0.775D")

MIN_PERIODS = 6          # target number of whole shedding periods to average
STEADY_CL_AMP = 5e-3     # below this Cl amplitude the case counts as steady
STEADY_WINDOW = 1.0      # seconds averaged for a steady case


# --------------------------------------------------------------------------
# time directories
# --------------------------------------------------------------------------
def time_dirs(case):
    ts = []
    for d in os.listdir(case):
        try:
            v = float(d)
        except ValueError:
            continue
        if os.path.isdir(os.path.join(case, d)) and os.path.exists(os.path.join(case, d, "p")):
            ts.append((v, d))
    ts.sort()
    return ts


# --------------------------------------------------------------------------
# lift signal -> shedding frequency
# --------------------------------------------------------------------------
def lift_signal(case):
    """Concatenate every forceCoeff coefficient*.dat, dedupe by time."""
    pats = glob.glob(os.path.join(case, "postProcessing", "forceCoeff*", "*", "coefficient*.dat"))
    pats += glob.glob(os.path.join(case, "postProcessing", "forces*", "*", "coefficient*.dat"))
    rows = []
    for p in pats:
        icl = None
        with open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    if "Cl" in line and "Time" in line:
                        cols = line.lstrip("#").split()
                        if "Cl" in cols:
                            icl = cols.index("Cl")
                    continue
                v = line.split()
                if icl is not None and len(v) > icl:
                    rows.append((float(v[0]), float(v[icl])))
    if not rows:
        return None, None
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(a[:, 0], return_index=True)
    a = a[keep]
    return a[:, 0], a[:, 1]


def shedding(case, t_end, t_min=0.0):
    """Frequency and amplitude of Cl over the last part of the run."""
    t, cl = lift_signal(case)
    if t is None:
        return None, 0.0
    m = (t >= max(0.5 * t_end, t_min)) & (t <= t_end)
    t, cl = t[m], cl[m]
    if len(t) < 64:
        return None, 0.0
    amp = 0.5 * (np.percentile(cl, 99) - np.percentile(cl, 1))
    if amp < STEADY_CL_AMP:
        return None, amp
    # uniform resample -> FFT peak
    ti = np.linspace(t[0], t[-1], len(t))
    ci = np.interp(ti, t, cl)
    ci = ci - ci.mean()
    dt = ti[1] - ti[0]
    sp = np.abs(np.fft.rfft(ci * np.hanning(len(ci))))
    fr_ = np.fft.rfftfreq(len(ci), dt)
    sp[0] = 0.0
    k = int(np.argmax(sp))
    # parabolic refinement of the peak
    if 0 < k < len(sp) - 1:
        a_, b_, c_ = sp[k - 1], sp[k], sp[k + 1]
        d = 0.5 * (a_ - c_) / (a_ - 2 * b_ + c_) if (a_ - 2 * b_ + c_) else 0.0
        f = (k + d) * (fr_[1] - fr_[0])
    else:
        f = fr_[k]
    return float(f), float(amp)


# --------------------------------------------------------------------------
# geometry -> s/D
# --------------------------------------------------------------------------
def build_geometry(case):
    pts = fr.read_points(case)
    offs, verts = fr.read_faces(case)
    own = fr.read_owner(case)
    bnd = fr.read_boundary(case)

    nf, sf, _ = bnd["cylinder"]
    cyl_ids = np.arange(sf, sf + nf)
    cfc = fr.face_centres(pts, offs, verts, cyl_ids)

    # D and centre measured from the patch itself -- never assumed.  A bounding
    # box will NOT do: on the thick-plate cases the plate covers the rear of the
    # cylinder patch, so the visible x-extent shrinks and a box estimate inflates
    # D by up to 14% (which then leaks into t/D and St).  Fit the circle instead:
    #   x^2 + y^2 = 2a x + 2b y + c   ->   centre (a,b), R = sqrt(c + a^2 + b^2)
    x, y = cfc[:, 0], cfc[:, 1]
    A = np.column_stack([2 * x, 2 * y, np.ones_like(x)])
    a, b, c = np.linalg.lstsq(A, x * x + y * y, rcond=None)[0]
    xc, yc = float(a), float(b)
    R = float(np.sqrt(c + a * a + b * b))
    D = 2.0 * R

    theta = np.arctan2(cfc[:, 1] - yc, cfc[:, 0] - xc)
    s_cyl = R * (np.pi - np.abs(theta))
    side_cyl = np.where(cfc[:, 1] >= yc, 1, -1)
    ids, s, side = [cyl_ids], [s_cyl], [side_cyl]

    half_t = 0.0
    if "flap" in bnd:
        nf, sf, _ = bnd["flap"]
        fids = np.arange(sf, sf + nf)
        ffc = fr.face_centres(pts, offs, verts, fids)
        nrm, area = fr.face_normals_areas(pts, offs, verts, fids)
        half_t = float(max(ffc[:, 1].max() - yc, yc - ffc[:, 1].min()))
        # drop the blunt trailing tip (normal dominated by x) -- it is a single
        # vertical line at constant s and would fold the curve back on itself
        nx = np.abs(nrm[:, 0]) / np.maximum(np.linalg.norm(nrm, axis=1), 1e-30)
        keep = nx < 0.5
        fids, ffc = fids[keep], ffc[keep]
        # arc length at which the plate leaves the circle
        th_j = np.arcsin(np.clip(half_t / R, -1.0, 1.0))
        s_join = R * (np.pi - th_j)
        x_join = xc + R * np.cos(th_j)
        s_fl = s_join + (ffc[:, 0] - x_join)
        side_fl = np.where(ffc[:, 1] >= yc, 1, -1)
        ids.append(fids)
        s.append(s_fl)
        side.append(side_fl)

    # free-stream reference: area-weighted mean p over the inlet patch
    nf, sf, _ = bnd["inlet"]
    in_ids = np.arange(sf, sf + nf)
    _, in_area = fr.face_normals_areas(pts, offs, verts, in_ids)

    return dict(
        ids=np.concatenate(ids), s=np.concatenate(s), side=np.concatenate(side),
        own=own, D=D, R=R, xc=xc, yc=yc, half_t=half_t,
        in_own=own[in_ids], in_w=in_area / in_area.sum(),
    )


# --------------------------------------------------------------------------
def main():
    results = {}
    for name, case in CASES:
        if not os.path.isdir(case):
            if CP_SET == "slip" and name in REUSE:
                old = np.load(os.path.join(OUT, "cp_data.npz"))
                results[name] = {k.split("__", 1)[1]: old[k] for k in old.files
                                 if k.startswith(name + "__")}
                print(f"{name:8s} drive not mounted -> reused from cp_data.npz "
                      f"(already slip-walled)")
                continue
            print(f"{name:8s} MISSING {case}")
            continue
        ts = time_dirs(case)
        if not ts:
            print(f"{name:8s} no time dirs with p")
            continue
        t_end = ts[-1][0]
        t_min = SLIP_START.get(name, 0.0) if CP_SET == "slip" else 0.0
        f, amp = shedding(case, t_end, t_min)

        if f:
            T = 1.0 / f
            span = MIN_PERIODS * T
            t_lo = max(0.5 * t_end, t_min)
            if t_end - span < t_lo:                   # keep inside the saturated part
                span = np.floor((t_end - t_lo) / T) * T
            t0 = t_end - span
            regime = "shedding"
        else:
            T = np.nan
            t0 = t_end - STEADY_WINDOW
            regime = "steady"

        sel = [(v, d) for v, d in ts if v >= t0 - 1e-9]
        geo = build_geometry(case)
        own_of_face = geo["own"][geo["ids"]]

        # Cp = 2 (p_wall - p_inf), U = 1; p_inf re-evaluated every snapshot so the
        # free-stream level is removed before, not after, the time average.
        # Cp' (rms) comes from the same snapshots: sqrt(<Cp^2> - <Cp>^2).
        acc = np.zeros(len(geo["ids"]))
        acc2 = np.zeros(len(geo["ids"]))
        pinf_acc = 0.0
        n = 0
        for v, d in sel:
            p = fr.read_volscalar_internal(case, d)
            pinf = float(np.dot(p[geo["in_own"]], geo["in_w"]))
            c = 2.0 * (p[own_of_face] - pinf)
            acc += c
            acc2 += c * c
            pinf_acc += pinf
            n += 1
        cp = acc / n
        cp_rms = np.sqrt(np.maximum(acc2 / n - cp * cp, 0.0))
        p_inf = pinf_acc / n

        results[name] = dict(
            s_over_D=geo["s"] / geo["D"], cp=cp, cp_rms=cp_rms, side=geo["side"],
            D=geo["D"], t_over_D=2.0 * geo["half_t"] / geo["D"],
            f=f if f else np.nan, T=T, St=(f * geo["D"] if f else np.nan),
            cl_amp=amp, regime=regime, t0=t0, t1=t_end, nsnap=n, p_inf=p_inf,
        )
        r = results[name]
        print(f"{name:8s} D={geo['D']:.5f} t/D={r['t_over_D']:.4f} {regime:8s} "
              f"f={r['f'] if f else float('nan'):.4f} St={r['St']:.4f} "
              f"win=[{t0:.2f},{t_end:.2f}] n={n:3d} p_inf={p_inf:+.4f} "
              f"Cp_stag={cp[np.argmin(geo['s'])]:+.3f} Cp_min={cp.min():+.3f} "
              f"Cp'_max={cp_rms.max():.4f}")

    np.savez_compressed(os.path.join(OUT, f"cp_data{SUFFIX}.npz"),
                        **{f"{k}__{f_}": v[f_] for k, v in results.items() for f_ in v})
    print("\nsaved", os.path.join(OUT, f"cp_data{SUFFIX}.npz"))


if __name__ == "__main__":
    main()
