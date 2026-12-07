#!/usr/bin/env python3
"""Pull the flexible-plate FSI records into one place, per case.

Two families of runs, and they answer different questions, so they are kept
apart everywhere downstream:

  CATEGORY 1 -- fixed U_p* = 25, three thicknesses (t/D = 0.1, 0.2, 0.3).
      The structural operating point is held constant and the geometry is
      varied, so this isolates what thickness does once the plate is allowed to
      move.  This is the family already described in Table 2 of the paper.

  CATEGORY 2 -- fixed t/D = 0.3, U_p* swept from 5 to 100.
      Geometry is frozen at the thickness that suppressed shedding in the rigid
      sweep and the modulus is varied instead (E = 6.390952e8 / U_p*^2), so
      this asks whether flexibility alone can undo the suppression, and at what
      compliance.

Two quantities come out of each case:

  tip motion   from the CoCoNuT record (case_results.pickle), interface_x /
               plateEnd_input, averaged over the nodes of the trailing-edge
               face.  Both components are kept: u_x is not negligible once the
               plate flaps, because a beam bending through a large angle pulls
               its tip upstream at twice the flapping frequency.

  loads        from the OpenFOAM `forces` function object, which integrates over
               (plateEnd plateBottom plateTop cylinder) -- the whole body, the
               same surface the rigid cases report.  With rhoInf = 1000 and the
               2D mesh span b = 0.01 m (z in [-0.005, 0.005], read off
               blockMeshDict, NOT the structural width in Table 2, which cancels
               out of f_n and never enters the fluid problem),

                   C_D = 2 F_x / (rho U^2 D b),   D = 0.1,  U = 1.

               Cross-check: this puts the near-rigid U_p* = 25, t/D = 0.3 case at
               mean C_D = 0.900 against 0.898 for the rigid t/D = 0.3 run, i.e.
               the normalisation is right to 0.2%.

The raw force signal MUST be filtered before any rms is taken.  At dt = 1e-4 on
a deforming mesh the per-step force carries broadband noise far larger than the
physical signal: on the U_p* = 25 record the raw C_L has std 2.9e-1 while the
median step-to-step jump is 3.0e-1, i.e. essentially all of that "fluctuation"
is dt-scale noise, and it collapses to 2.5e-4 -- the rigid-case level -- once
smoothed.  A zero-phase 4th-order Butterworth at F_CUT = 20 Hz is used.  That is
an order of magnitude above every physical frequency here (shedding ~1.7 Hz,
tip response 0.9-1.5 Hz) and two orders below the noise floor, so it removes the
noise without touching the signal.

Outputs, one per case, into series/:  t, u_x, u_y, C_D, C_L  (npz)
plus flexible_summary.csv with the windowed statistics.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import glob
import os
import re
import sys

import numpy as np
from scipy.signal import butter, filtfilt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "series")
os.makedirs(OUT, exist_ok=True)

TUREK = P("/media/iman/data/coconut/examples/turek")
from drives import UP30 as UP30_DIR, UP90 as UP90_DIR   # noqa: E402
RR = os.path.join(TUREK, "revised_reynolds")

D = 0.1                     # cylinder diameter [m]
U = 1.0                     # free-stream speed [m/s]
RHO = 1000.0                # rhoInf of the forces function object
SPAN = 0.01                 # 2D mesh span [m]
QDYN = 2.0 / (RHO * U ** 2 * D * SPAN)      # force [N] -> coefficient

F_CUT = 20.0                # Hz, force low-pass
T_RELEASE = 4.0             # s, inlet ramp and kick ramp both end here
WIN = 5.0                   # s, statistics window at the end of each record

# tag -> (directory, t/D, U_p*, category)
CASES = {
    # --- category 1: U_p* = 25, thickness varied -----------------------------
    "c1_t01d": (f"{RR}/0.1D_seed_fe35",                        0.1, 25, 1),
    "c1_t02d": (f"{RR}/0.2D_rampU",                            0.2, 25, 1),
    "c1_t03d": (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP25", 0.3, 25, 1),
    # --- category 2: t/D = 0.3, U_p* swept -----------------------------------
    "c2_UP5":   (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP5",   0.3, 5, 2),
    "c2_UP15":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP15",  0.3, 15, 2),
    "c2_UP25":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP25",  0.3, 25, 2),
    "c2_UP30":  (UP30_DIR,                                           0.3, 30, 2),
    "c2_UP35":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP35",  0.3, 35, 2),
    "c2_UP50":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP50",  0.3, 50, 2),
    "c2_UP70":  (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP70",  0.3, 70, 2),
    "c2_UP100": (f"{TUREK}/openfoam2d_kratos_structure2d_t03d_UP100", 0.3, 100, 2),
    # 2026-09-26: U_p* = 90 replaces 100 in the figures (runs on the NVMe to t = 40 s)
    "c2_UP90":  (UP90_DIR,                                           0.3, 90, 2),
}


def tip_history(case_dir):
    """(t, u_x, u_y) of the plate tip [s, m, m], or None if there is no record."""
    p = os.path.join(case_dir, "case_results.pickle")
    if not os.path.isfile(p):
        return None
    from coconut.examples.post_processing.post_processing import PostProcess
    pp = PostProcess(p)
    sub = pp.add_subset(interface="interface_x", model_part="plateEnd_input")
    ux = np.mean(sub.get_values("displacement", component="x"), axis=1)
    uy = np.mean(sub.get_values("displacement", component="y"), axis=1)
    return np.asarray(sub.get_all_times()), ux, uy


_NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def force_history(case_dir):
    """(t, C_D, C_L), pressure + viscous, over the whole body.

    A restarted run writes one directory per restart and the chunks overlap, so
    they are concatenated, sorted and de-duplicated on time rather than trusted
    in file order.
    """
    files = sorted(glob.glob(os.path.join(
        case_dir, "CFD", "postProcessing", "forces", "*", "forces.dat")))
    rows = []
    for f in files:
        with open(f) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                n = [float(v) for v in _NUM.findall(line)]
                if len(n) >= 13:                 # t + 2 force vectors + 2 moments
                    rows.append((n[0], n[1] + n[4], n[2] + n[5]))
    if not rows:
        return None
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(a[:, 0], return_index=True)
    a = a[keep]
    return a[:, 0], a[:, 1] * QDYN, a[:, 2] * QDYN


def lowpass(t, y, f_cut=F_CUT):
    """Zero-phase Butterworth.  Falls back to the raw signal if too short."""
    dt = np.median(np.diff(t))
    fs = 1.0 / dt
    wn = f_cut / (0.5 * fs)
    if not (0 < wn < 1) or len(y) < 40:
        return y
    b, a = butter(4, wn)
    return filtfilt(b, a, y)


def dominant_frequency(t, y):
    """Peak of the Hanning-windowed spectrum, mean removed [Hz]."""
    if len(t) < 64:
        return np.nan
    dt = np.median(np.diff(t))
    y = y - y.mean()
    spec = np.abs(np.fft.rfft(y * np.hanning(len(y))))
    frq = np.fft.rfftfreq(len(y), dt)
    spec[0] = 0.0
    return float(frq[np.argmax(spec)])


def stats(tag):
    case_dir, tD, up, cat = CASES[tag]
    if not os.path.isdir(case_dir):
        print(f"[{tag}] MISSING {case_dir}", flush=True)
        return None

    tip = tip_history(case_dir)
    fr = force_history(case_dir)
    if tip is None and fr is None:
        print(f"[{tag}] no record at all", flush=True)
        return None

    tt, ux, uy = tip if tip is not None else (np.array([]),) * 3
    tf, cd, cl = fr if fr is not None else (np.array([]),) * 3
    if len(tf):
        cd, cl = lowpass(tf, cd), lowpass(tf, cl)

    t_end = max(tt[-1] if len(tt) else 0.0, tf[-1] if len(tf) else 0.0)
    t0 = max(T_RELEASE, t_end - WIN)

    r = dict(tag=tag, t_over_D=tD, U_p_star=up, category=cat,
             t_end=t_end, win_t0=t0, win_t1=t_end)

    if len(tt):
        m = tt >= t0
        r["ux_mean_D"] = float(np.mean(ux[m]) / D)
        r["uy_mean_D"] = float(np.mean(uy[m]) / D)
        r["A_x_max_D"] = float(np.max(np.abs(ux[m] - np.mean(ux[m]))) / D)
        r["A_y_max_D"] = float(np.max(np.abs(uy[m] - np.mean(uy[m]))) / D)
        r["A_y_rms_D"] = float(np.std(uy[m]) / D)
        r["uy_absmax_D"] = float(np.max(np.abs(uy[m])) / D)
        r["f_tip_y"] = dominant_frequency(tt[m], uy[m])
        r["f_tip_x"] = dominant_frequency(tt[m], ux[m])
    if len(tf):
        m = tf >= t0
        r["CD_mean"] = float(np.mean(cd[m]))
        r["CD_rms"] = float(np.std(cd[m]))
        r["CL_mean"] = float(np.mean(cl[m]))
        r["CL_rms"] = float(np.std(cl[m]))
        r["f_CL"] = dominant_frequency(tf[m], cl[m])

    np.savez_compressed(os.path.join(OUT, f"{tag}.npz"),
                        t_tip=tt, ux=ux, uy=uy,
                        t_f=tf, cd=cd, cl=cl,
                        t_over_D=tD, U_p_star=up, category=cat,
                        case=case_dir)
    print(f"[{tag}] t/D={tD} U*={up} cat={cat}  t_end={t_end:.2f}  "
          f"A_y_max/D={r.get('A_y_max_D', float('nan')):.4g}  "
          f"f_tip={r.get('f_tip_y', float('nan')):.4g} Hz  "
          f"CD={r.get('CD_mean', float('nan')):.4g}  "
          f"CL_rms={r.get('CL_rms', float('nan')):.4g}", flush=True)
    return r


if __name__ == "__main__":
    tags = sys.argv[1:] or list(CASES)
    out = []
    for tag in tags:
        try:
            r = stats(tag)
            if r:
                out.append(r)
        except Exception as e:
            print(f"[{tag}] FAILED: {type(e).__name__}: {e}", flush=True)
    if out:
        # Merge into the existing table: a run for a few tags must not drop the
        # other stations' rows (it did, 2026-09-26).  Rows of the tags just
        # measured are replaced; the rest are kept as they were, in CASES order.
        path = os.path.join(HERE, "flexible_summary.csv")
        if os.path.isfile(path):
            import csv
            new = {r["tag"] for r in out}
            old = [r for r in csv.DictReader(open(path)) if r["tag"] not in new]
            order = list(CASES)
            out = sorted(old + out, key=lambda r: order.index(r["tag"])
                         if r["tag"] in order else len(order))
        keys = sorted({k for r in out for k in r})
        keys = ["tag", "category", "t_over_D", "U_p_star"] + \
               [k for k in keys if k not in ("tag", "category", "t_over_D",
                                             "U_p_star")]
        with open(path, "w") as fh:
            fh.write(",".join(keys) + "\n")
            for r in out:
                fh.write(",".join(f"{r.get(k, '')}" for k in keys) + "\n")
        print("wrote", path)
