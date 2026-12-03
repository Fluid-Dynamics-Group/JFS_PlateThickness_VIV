#!/usr/bin/env python3
"""Stability criterion of one or more cases, written to <case>/stability.txt.

The single number is C_L,rms: lift coefficient from the OpenFOAM `forces`
function object, 20 Hz zero-phase low-pass, r.m.s. over the last 5 s of the
record and only after the release at t = 4 s (same definitions as status.py
and publication/flexible_final/extract_flexible.py).
    C_L,rms <  5e-3   stable        C_L,rms >= 5e-3   unstable
The verdict is final at t = 20 s; before that it says "so far".  Also given is
the r.m.s. over the last 1 s alone: while a run is short the 5 s window still
holds the release transient, and the last second shows where it is heading.

Run through ../../check.sh (in the container), or from the package folder:
    python3 tools/check_case.py cases/h0p50_UP35 [cases/... ...]
"""
import glob, os, re, sys
import numpy as np
from scipy.signal import butter, filtfilt

# --- same as status.py
D, U, RHO, SPAN = 0.1, 1.0, 1000.0, 0.01
QDYN = 2.0 / (RHO * U ** 2 * D * SPAN)
T_RELEASE, WIN, THRESH, T_END = 4.0, 5.0, 5e-3, 20.0
_NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def forces(case):
    rows = []
    for f in glob.glob(os.path.join(case, "CFD/postProcessing/forces/*/forces.dat")):
        for ln in open(f):
            if ln.startswith("#"):
                continue
            n = [float(v) for v in _NUM.findall(ln)]
            if len(n) >= 13:
                rows.append((n[0], n[2] + n[5]))
    if not rows:
        return None
    a = np.array(rows); a = a[np.argsort(a[:, 0])]
    _, k = np.unique(a[:, 0], return_index=True); a = a[k]
    return a[:, 0], a[:, 1] * QDYN


def lowpass(t, y, fc=20.0):
    wn = fc / (0.5 / np.median(np.diff(t)))
    if not (0 < wn < 1) or len(y) < 40:
        return y
    b, a = butter(4, wn)
    return filtfilt(b, a, y)


for case in sys.argv[1:]:
    case = case.rstrip("/")
    name = os.path.basename(case)
    f = forces(case)
    if f is None:
        line = f"{name:14s} not started (no forces.dat)"
    else:
        t, cl = f
        cl = lowpass(t, cl)
        if t[-1] <= T_RELEASE + 1.0:
            line = f"{name:14s} t = {t[-1]:6.2f} s   before release, no verdict yet"
        else:
            m5 = t >= max(T_RELEASE, t[-1] - WIN)
            m1 = t >= t[-1] - 1.0
            rms5, rms1 = float(np.std(cl[m5])), float(np.std(cl[m1]))
            state = "UNSTABLE" if rms5 >= THRESH else "STABLE"
            done = t[-1] >= T_END - 1e-3
            line = (f"{name:14s} t = {t[-1]:6.2f} s   C_L,rms = {rms5:.2e}  -> {state}"
                    f"{'' if done else ' (so far)'}   [last 1 s: {rms1:.2e}]")
    print(line)
    if f is not None:
        with open(os.path.join(case, "stability.txt"), "w") as fh:
            fh.write(line + "\n"
                     "# C_L,rms: filtered lift r.m.s. over the last 5 s after t = 4 s;"
                     " stable < 5e-3 <= unstable; final at t = 20 s\n")
