#!/usr/bin/env python3
"""Status + stability criterion of the L/D = 5 boundary cases.

Per case: SLURM state, simulated time against the end time in parameters.json,
age of the last forces.dat write (to spot a frozen run), errors in the newest
driver log, mean C_D, and the stability number C_L,rms.

C_L,rms: lift coefficient from the OpenFOAM `forces` function object, 20 Hz
zero-phase low-pass, r.m.s. over the last 5 s of the record, never including
the start-up (t < T_SKIP).  Same definitions as release_tests/tools/check_case.py.
    C_L,rms <  5e-3   stable        C_L,rms >= 5e-3   unstable
The verdict is final when the run reaches its end time; before that it says
"so far".  The r.m.s. over the last 1 s alone shows where a short run is heading.
The line of each case is also written to <case>/stability.txt.

Run through ../check.sh (in the container, which passes the squeue table in
$SQUEUE_TABLE), or directly:  python3 tools/check_LD.py cases/h0p40_UP40_LD5 ...
"""
import glob, json, os, re, sys, time
import numpy as np
from scipy.signal import butter, filtfilt

D, U, RHO, SPAN = 0.1, 1.0, 1000.0, 0.01
QDYN = 2.0 / (RHO * U ** 2 * D * SPAN)
T_SKIP, WIN, THRESH = 5.0, 5.0, 5e-3     # fresh start from t = 0: skip 5 s start-up
STALL = 3600.0                            # running but forces.dat silent this long -> STALLED?
_NUM = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")
_ERR = re.compile(r"FOAM FATAL|Traceback|Error|Timed out waiting|nan\b|Floating point exception",
                  re.I)


def forces(case):
    rows, newest = [], 0.0
    for f in glob.glob(os.path.join(case, "CFD/postProcessing/forces/*/forces.dat")):
        newest = max(newest, os.path.getmtime(f))
        for ln in open(f, errors="ignore"):
            if ln.startswith("#"):
                continue
            n = [float(v) for v in _NUM.findall(ln)]
            if len(n) >= 13:                 # time, (pressure xyz) (viscous xyz) ...
                rows.append((n[0], n[1] + n[4], n[2] + n[5]))
    if not rows:
        return None
    a = np.array(rows); a = a[np.argsort(a[:, 0])]
    _, k = np.unique(a[:, 0], return_index=True); a = a[k]
    return a[:, 0], a[:, 1] * QDYN, a[:, 2] * QDYN, newest


def lowpass(t, y, fc=20.0):
    wn = fc / (0.5 / np.median(np.diff(t)))
    if not (0 < wn < 1) or len(y) < 40:
        return y
    b, a = butter(4, wn)
    return filtfilt(b, a, y)


def t_end(case):
    try:
        s = json.load(open(os.path.join(case, "parameters.json")))["settings"]
        return (s["timestep_start"] + s["number_of_timesteps"]) * s["delta_t"]
    except Exception:
        return float("nan")


def slurm(name):
    """(state, jobid, elapsed) of the newest job with this name, from $SQUEUE_TABLE."""
    for ln in os.environ.get("SQUEUE_TABLE", "").splitlines():
        p = ln.split()
        if len(p) >= 4 and p[0] == name:
            return p[2], p[1], p[3]
    return None


def last_error(case):
    logs = sorted(glob.glob(os.path.join(case, "run_*.log")), key=os.path.getmtime)
    errs = sorted(glob.glob(os.path.join(case, "slurm.*.err")), key=os.path.getmtime)
    for f in logs[-1:] + errs[-1:]:
        try:
            tail = open(f, errors="ignore").readlines()[-200:]
        except OSError:
            continue
        hit = [l.strip() for l in tail if _ERR.search(l)]
        if hit:
            return f"{os.path.basename(f)}: {hit[-1][:90]}"
    return ""


def age(s):
    return f"{s / 60:.0f} min" if s < 5400 else f"{s / 3600:.1f} h"


rows = []
for case in sys.argv[1:]:
    case = case.rstrip("/")
    name = os.path.basename(case)
    te = t_end(case)
    q = slurm(name)
    job = f"{q[0]:8s} {q[1]:>9s} {q[2]:>11s}" if q else f"{'-':8s} {'':>9s} {'':>11s}"
    f = forces(case)
    if f is None:
        line = f"{name:16s} {job}   not started (no forces.dat)"
        verdict = "NOT STARTED"
    else:
        t, cd, cl, newest = f
        cl = lowpass(t, cl)
        quiet = time.time() - newest
        prog = f"t = {t[-1]:6.2f}/{te:4.0f} s ({100 * t[-1] / te:3.0f}%)"
        done = t[-1] >= te - 1e-3
        if t[-1] <= T_SKIP + 1.0:
            res, verdict = "start-up, no verdict yet", "START-UP"
        else:
            m5 = t >= max(T_SKIP, t[-1] - WIN)
            m1 = t >= t[-1] - 1.0
            rms5, rms1 = float(np.std(cl[m5])), float(np.std(cl[m1]))
            verdict = "UNSTABLE" if rms5 >= THRESH else "STABLE"
            res = (f"C_D = {cd[m5].mean():.3f}  C_L,rms = {rms5:.2e} [1 s: {rms1:.2e}]"
                   f"  -> {verdict}{'' if done else ' (so far)'}")
        flag = ""
        if done:
            flag = "  DONE"
        elif q and q[0] == "RUNNING" and quiet > STALL:
            flag = f"  STALLED? (no output for {age(quiet)})"
        elif not q:
            flag = f"  NOT QUEUED (last output {age(quiet)} ago) -> ./submit.sh {name}"
        line = f"{name:16s} {job}   {prog}   {res}{flag}"
        with open(os.path.join(case, "stability.txt"), "w") as fh:
            fh.write(line + "\n# C_L,rms: 20 Hz low-passed lift r.m.s. over the last 5 s"
                     f" (t >= {T_SKIP:g} s); stable < 5e-3 <= unstable; final at t = {te:g} s\n")
    err = last_error(case)
    print(line + (f"\n{'':16s} !! {err}" if err and not (f and f[0][-1] >= te - 1e-3) else ""))
    rows.append(verdict)

if len(rows) > 1:
    print("\n" + "  ".join(f"{v}: {rows.count(v)}" for v in
                           ("UNSTABLE", "STABLE", "START-UP", "NOT STARTED") if rows.count(v)))
