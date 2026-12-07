"""Tip (x, y) histories of the pronghorn_boundary cases + a Connell & Yue (2007) style regime tag."""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import os, glob
import numpy as np
from scipy.signal import find_peaks

D = 0.1
PBH = P("/media/iman/Expansion/ubuntu_system/pronghorn_boundary")
SEARCH = [f"{PBH}/cases", f"{PBH}/new_cases_done", f"{PBH}/cluster_logs", P("/media/iman/data/local_runs")] + \
         sorted(glob.glob(f"{PBH}/tip_logs_*"))
T_REL = 4.0                      # the 1 mm kick is released at t = 4 s


def key(c):
    h, u = c[1:].split("_UP"); return float(h.replace("p", ".")), float(u.replace("p", "."))


def read(p):
    r = []
    for ln in open(p, errors="replace"):
        if ln.startswith("#"):
            continue
        f = ln.split("|")
        try:
            r.append((float(f[0]), float(f[1]), float(f[2])))
        except (ValueError, IndexError):
            pass
    a = np.array(r)
    if not len(a):
        return a
    a = a[np.argsort(a[:, 0], kind="stable")]
    keep = np.r_[np.diff(a[:, 0]) > 1e-9, True]          # restarts rewrite rows: keep the last copy
    return a[keep]


def cases():
    """{case: (t, X/D, Y/D, source)} with the longest record of each case"""
    best = {}
    for b in SEARCH:
        for p in glob.glob(f"{b}/h0p*_UP*/tip_displacement.log"):
            c = os.path.basename(os.path.dirname(p))
            if not c.replace("p", "").replace("h0", "").replace("_UP", "").replace(".", "").isdigit():
                continue                                   # e.g. h0p70_UP10_local_rerun
            a = read(p)
            if len(a) < 50:
                continue
            if c not in best or a[-1, 0] > best[c][0][-1]:
                best[c] = (a[:, 0], a[:, 1] * 1e-3 / D, a[:, 2] * 1e-3 / D, p)
    return dict(sorted(best.items(), key=lambda kv: key(kv[0])))


def regime(t, y):
    """Connell & Yue (2007) style tag from the cross-stream tip history after release (y in units of D):
    envelope growth per cycle from the prominent extrema of the last cycles, then cycle-to-cycle scatter
    of amplitude and period once the envelope is flat (period-1 limit cycle vs non-periodic)"""
    m = t > T_REL + 0.5
    t, y = t[m], y[m]
    if len(t) < 100:
        return dict(tag="too short", sigma=np.nan, gpc=np.nan, amp=np.nan, cv=np.nan, pcv=np.nan, f=np.nan)
    w = t > t[-1] - min(4.0, 0.5 * (t[-1] - t[0]))
    yw = y[w] - y[w].mean()
    pk, _ = find_peaks(y, prominence=0.15 * np.ptp(yw)); tr, _ = find_peaks(-y, prominence=0.15 * np.ptp(yw))
    ext = np.sort(np.r_[pk, tr])
    if len(ext) < 6:
        return dict(tag="no oscillation", sigma=np.nan, gpc=np.nan, amp=float(np.ptp(yw) / 2), cv=np.nan, pcv=np.nan, f=np.nan)
    A = 0.5 * np.abs(np.diff(y[ext]))                  # half peak-to-peak of each half cycle
    tA = 0.5 * (t[ext][1:] + t[ext][:-1])
    n = min(len(A), 10)
    sig = np.polyfit(tA[-n:], np.log(A[-n:] + 1e-12), 1)[0]   # envelope growth rate [1/s]
    per = np.diff(t[ext])[-n:] * 2
    f = 1 / np.mean(per)
    gpc = sig / f                                      # growth per cycle (ln A)
    cv = np.std(A[-n:]) / np.mean(A[-n:])
    pcv = np.std(per) / np.mean(per)
    amp = float(A[-n:].mean())
    if gpc > 0.03:
        tag = "growing (not saturated)"
    elif gpc < -0.03:
        tag = "decaying → fixed point"
    elif cv < 0.05 and pcv < 0.05:
        tag = "limit cycle (period 1)"
    else:
        tag = "saturated, non-periodic"
    return dict(tag=tag, sigma=float(sig), gpc=float(gpc), amp=amp, cv=float(cv), pcv=float(pcv), f=float(f))


if __name__ == "__main__":
    for c, (t, x, y, p) in cases().items():
        r = regime(t, y)
        print(f"{c:14s} t_end {t[-1]:6.2f}  A/D {r['amp']:.4f}  sigma {r['sigma']:+.3f}  cv {r['cv']:.3f}  "
              f"gpc {r['gpc']:+.3f}  pcv {r['pcv']:.3f}  f {r['f']:.2f}  x/D range {x.min():+.4f}..{x.max():+.4f}  {r['tag']}")
