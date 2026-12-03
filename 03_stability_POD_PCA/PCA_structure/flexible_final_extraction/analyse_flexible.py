#!/usr/bin/env python3
"""Turn the extracted series into the numbers the flexible section quotes.

Everything here reads series/*.npz written by extract_flexible.py; nothing
re-reads the case directories.

Growth rate
-----------
Category-2 cases (except U_p* = 25) are released at t = T_RELEASE = 4 s from a
prescribed tip deflection of KICK = 1e-3 m, so after release the tip rides the
least stable coupled mode,

    u_y(t) - u_y,inf  ~  A exp(sigma t) cos(2 pi f t + phi).

sigma is the slope of a straight line through log(envelope), the envelope taken
from the analytic signal.  sigma > 0 is flutter.  One window rule is applied to
every case -- from T_FIT0 = 7 s to whichever comes first of (record end - 1 s)
and the envelope reaching A_LIN = 0.2 D -- so that the fit never runs into the
saturated plateau and the sign of sigma stays comparable across the sweep.

Saturation
----------
A case is called saturated when the envelope over the last third of the record
changes by less than 10%; unsaturated cases are still growing when the run
stops and their amplitude is a lower bound, not a limit cycle.
"""
import glob
import os

import numpy as np
from scipy.signal import hilbert

HERE = os.path.dirname(os.path.abspath(__file__))
D = 0.1
T_RELEASE = 4.0
KICK = 1.0e-3
WIN = 5.0

ORDER = ["c1_t01d", "c1_t02d", "c1_t03d",
         "c2_UP5", "c2_UP15", "c2_UP25", "c2_UP30",
         "c2_UP35", "c2_UP50", "c2_UP70", "c2_UP90", "c2_UP100"]


def envelope(t, y):
    y = y - np.mean(y[-max(len(y) // 5, 1):])
    return np.abs(hilbert(y))


T_FIT0 = 7.0        # s, 3 s after release: the release transient has passed
A_LIN = 0.02        # m, 0.2 D -- above this the response is no longer linear


def growth_rate(t, y):
    """sigma [1/s] from log(envelope) over one window, applied to every case.

    The window starts at T_FIT0, three seconds after release, by which time the
    transient of the release itself has decayed in every case; it ends either
    one second before the record stops or when the envelope first reaches
    A_LIN = 0.2 D, whichever comes first, so the fit never runs into the
    saturated plateau.  The same rule is applied to stable and unstable cases,
    which is what makes the sign of sigma comparable across the sweep.

    Returns (nan, nan) if the envelope is already past A_LIN at T_FIT0, i.e. the
    case is unstable from release and has no resolvable linear stage.
    """
    e_all = envelope(t, y)
    k = max(int(0.25 / np.median(np.diff(t))), 1)
    e_all = np.convolve(e_all, np.ones(k) / k, mode="same")

    t_b = t[-1] - 1.0
    over = np.where((t > T_FIT0) & (e_all >= A_LIN))[0]
    if over.size:
        t_b = min(t_b, t[over[0]])
    if t_b <= T_FIT0 + 1.0:
        return np.nan, np.nan

    m = (t >= T_FIT0) & (t <= t_b) & (e_all > 0)
    if m.sum() < 200:
        return np.nan, np.nan
    p = np.polyfit(t[m], np.log(e_all[m]), 1)
    resid = np.log(e_all[m]) - np.polyval(p, t[m])
    r2 = 1.0 - np.var(resid) / np.var(np.log(e_all[m]))
    return float(p[0]), float(r2)


def dominant(t, y, pad=8):
    """Spectral peak [Hz], zero-padded and parabolically interpolated.

    A 5 s window resolves only 0.2 Hz, which is coarse against response
    frequencies of 0.8-1.7 Hz -- without this the reported frequencies land on
    multiples of the bin width and look quantised.  Padding does not add
    information, but interpolating the peak of a Hanning-windowed spectrum
    recovers the true line position to a fraction of a bin.
    """
    if len(t) < 64:
        return np.nan
    y = y - y.mean()
    n = len(y) * pad
    s = np.abs(np.fft.rfft(y * np.hanning(len(y)), n=n))
    f = np.fft.rfftfreq(n, np.median(np.diff(t)))
    s[0] = 0
    i = int(np.argmax(s))
    if 0 < i < len(s) - 1:                      # parabolic peak refinement
        a, b, c = s[i - 1], s[i], s[i + 1]
        den = a - 2 * b + c
        if den != 0:
            i = i + 0.5 * (a - c) / den
    return float(np.interp(i, np.arange(len(f)), f))


def freq_window(t):
    """Longest clean window for a frequency estimate: the last 10 s, but never
    starting before the release transient has gone."""
    return max(T_RELEASE + 4.0, t[-1] - 10.0)


rows = []
for tag in ORDER:
    p = os.path.join(HERE, "series", f"{tag}.npz")
    if not os.path.isfile(p):
        continue
    d = np.load(p, allow_pickle=True)
    t, ux, uy = d["t_tip"], d["ux"], d["uy"]
    tf, cd, cl = d["t_f"], d["cd"], d["cl"]
    up = float(d["U_p_star"])
    tD = float(d["t_over_D"])
    fn = 1.0 / (up * D)                       # U/(U* D), the target f_n [Hz]

    r = dict(tag=tag, tD=tD, up=up, fn=fn, t_end=float(t[-1]) if len(t) else np.nan)

    kicked = len(t) and abs(np.interp(T_RELEASE, t, uy) - KICK) < 0.05 * KICK
    r["kicked"] = bool(kicked)

    if len(t):
        t1 = t[-1]
        t0 = max(T_RELEASE, t1 - WIN)
        m = (t >= t0)
        r["A_y_max"] = float(np.max(np.abs(uy[m] - uy[m].mean())) / D)
        r["A_y_rms"] = float(np.std(uy[m]) / D)
        r["A_x_max"] = float(np.max(np.abs(ux[m] - ux[m].mean())) / D)
        r["ux_mean"] = float(np.mean(ux[m]) / D)
        r["uy_peak_all"] = float(np.max(np.abs(uy)) / D)
        mf = t >= freq_window(t)
        r["f_tip"] = dominant(t[mf], uy[mf])
        r["f_x"] = dominant(t[mf], ux[mf])
        r["f_ratio"] = r["f_tip"] / fn if fn else np.nan
        r["St_resp"] = r["f_tip"] * D / 1.0
        e = envelope(t, uy)
        n3 = len(e) // 3
        a1, a2 = np.max(e[-n3:-n3 // 2 or None]), np.max(e[-n3 // 2:])
        r["saturated"] = bool(abs(a2 - a1) < 0.10 * max(a1, a2))
        # computed for every case, kicked or not: for an unkicked run the
        # envelope is whatever the flow itself excites, and a flat envelope is
        # still the statement "nothing is growing".
        s, r2 = growth_rate(t, uy)
        r["sigma"], r["sigma_r2"] = s, r2
        r["sigma_norm"] = s / fn if fn else np.nan
    if len(tf):
        t1 = tf[-1]
        t0 = max(T_RELEASE, t1 - WIN)
        m = tf >= t0
        r["CD_mean"] = float(np.mean(cd[m]))
        r["CD_rms"] = float(np.std(cd[m]))
        r["CL_rms"] = float(np.std(cl[m]))
        mff = tf >= freq_window(tf)
        r["f_CL"] = dominant(tf[mff], cl[mff])
    rows.append(r)

hdr = ["tag", "tD", "up", "fn", "kicked", "t_end", "saturated",
       "A_y_max", "A_y_rms", "A_x_max", "ux_mean", "uy_peak_all",
       "f_tip", "f_x", "f_ratio", "St_resp", "sigma", "sigma_norm", "sigma_r2",
       "CD_mean", "CD_rms", "CL_rms", "f_CL"]
out = os.path.join(HERE, "flexible_table.csv")
with open(out, "w") as fh:
    fh.write(",".join(hdr) + "\n")
    for r in rows:
        fh.write(",".join(f"{r.get(k, '')}" for k in hdr) + "\n")

w = "{:10s} {:>4} {:>5} {:>6} {:>3} {:>6} {:>3} {:>9} {:>9} {:>9} {:>7} {:>7} {:>8} {:>8} {:>8} {:>8}"
print(w.format("case", "t/D", "U*", "f_n", "kck", "t_end", "sat",
               "Aymax/D", "Ayrms/D", "Axmax/D", "f_tip", "f/fn",
               "sigma", "CD", "CDrms", "CLrms"))
for r in rows:
    print(w.format(r["tag"], f"{r['tD']:.1f}", f"{r['up']:.0f}",
                   f"{r['fn']:.3f}", "Y" if r.get("kicked") else "-",
                   f"{r['t_end']:.1f}", "Y" if r.get("saturated") else "-",
                   f"{r.get('A_y_max', float('nan')):.4g}",
                   f"{r.get('A_y_rms', float('nan')):.4g}",
                   f"{r.get('A_x_max', float('nan')):.4g}",
                   f"{r.get('f_tip', float('nan')):.4g}",
                   f"{r.get('f_ratio', float('nan')):.3g}",
                   f"{r.get('sigma', float('nan')):.4g}",
                   f"{r.get('CD_mean', float('nan')):.4g}",
                   f"{r.get('CD_rms', float('nan')):.4g}",
                   f"{r.get('CL_rms', float('nan')):.4g}"))
print("\nwrote", out)
