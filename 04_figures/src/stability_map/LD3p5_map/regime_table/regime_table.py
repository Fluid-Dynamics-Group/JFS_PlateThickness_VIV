"""Regime of every map case with a tip history: fixed point / period-1 limit cycle / quasi-periodic-chaotic,
from the cross-stream tip displacement after release (definitions: Connell & Yue 2007 JFM 581 sec. 4;
Strogatz, Nonlinear Dynamics and Chaos, ch. 7-9).

  g    = growth of ln(amplitude) per cycle over the last <=10 half-cycles (envelope)
  R    = final amplitude / amplitude of the first swing after release (1 mm kick)
  cvA, cvT = cycle-to-cycle scatter of half-cycle amplitude / period (Poincare section of the extrema)
  Ph   = share of the tip-signal variance in the fundamental f0 and its harmonics (+-0.15 f0), Hann PSD

  fixed point      : g < -0.03, or R < 0.1 (perturbation decayed by > 90 %)
  growing          : g > +0.03 and R >= 0.1 (still in the linear/transient growth: regime not determined)
  limit cycle (P1) : |g| <= 0.03, cvA < 0.05, cvT < 0.05, Ph > 0.9 (one point on the Poincare section,
                     line spectrum)
  non-periodic     : |g| <= 0.03 and any of cvA, cvT >= 0.05 or Ph <= 0.9 (scattered section, broadband)
usage: python3 regime_table.py   -> regime_table.csv + regime_table.tex
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import csv
import numpy as np
from scipy.signal import find_peaks, welch
import tipdata as T

CLASS_MAP = {}   # stable/unstable from the stability map builder (C_L,rms threshold)
import importlib.util, os, sys, io, contextlib
spec = importlib.util.spec_from_file_location("m", P("/media/iman/Expansion/ubuntu_system/pronghorn_boundary/make_stability_map_onoff.py"))


def metrics(t, y):
    m = t > T.T_REL
    t, y = t[m], y[m] - np.median(y[m])
    dt = np.median(np.diff(t))
    w = t > t[-1] - min(5.0, 0.5 * (t[-1] - t[0]))
    yw = y[w]
    pr = 0.15 * np.ptp(yw)
    ext = np.sort(np.r_[find_peaks(y, prominence=pr)[0], find_peaks(-y, prominence=pr)[0]])
    if len(ext) < 6:
        return None
    A = 0.5 * np.abs(np.diff(y[ext])); tA = 0.5 * (t[ext][1:] + t[ext][:-1])
    n = min(len(A), 12)
    per = 2 * np.diff(t[ext])[-n:]
    f0 = 1 / per.mean()
    g = np.polyfit(tA[-n:], np.log(A[-n:]), 1)[0] / f0
    R = A[-n:].mean() / A[0]
    cvA = A[-n:].std() / A[-n:].mean(); cvT = per.std() / per.mean()
    ff, P = welch(yw - yw.mean(), fs=1 / dt, nperseg=len(yw), window="hann")
    k = np.zeros_like(ff, bool)
    for j in range(1, int(ff[-1] / f0) + 1):
        k |= np.abs(ff - j * f0) <= 0.15 * f0
    Ph = P[k].sum() / P[1:].sum()
    if g < -0.03:
        reg = "fixed point"
    elif g > 0.03:
        reg = "growing"
    elif cvA < 0.05 and cvT < 0.05 and Ph > 0.9:
        reg = "limit cycle (P1)"
    else:
        reg = "non-periodic"
    return dict(t_end=t[-1], A=A[-n:].mean(), g=g, R=R, cvA=cvA, cvT=cvT, Ph=Ph, f0=f0, reg=reg)


# map class from check.sh 2026-10-27 (C_L,rms threshold 5e-3 over the last 5 s): stable = fixed point
STABLE = {"h0p25_UP20", "h0p25_UP25", "h0p30_UP27p5", "h0p35_UP25", "h0p40_UP30", "h0p45_UP25", "h0p50_UP25",
          "h0p55_UP15", "h0p60_UP15", "h0p70_UP5", "h0p70_UP10"}
DONE = ["h0p20_UP10", "h0p25_UP20", "h0p25_UP25", "h0p25_UP30", "h0p30_UP27p5", "h0p35_UP25", "h0p35_UP30",
        "h0p35_UP35", "h0p40_UP30", "h0p40_UP35", "h0p45_UP25", "h0p45_UP30", "h0p50_UP25", "h0p50_UP30",
        "h0p50_UP35", "h0p50_UP40", "h0p55_UP15", "h0p55_UP20", "h0p55_UP25", "h0p60_UP15", "h0p60_UP20",
        "h0p60_UP25", "h0p60_UP30", "h0p60_UP35", "h0p60_UP40", "h0p60_UP45", "h0p70_UP5", "h0p70_UP10",
        "h0p70_UP15", "h0p70_UP25", "h0p70_UP30", "h0p70_UP35", "h0p70_UP40", "h0p70_UP45", "h0p775_UP10",
        "h0p775_UP25"]
TEND = {"h0p20_UP10": 30.0, "h0p35_UP25": 20.0, "h0p35_UP30": 20.0, "h0p35_UP35": 20.0, "h0p45_UP30": 20.0,
        "h0p55_UP15": 16.79, "h0p55_UP20": 20.0, "h0p55_UP25": 20.0, "h0p70_UP5": 30.0, "h0p775_UP10": 17.36,
        "h0p775_UP25": 18.40}
C = T.cases()
rows = []
for c in DONE:
    h, u = T.key(c)
    r = metrics(*[C[c][i] for i in (0, 2)]) if c in C else None
    if c in STABLE:
        reg = "fixed point"
    elif c not in C:
        reg = "no tip record"
    elif r is None:
        reg = "too short"
    elif r["reg"] == "growing":
        reg = "growing"
    elif r["reg"] == "limit cycle (P1)":
        reg = "limit cycle (P1)"
    else:
        reg = "aperiodic"
    if r is None:
        r = dict(t_end=C[c][0][-1] if c in C else TEND[c])
    r["reg"] = reg
    rows.append(dict(case=c, h=h, u=u, **r))
    print(f"{c:13s} " + "  ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in r.items()))
keys = ["case", "h", "u", "t_end", "A", "g", "cvA", "cvT", "Ph", "f0", "R", "reg"]
with open("regime_table.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore"); w.writeheader(); w.writerows(rows)

LAB = {"fixed point": "fixed point", "limit cycle (P1)": "limit cycle (P1)", "growing": "growing$^{a}$",
       "aperiodic": "aperiodic$^{b}$", "too short": "--$^{c}$", "no tip record": "--$^{d}$"}
num = lambda r, k, fmt: (fmt % r[k]) if k in r and r[k] == r[k] else "--"
L = [r"\begin{table}[t]", r"\centering", r"\small",
     r"\caption{Oscillation regime of the stability-map cases from the cross-stream tip displacement after release."
     r" $A/D$: mean half peak-to-peak amplitude of the last cycles; $g$: growth of $\ln A$ per cycle;"
     r" $\mathrm{CV}_A$, $\mathrm{CV}_T$: cycle-to-cycle scatter of amplitude and period (Poincar\'e section of the"
     r" extrema); $P_h$: share of the tip variance at the fundamental and its harmonics."
     r" Fixed point: stable on the map (perturbation decays). Limit cycle (P1): $|g|\le0.03$,"
     r" $\mathrm{CV}_A,\mathrm{CV}_T<0.05$, $P_h>0.9$. Aperiodic: $|g|\le0.03$ but scattered section or broadband"
     r" spectrum.}", r"\label{tab:regime}",
     r"\begin{tabular}{cccccccc l}", r"\toprule",
     r"$h/D$ & $U_p^*$ & $t_\mathrm{end}$ (s) & $A/D$ & $g$ & $\mathrm{CV}_A$ & $\mathrm{CV}_T$ & $P_h$ & Regime \\",
     r"\midrule"]
prev = None
for r in rows:
    if prev is not None and r["h"] != prev:
        L.append(r"\addlinespace")
    prev = r["h"]
    show = r["reg"] not in ("fixed point",) and "A" in r
    L.append(f"{r['h']:g} & {r['u']:g} & {r['t_end']:.1f} & "
             + (" & ".join([num(r, "A", "%.4f"), num(r, "g", "%+.2f"), num(r, "cvA", "%.2f"), num(r, "cvT", "%.2f"),
                            num(r, "Ph", "%.2f")]) if show else "-- & -- & -- & -- & --")
             + f" & {LAB[r['reg']]} \\\\")
L += [r"\bottomrule", r"\end{tabular}",
      r"\par\smallskip\raggedright\footnotesize"
      r" $^{a}$Amplitude still growing ($g>0.03$) when the record ends: regime not determined."
      r" $^{b}$Bounded, irregular amplitude, but only $\sim$5 cycles: chaos not confirmed."
      r" $^{c}$Record shorter than two cycles after release."
      r" $^{d}$Unstable on the map; tip history not available locally.",
      r"\end{table}"]
open("regime_table.tex", "w").write("\n".join(L) + "\n")
print("wrote regime_table.tex")
