#!/usr/bin/env python3
"""Bare-cylinder validation table (LaTeX): present DNS vs literature.

    bare_cylinder_table.tex   (\\input from validation_section.tex)

Present: OpenFOAM bare-cylinder Re sweep, /media/iman/data/cylinder_Re_sweep
(same O-grid mesh, domain and schemes as cylinder_Re150; D = U = 1,
nu = 1/Re), statistics over the last 20 complete lift cycles of each run
(saturated: St, Cd and C_L' change by < 0.1 % between the two halves of
the window).  St = cycles / time, Cd = mean, C_L' = r.m.s. of lift.

Literature:
  St  -- Williamson (1988) fit, St = -3.3265/Re + 0.1816 + 1.6e-4 Re
  Qu et al. (2013), J. Fluids Struct. 39, 347-370, Table 3 (QU below;
  None -> '--' in the table, no difference computed).
Differences are (present - literature) / literature.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402
import glob
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SWEEP = P("/media/iman/data/cylinder_Re_sweep")
RES = (50, 75, 100, 125, 150)
NCYC = 20

# Qu et al. (2013), Table 3 (mesh 386 x 322, dt = 0.01): {Re: (St, Cd, C_L')}.
# Author's version, Chalmers Publication Library 180053.  Re = 150: the H = 160
# case (H = 100 gives 0.1841, 1.305, 0.3546).  No results at Re = 75, 125.
QU = {50: (0.1240, 1.397, 0.0399), 75: (None, None, None),
      100: (0.1649, 1.317, 0.2224), 125: (None, None, None),
      150: (0.1837, 1.301, 0.3529)}


def load(case):
    files = sorted(glob.glob(os.path.join(
        case, "postProcessing", "forceCoeffsCylinder", "*", "coefficient.dat")),
        key=lambda p: float(p.split(os.sep)[-2]))
    parts = [np.loadtxt(f, comments="#", ndmin=2) for f in files]
    # a restart directory supersedes the tail of the previous one
    parts = [p[p[:, 0] < parts[i + 1][0, 0]] if i + 1 < len(parts) else p
             for i, p in enumerate(parts)]
    return np.vstack(parts)


def stats(Re):
    d = load(os.path.join(SWEEP, f"Re{Re}"))
    t, cd, cl = d[:, 0], d[:, 1], d[:, 4]
    s = np.sign(cl)
    k = np.flatnonzero((s[:-1] < 0) & (s[1:] > 0))
    tc = t[k] - cl[k] * (t[k + 1] - t[k]) / (cl[k + 1] - cl[k])
    a, b = tc[-NCYC - 1], tc[-1]
    m = (t >= a) & (t < b)
    return NCYC / (b - a), cd[m].mean(), np.sqrt(np.mean((cl[m] - cl[m].mean()) ** 2))


def cell(x, fmt):
    return "--" if x is None else f"{x:{fmt}}"


def diff(p, ref):
    return "--" if ref is None else f"${100 * (p / ref - 1):+.1f}$"


rows = []
for Re in RES:
    st, cd, clr = stats(Re)
    st_w = -3.3265 / Re + 0.1816 + 1.6e-4 * Re
    q_st, q_cd, q_cl = QU[Re]
    print(f"Re {Re}: St {st:.4f} (Williamson {st_w:.4f}), Cd {cd:.4f}, CL' {clr:.4f}")
    rows.append(
        f"    {Re} & {st:.4f} & {st_w:.4f} & {diff(st, st_w)} & {cell(q_st, '.4f')} & {diff(st, q_st)}"
        f" & {cd:.3f} & {cell(q_cd, '.3f')} & {diff(cd, q_cd)}"
        f" & {clr:.3f} & {cell(q_cl, '.3f')} & {diff(clr, q_cl)} \\\\")

tex = r"""\begin{table}[htbp]
  \centering
  \caption{Bare circular cylinder: Strouhal number $St$, mean drag coefficient
  $\overline{C_D}$ and r.m.s.\ lift coefficient $C_L'$ from the present
  simulations, compared with the experimental fit of
  Williamson~\cite{Williamson1988} (W88) and the simulations of Qu
  et al.~\cite{Qu2013} (Q13). $\Delta$ is the relative difference
  (present $-$ reference)/reference, in per cent. Present values are averaged over
  the last %d shedding cycles of each run.}
  \label{tab:bare_cylinder}
  \footnotesize
  \setlength{\tabcolsep}{2.5pt}
  \begin{tabular}{r ccccc ccc ccc}
    \toprule
    & \multicolumn{5}{c}{$St$} & \multicolumn{3}{c}{$\overline{C_D}$} & \multicolumn{3}{c}{$C_L'$} \\
    \cmidrule(lr){2-6}\cmidrule(lr){7-9}\cmidrule(lr){10-12}
    $Re$ & Present & W88 & $\Delta$ (\%%) & Q13 & $\Delta$ (\%%) & Present & Q13 & $\Delta$ (\%%) & Present & Q13 & $\Delta$ (\%%) \\
    \midrule
%s
    \bottomrule
  \end{tabular}
\end{table}
""" % (NCYC, "\n".join(rows))

out = os.path.join(HERE, "bare_cylinder_table.tex")
open(out, "w").write(tex)
print("wrote", out)
