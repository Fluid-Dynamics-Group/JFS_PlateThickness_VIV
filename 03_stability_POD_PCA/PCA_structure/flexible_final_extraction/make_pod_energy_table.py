#!/usr/bin/env python3
"""Emit tab_pod_energy.tex: the POD energy spectrum of the plate deflection.

Companion to make_mode_content_table.py.  That table answers "which
Euler-Bernoulli mode is the plate vibrating in"; this one answers "how many POD
modes does the motion need at all" -- the energy carried by each of the leading
modes, how fast the spectrum collapses, and how many modes reach 99 %.

Every number is computed here from shapes/<tag>.npz, the same input and the same
SVD as mode_content.analyse, so the two tables cannot disagree.
"""
import os

import numpy as np


HERE = os.path.dirname(os.path.abspath(__file__))
SH = os.path.join(HERE, "shapes")
OUT = os.path.join(HERE, "tab_pod_energy.tex")

NMODE = 4                       # modes reported individually
CAT2 = ["UP5", "UP15", "UP25", "UP30", "UP35", "UP50", "UP70", "UP90"]
CAT1 = [("t01d", "0.1"), ("t02d", "0.2")]


def spectrum(tag):
    """POD energy fractions of the fluctuating deflection, plus diagnostics."""
    d = np.load(os.path.join(SH, f"{tag}.npz"))
    v = d["v_pod"]
    fluct = v - v.mean(axis=0)
    sv = np.linalg.svd(fluct, full_matrices=False, compute_uv=False)
    e = sv ** 2 / (sv ** 2).sum()
    c = np.cumsum(e)
    return {
        "tag": tag,
        "up": int(d["up"]),
        "sustained": bool(d["sustained"]),
        "rms": float(np.sqrt((fluct ** 2).mean())),
        "e": e,
        "c12": c[1] if len(c) > 1 else c[-1],           # modes 1+2
        # modes needed for 99 % of the fluctuation energy
        "n99": int(np.searchsorted(c, 0.99) + 1),
        # how sharply the spectrum falls: first mode over second
        "ratio": float(e[0] / e[1]) if len(e) > 1 and e[1] > 0 else np.inf,
        "t_end": float(d["t_pod"][-1]),
    }


def row(r, first):
    dag = "" if r["sustained"] else r"\textsuperscript{\dag}"
    e = " & ".join(f"{100 * r['e'][i]:.2f}" if i < len(r["e"]) else "---"
                   for i in range(NMODE))
    ratio = "---" if not np.isfinite(r["ratio"]) else f"{r['ratio']:.1f}"
    return (f"      {first}{dag} & {e} & {100 * r['c12']:.2f} & "
            f"{ratio} & {r['n99']} \\\\")


rows = [row(spectrum(t), f"{spectrum(t)['up']:3d}") for t in CAT2]
rows2 = [row(spectrum(t), f"{td}\\,($U_p^{{*}}=25$)") for t, td in CAT1]

tex = r"""\begin{table}[htbp]
  \centering
  \caption[POD energy spectrum of the plate deflection]{%
    POD energy spectrum of the fluctuating plate deflection $v'(s,t)$ over each
    case's converged tail.  Columns 1--4 give the percentage of the total
    fluctuation energy carried by each of the four leading POD modes;
    $\Sigma_{1+2}$ is the pair's cumulative share; $E_1/E_2$ measures how
    sharply the spectrum falls; $n_{99}$ is the number of modes needed to reach
    $99\%$ of the energy.  The upper block is the $U_p^{*}$ sweep at
    $t/D = 0.3$, the lower block the two thinner plates at the $U_p^{*}=25$
    anchor.  The decomposition is the one used for
    Table~\ref{tab:mode_content}, on the same snapshots, so the two tables are
    consistent by construction.
    \textsuperscript{\dag}~Decayed: no sustained fluctuation remains, so the
    spectrum describes residual numerical motion rather than a structural
    response, and its concentration in a single mode is not physically
    meaningful.}
  \label{tab:pod_energy}
  \begin{tabular}{rrrrrrrr}
    \toprule
    & \multicolumn{4}{c}{POD mode energy [\%]} & & & \\
    \cmidrule(lr){2-5}
    $U_p^{*}$ & 1 & 2 & 3 & 4 & $\Sigma_{1+2}$ [\%] & $E_1/E_2$ & $n_{99}$ \\
    \midrule
__CAT2__
    \midrule
    \multicolumn{8}{l}{\itshape thinner plates, $t/D$ as marked} \\
__CAT1__
    \bottomrule
  \end{tabular}
\end{table}
"""

tex = tex.replace("__CAT2__", "\n".join(rows)).replace("__CAT1__", "\n".join(rows2))
with open(OUT, "w") as fh:
    fh.write(tex)

print(f"wrote {OUT}\n")
hdr = f"{'case':6s} {'U_p*':>5} {'tail_end':>9} | " + \
      " ".join(f"{'E'+str(i+1):>7}" for i in range(NMODE)) + \
      f" | {'S1+2':>7} {'E1/E2':>7} {'n99':>4}  sustained"
print(hdr)
for t in CAT2 + [a for a, _ in CAT1]:
    r = spectrum(t)
    es = " ".join(f"{100 * r['e'][i]:7.2f}" if i < len(r['e']) else "      -"
                  for i in range(NMODE))
    ratio = "    inf" if not np.isfinite(r["ratio"]) else f"{r['ratio']:7.1f}"
    print(f"{r['tag']:6s} {r['up']:5d} {r['t_end']:9.2f} | {es} | "
          f"{100 * r['c12']:7.2f} {ratio} {r['n99']:4d}  {r['sustained']}")
