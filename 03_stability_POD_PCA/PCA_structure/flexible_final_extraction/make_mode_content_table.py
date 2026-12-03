#!/usr/bin/env python3
"""Emit tab_mode_content.tex: the modal decomposition of the plate centreline.

Every number is pulled from mode_content.analyse(), so the table and the
analysis cannot drift apart.  Run it again after extract_shapes.py is re-run
and the table rewrites itself.

Layout follows tab:cat2 in method_flexible.tex: booktabs, units in brackets in
the header, no siunitx.
"""
import os

import numpy as np

import mode_content as mc

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "tab_mode_content.tex")

# Category 2 is the U_p* sweep at t/D = 0.3; t01d and t02d are the two thinner
# plates at the U_p* = 25 anchor, so they sit in their own block.
CAT2 = ["UP5", "UP15", "UP25", "UP30", "UP35", "UP50", "UP70", "UP90"]
CAT1 = [("t01d", "0.1"), ("t02d", "0.2")]

# EB4 is below 0.1% in every case and every column, so it is dropped from the
# table and reported in the caption instead.
NEB = 3


def pct(a):
    return " & ".join(f"{100 * x:.1f}" for x in a[:NEB])


def row(r, first):
    sp = r["split"] if r["sustained"] else r["static_split"]
    dagger = "" if r["sustained"] else r"\textsuperscript{\dag}"
    return (f"      {first} & {r['f']:.3f} & {r['rms_fluct']:.2e} & "
            f"{pct(r['static_split'])} & {pct(r['split'])} & "
            f"{100 * r['energy'][0]:.1f} & {100 * r['energy'][1]:.1f} & "
            f"{mc.label(r)}{dagger} \\\\")


def sci(rows):
    """Rewrite 1.23e-04 as 1.23\\times10^{-4} inside math mode."""
    out = []
    for line in rows:
        parts = line.split(" & ")
        m, e = parts[2].split("e")
        parts[2] = f"${m}\\times10^{{{int(e)}}}$"
        out.append(" & ".join(parts))
    return out


body = []
for tag in CAT2:
    body.append(row(mc.analyse(tag), f"{mc.analyse(tag)['up']:3d}"))
body = sci(body)

body2 = []
for tag, td in CAT1:
    r = mc.analyse(tag)
    body2.append(row(r, f"{td}\\,($U_p^{{*}}=25$)"))
body2 = sci(body2)

tex = r"""\begin{table}[htbp]
  \centering
  \caption[Modal content of the plate centreline]{%
    Modal decomposition of the plate centreline.  The deflection $v(s,t)$ is
    taken over each case's converged tail and split into its mean shape and its
    fluctuation $v'(s,t)$; both are projected onto the clamped--free
    Euler--Bernoulli eigenfunctions $\phi_n$ ($\beta_n L = 1.875104$,
    $4.694091$, $7.854757$), and the fluctuation is additionally decomposed by
    POD.  Columns EB\,1--3 give the percentage of energy each eigenfunction
    carries, for the static shape and for the fluctuation respectively; EB\,4 is
    below $0.1\%$ everywhere and is omitted.  POD\,1 and POD\,2 are the energy
    fractions of the first two POD modes of $v'$.  The last column names the
    dominant eigenfunction, or the leading pair when no single one reaches
    $70\%$.  The upper block is the $U_p^{*}$ sweep at $t/D = 0.3$
    (Table~\ref{tab:cat2}); the lower block is the two thinner plates at the
    $U_p^{*} = 25$ anchor.  $f$ is the tip frequency and $v'_{\mathrm{rms}}$ the
    r.m.s.\ fluctuating deflection.
    \textsuperscript{\dag}~Decayed: the plate has come to rest and there is no
    sustained fluctuation left to decompose --- note
    $v'_{\mathrm{rms}}$ two to four orders of magnitude below the flapping
    cases.  For these rows the classification is read off the \emph{static}
    shape, and the fluctuation and POD columns describe residual numerical
    motion, not a structural mode.}
  \label{tab:mode_content}
  \begin{tabular}{rrrrrrrrrrrl}
    \toprule
    & & & \multicolumn{3}{c}{static shape [\%]}
        & \multicolumn{3}{c}{fluctuation [\%]} & \multicolumn{2}{c}{POD [\%]} & \\
    \cmidrule(lr){4-6}\cmidrule(lr){7-9}\cmidrule(lr){10-11}
    $U_p^{*}$ & $f$ [Hz] & $v'_{\mathrm{rms}}$ [m]
      & EB\,1 & EB\,2 & EB\,3 & EB\,1 & EB\,2 & EB\,3
      & 1 & 2 & mode \\
    \midrule
__CAT2__
    \midrule
    \multicolumn{12}{l}{\itshape thinner plates, $t/D$ as marked} \\
__CAT1__
    \bottomrule
  \end{tabular}
\end{table}
"""

tex = tex.replace("__CAT2__", "\n".join(body))
tex = tex.replace("__CAT1__", "\n".join(body2))

with open(OUT, "w") as fh:
    fh.write(tex)
print(f"wrote {OUT}")
print(tex)
