#!/usr/bin/env python3
"""Table tab:flex_E -- structural parameters of the flexible cases -> tab_flex_E.tex

U_p* block, computed:
    E      = 6.390952e8 / U_p*^2  Pa   (Euler-Bernoulli: f_n1 = U / (U_p* D))
    K_B    = E h^3 / (rho_f U^2 L^3)
    f_n1   = U / (U_p* D);  F_n^k = f_nk D / U with f_nk / f_n1 = (p_k / p_1)^2
    F_shed = f_CL D / U from flexible_table.csv (analyse_flexible.py), only for
             the stations that shed (a limit cycle); '---' where the wake is
             suppressed.  Falls back to the tip frequency if C_L is missing.
    Y_tip  = uy_absmax_D from flexible_summary.csv (extract_flexible.py): the
             largest |y_tip|/D over the last WIN = 5 s of each record.

Thickness block (U_p* = 25, h/D = 0.1 / 0.2 / 0.3): E, K_B and the F_n columns
are computed the same way.  Its F_shed and Y_tip for h/D = 0.1 and 0.2 are the
values of the manuscript's table as of 2026-09-26 -- they do not come from
these CSVs and are carried over unchanged (THICK_MEASURED).

2026-09-26: U_p* = 90 replaces 100.
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "tab_flex_E.tex")

RHO_F, U, L, D, H = 1000.0, 1.0, 0.35, 0.10, 0.03
P = [1.875104, 4.694091, 7.854757]
SWEEP = [5, 15, 25, 30, 35, 50, 70, 90]
SHEDS = {30, 35, 50, 70, 90}
# h/D -> (E [Pa], F_shed, Y_tip) as carried in the manuscript (see docstring)
THICK_MEASURED = {0.1: (9.2030e6, 0.2024, 0.8307), 0.2: (2.3007e6, 0.2050, 0.8948)}


def rows(path):
    return {r["tag"]: r for r in csv.DictReader(open(os.path.join(HERE, path)))}


TAB = rows("flexible_table.csv")
SUM = rows("flexible_summary.csv")


def structural(E, h, fn1):
    kb = E * h ** 3 / (RHO_F * U ** 2 * L ** 3)
    F = [fn1 * D / U * (p / P[0]) ** 2 for p in P]
    return kb, F


def fshed(tag):
    r = TAB[tag]
    f = r["f_CL"] if r["f_CL"] not in ("", "nan") else r["f_tip"]
    return float(f) * D / U


def line(label, E, kb, fn1, F, fs, y):
    shed = f"{fs:.4f} & {fs / F[1]:.2f}" if fs is not None else r"---      & ---"
    return (f"    {label} & {E / 1e6:.4f} & {kb:.4f} & {fn1:.4f} & {F[0]:.4f} & "
            f"{F[1]:.4f} & {F[2]:.4f} & {shed} & {y:.4f} \\\\")


body = []
for up in SWEEP:
    E = 6.390952e8 / up ** 2
    fn1 = U / (up * D)
    kb, F = structural(E, H, fn1)
    tag = f"c2_UP{up}"
    fs = fshed(tag) if up in SHEDS else None
    body.append(line(f"{up:3d}", E, kb, fn1, F, fs, float(SUM[tag]["uy_absmax_D"])))
    print(f"U_p* = {up:3d}  t_end = {float(SUM[tag]['t_end']):6.2f} s  "
          f"F_shed = {fs if fs is None else round(fs, 4)}  Y_tip = {float(SUM[tag]['uy_absmax_D']):.4f}")

thick = []
for hd in (0.1, 0.2, 0.3):
    fn1 = U / (25 * D)
    if hd == 0.3:
        E = 6.390952e8 / 25 ** 2
        fs, y = None, float(SUM["c2_UP25"]["uy_absmax_D"])
    else:
        E, fs, y = THICK_MEASURED[hd]
    kb, F = structural(E, hd * D, fn1)
    thick.append(line(f"25 ($h/D={hd:.1f}$)", E, kb, fn1, F, fs, y))

tex = r"""\begin{table}[h]
  \centering
  \caption{Structural parameters for the flexible cases. The reduced velocity
sweeps across $U_p^{*}=5-90$ at $h/D=0.3$; the bottom block holds $U_p^{*}=25$
fixed and varies the plate thickness $h/D=0.1$, $0.2$, $0.3$. The Young's modulus
$E$ is back-calculated from the Euler--Bernoulli fundamental frequency, and
$K_B = E h^{3}/(\rho_f U_{\infty}^{2} L^{3})$ and $Y_\mathrm{tip}=\max|y_\mathrm{tip}|/D$ are the non-dimensional bending
rigidity and tip displacement. Parameters:
$\rho_f=1000$, $\rho_s=10000$~kg\,m$^{-3}$, $U_{\infty}=1$~m\,s$^{-1}$,
$L=0.35$~m, $D=0.10$~m, $b=0.20$~m, $p_1=1.875$.}
\label{tab:flex_E}
  \small
  \begin{tabular}{rrrrrrrrrr}
    \toprule
    $U_p^{*}$ & $E$ [MPa] & $K_B$ & $f_{n,1}$ [Hz] & $F_n^{1}$ & $F_n^{2}$ & $F_n^{3}$
      & $F_\mathrm{shed}$ & $F_\mathrm{shed}/F_n^{2}$ & $Y_\mathrm{tip}$ \\
    \midrule
""" + "\n".join(body) + r"""
    \midrule
    \multicolumn{10}{l}{\textit{Thickness sweep at fixed $U_p^{*}=25$}} \\
""" + "\n".join(thick) + r"""
    \bottomrule
  \end{tabular}
  \\[3pt]
\end{table}
"""
open(OUT, "w").write(tex)
print("wrote", OUT)
