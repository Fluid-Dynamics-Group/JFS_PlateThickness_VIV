#!/usr/bin/env python3
"""LaTeX tables for the FELiCS validation on the bare cylinder (replaces the
St-Re / onset validation figure).  Writes tab_felics_cylinder.tex.

Data: validation/fsi2/make_lsa_dmd_comparison.py (base-flow LSA, mean-flow
LSA, DMD of the DNS growth and saturated windows) plus the near-onset FELiCS
runs Re = 45, 46.5, 47.5 and the literature onset values of
make_felics_onset_lsa_dmd.py.  The onset (sigma = 0) is interpolated linearly
in Re as there.  Williamson (1988): St = -3.3265/Re + 0.1816 + 1.6e-4 Re.
"""
import os
import sys
import numpy as np

sys.path.insert(0, "/home/iman/publication/validation/fsi2")
import make_lsa_dmd_comparison as L                     # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

# base-flow LSA, with the near-onset runs (as make_felics_onset_lsa_dmd.py)
Re_b, St_b, sig_b = L.Re_b.copy(), L.St_b.copy(), L.sig_b.copy()
EXTRA = os.path.join(L.TA, "cylinder_Re{}", "modal_analysis", "output_dir",
                     "spectrum.csv")
for r_ in ("45", "46.5", "47.5"):
    f_ = EXTRA.format(r_)
    if os.path.isfile(f_):
        sp = np.loadtxt(f_, delimiter=",", skiprows=1)
        sp = sp[sp[:, 0] > 0.2]
        w_ = sp[np.argmax(sp[:, 1])]
        Re_b = np.append(Re_b, float(r_))
        St_b = np.append(St_b, w_[0] / (2 * np.pi))
        sig_b = np.append(sig_b, w_[1])
o = np.argsort(Re_b)
Re_b, St_b, sig_b = Re_b[o], St_b[o], sig_b[o]
k = np.where(np.diff(np.sign(sig_b)) > 0)[0][0]
Re_c = Re_b[k] - sig_b[k] * (Re_b[k + 1] - Re_b[k]) / (sig_b[k + 1] - sig_b[k])
St_c = float(np.interp(Re_c, Re_b, St_b))

# literature onset values (make_felics_onset_lsa_dmd.py).  The experimental
# sources are named there; the six numerical values are those compiled in
# Table 5 of arXiv:2509.07192 and must be cited from their original papers.
LIT_EXP = [("Williamson (1989)", 47.9, 0.122),
           ("Thompson et al. (2014)", 47.2, 0.116),
           ("Norberg (1994, 2001)", 47.4, 0.122)]
LIT_NUM = [(f"Numerical {i} [CHECK]", r, s) for i, (r, s) in enumerate(
    [(46.2, 0.138), (47.0, 0.132), (46.9, 0.117), (46.6, 0.119),
     (47.0, 0.114), (46.7, 0.113)], 1)]


def will(re):
    return -3.3265 / re + 0.1816 + 1.6e-4 * re


def pct(a, b):
    return 100.0 * (a - b) / b


def sgn(v, f="{:.2f}"):
    s = f.format(v)
    return "$" + (s if s.startswith("-") else "+" + s) + "$"


def onset_table():
    exp_re = np.mean([r for _, r, _ in LIT_EXP])
    exp_st = np.mean([s for _, _, s in LIT_EXP])
    num_re = np.mean([r for _, r, _ in LIT_NUM])
    num_st = np.mean([s for _, _, s in LIT_NUM])
    L_ = [r"\begin{table}",
          r"  \centering",
          r"  \caption{Onset of vortex shedding behind the bare cylinder: critical "
          r"Reynolds number $Re_c$ and Strouhal number $St_c$ of the present "
          r"base-flow linear stability analysis (FELiCS) against the literature. "
          r"$\epsilon$: deviation of the present value from the reference.}",
          r"  \label{tab:felics_onset}",
          r"  \begin{tabular}{lcccc}",
          r"    \toprule",
          r"    Source & $Re_c$ & $St_c$ & $\epsilon_{Re_c}$ (\%) & "
          r"$\epsilon_{St_c}$ (\%) \\",
          r"    \midrule",
          rf"    Present (FELiCS, base-flow LSA) & {Re_c:.2f} & {St_c:.4f} & "
          r"-- & -- \\",
          r"    \midrule",
          r"    \multicolumn{5}{l}{\emph{Experiments}} \\"]
    for n, r, s in LIT_EXP:
        L_.append(rf"    {n} & {r:.1f} & {s:.3f} & {sgn(pct(Re_c, r))} & "
                  rf"{sgn(pct(St_c, s))} \\")
    L_.append(rf"    Mean of experiments & {exp_re:.2f} & {exp_st:.4f} & "
              rf"{sgn(pct(Re_c, exp_re))} & {sgn(pct(St_c, exp_st))} \\")
    L_ += [r"    \midrule", r"    \multicolumn{5}{l}{\emph{Numerical studies}} \\"]
    for n, r, s in LIT_NUM:
        L_.append(rf"    {n} & {r:.1f} & {s:.3f} & {sgn(pct(Re_c, r))} & "
                  rf"{sgn(pct(St_c, s))} \\")
    L_.append(rf"    Mean of numerical studies & {num_re:.2f} & {num_st:.4f} & "
              rf"{sgn(pct(Re_c, num_re))} & {sgn(pct(St_c, num_st))} \\")
    L_ += [r"    \bottomrule", r"  \end{tabular}", r"\end{table}"]
    return "\n".join(L_)


def re_table():
    mf, gr, sa = L.mf, L.gr, L.sa
    L_ = [r"\begin{table}",
          r"  \centering",
          r"  \caption{Leading global mode of the bare cylinder against $Re$: "
          r"growth rate $\sigma D/U_\infty$ and Strouhal number $St$ of the "
          r"linear stability analysis (LSA, FELiCS) about the steady base flow "
          r"and about the time-mean flow of the DNS, and of the dynamic mode "
          r"decomposition (DMD) of the DNS in its growth window (base-flow "
          r"counterpart) and saturated window (mean-flow counterpart). "
          r"$St_W$: fit of Williamson (1988); $\epsilon$: deviation from $St_W$.}",
          r"  \label{tab:felics_re}",
          r"  \setlength{\tabcolsep}{4pt}",
          r"  \begin{tabular}{rcccccccccc}",
          r"    \toprule",
          r"    & \multicolumn{4}{c}{Base flow} & \multicolumn{4}{c}{Mean flow} "
          r"& & \\",
          r"    \cmidrule(lr){2-5}\cmidrule(lr){6-9}",
          r"    & \multicolumn{2}{c}{LSA} & \multicolumn{2}{c}{DMD (growth)} & "
          r"\multicolumn{2}{c}{LSA} & \multicolumn{2}{c}{DMD (saturated)} & & \\",
          r"    \cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}"
          r"\cmidrule(lr){8-9}",
          r"    $Re$ & $\sigma D/U_\infty$ & $St$ & $\sigma D/U_\infty$ & $St$ & "
          r"$St$ & $\epsilon$ (\%) & $St$ & $\epsilon$ (\%) & $St_W$ & "
          r"$\Delta\sigma$ (\%) \\",
          r"    \midrule"]
    for re in (50, 75, 100, 125, 150):
        ib = int(np.argmin(np.abs(Re_b - re)))
        m = mf[mf["Re"] == re][0]
        g = gr[gr["Re"] == re][0]
        s = sa[sa["Re"] == re][0]
        sw = will(re)
        dsig = pct(g["sigma"], sig_b[ib])
        L_.append(
            rf"    {re} & {sig_b[ib]:.4f} & {St_b[ib]:.4f} & {g['sigma']:.4f} & "
            rf"{g['St']:.4f} & {m['St_mean']:.4f} & {sgn(pct(m['St_mean'], sw))} & "
            rf"{s['St']:.4f} & {sgn(pct(s['St'], sw))} & {sw:.4f} & "
            rf"{sgn(dsig, '{:.1f}')} \\")
    L_ += [r"    \bottomrule",
           r"  \end{tabular}",
           r"  \\[2pt]",
           r"  \footnotesize{$\Delta\sigma$: DMD (growth) against base-flow LSA "
           r"growth rate.}",
           r"\end{table}"]
    return "\n".join(L_)


def main():
    txt = ("% FELiCS validation, bare cylinder -- written by make_table_felics.py\n"
           "% needs \\usepackage{booktabs}\n\n" + onset_table() + "\n\n"
           + re_table() + "\n")
    out = os.path.join(HERE, "tab_felics_cylinder.tex")
    open(out, "w").write(txt)
    print(txt)
    print("wrote", out)


if __name__ == "__main__":
    main()
