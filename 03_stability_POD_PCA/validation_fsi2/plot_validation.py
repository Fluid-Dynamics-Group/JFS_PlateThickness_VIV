#!/usr/bin/env python3
"""
Validation figure, Turek & Hron (2006) FSI2 only, 2 x 2, no in-figure caption.
Sized for a 7 in text width with one font size (FS) for every text, as in
mesh_convergence_02D/plot_mesh_vort_tip_re152.py.

(a)-(d)  x/y displacement of point A, drag and lift on cylinder + flag (per
         unit depth), over the benchmark's plotting window t = 34-35 s.
         Present run: run_L1_base_meshconv_archive (20 969 cells, dt = 0.002 s,
         Re = 100) via fsi2_run.npz (extract_fsi2_run.py).  Reference:
         ref_fsi2.point from the FeatFlow benchmark page (covers t = 10-14.62 s
         only), so its time axis is shifted onto the present window by the lag
         that best matches u_y; the absolute phase of a limit cycle is arbitrary.

2026-09-30: the former third row (FELiCS onset and St-Re panels) moved to
make_felics_onset_lsa_dmd.py (1 x 3 with the h/D panel of the LSA/DMD figure).
Output renamed validation_fsi2_felics -> validation_fsi2_turek; the six-panel
version is kept in plot_validation.py.pre_split_20260930.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "..", "reference_data", "ref_fsi2.point")

FS = 15
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
                     'font.size': FS, 'axes.labelsize': FS, 'legend.fontsize': FS,
                     'xtick.labelsize': FS, 'ytick.labelsize': FS,
                     'axes.linewidth': 1.0, 'figure.facecolor': 'white',
                     'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.top': True, 'ytick.right': True,
                     'xtick.major.size': 5, 'ytick.major.size': 5,
                     'xtick.minor.size': 2.5, 'ytick.minor.size': 2.5})
C_RUN, C_REF = "#1f6fd0", "k"

# ---------------------------------------------------------------- FSI2 data
r = np.load(os.path.join(HERE, "fsi2_run.npz"))
R = np.loadtxt(REF)
ref = dict(t=R[:, 0], ux=R[:, 10], uy=R[:, 11],
           drag=R[:, 4] + R[:, 6], lift=R[:, 5] + R[:, 7])   # beam + cylinder
T0, T1 = 34.0, 35.0

# lag: reference start time whose next second best matches the run's u_y on [T0, T1]
tau = np.arange(0.0, T1 - T0 + 1e-9, 0.002)
y_run = np.interp(T0 + tau, r["t"], r["uy"])
starts = np.arange(ref["t"][0] + 1.0, ref["t"][-1] - (T1 - T0), 0.0005)
err = [np.sum((np.interp(s + tau, ref["t"], ref["uy"]) - y_run) ** 2) for s in starts]
shift = T0 - starts[int(np.argmin(err))]            # add to reference time
print(f"reference time shifted by {shift:+.4f} s")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(2, 2, figsize=(7.0, 6.6))
fig.subplots_adjust(left=0.135, right=0.955, top=0.90, bottom=0.10,
                    wspace=0.42, hspace=0.42)

panels = [("ux", 1e3, r"$u_x$ (mm)"), ("uy", 1e3, r"$u_y$ (mm)"),
          ("drag", 1.0, r"$F_D$ (N m$^{-1}$)"), ("lift", 1.0, r"$F_L$ (N m$^{-1}$)")]
for a, (key, sc, lab) in zip(ax.ravel(), panels):
    tr, yr = (r["t"], r[key]) if key in ("ux", "uy") else (r["tf"], r[key])
    mr = (tr >= T0) & (tr <= T1)
    tt = ref["t"] + shift
    mf = (tt >= T0) & (tt <= T1)
    a.plot(tt[mf], ref[key][mf] * sc, color=C_REF, lw=1.4, label="Turek & Hron (2006)")
    a.plot(tr[mr], yr[mr] * sc, color=C_RUN, lw=1.4, ls=(0, (5, 2)), label="Present")
    a.set_xlim(T0, T1)
    a.set_xticks([34.0, 34.5, 35.0])
    a.set_ylabel(lab)
    a.minorticks_on()
for a in ax[1]:
    a.set_xlabel(r"$t$ (s)")
ax[0, 0].set_ylim(-30, 2)
ax[0, 0].set_yticks([-20, -10, 0])
ax[0, 1].set_ylim(-100, 100)
ax[0, 1].set_yticks([-80, -40, 0, 40, 80])
fig.legend(*ax[0, 0].get_legend_handles_labels(), loc="upper center", ncol=2,
           frameon=False, bbox_to_anchor=(0.55, 1.0), handlelength=2.2)

for a, lab in zip(ax.ravel(), "abcd"):
    a.text(0.0, 1.03, f"({lab})", transform=a.transAxes, ha="left", va="bottom")

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, f"validation_fsi2_turek.{ext}"), dpi=600)
print("saved", os.path.join(HERE, "validation_fsi2_turek.png"))
