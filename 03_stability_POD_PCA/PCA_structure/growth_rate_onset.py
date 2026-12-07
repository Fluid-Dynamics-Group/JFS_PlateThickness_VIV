#!/usr/bin/env python3
"""
Onset of self-excited flag flapping: growth rate sigma(U*) and its zero crossing.

Every case in the t/D = 0.3 sweep is released with the same 0.001 m initial kick
(apply_initial_kick_process.py, ramped in over 4 s), so the sign and magnitude of
the exponential growth rate of the tip oscillation are directly comparable across
U*.  The critical reduced velocity is where sigma(U*) = 0 -- that is the number
this sweep is trying to pin down, and it is far more sensitive than waiting to
see whether a case saturates: a marginally sub- and super-critical flag look
identical for the first ~15 s.

Method per case:
  1. tip transverse displacement y_tip(t)      (tip_cache/tip_<TAG>.npz)
  2. remove the slow static deflection with a 2 s moving average  -> osc(t)
     (without this the drifting mean swamps a decaying oscillation and the fit
      returns the wrong SIGN -- it did, for UP25)
  3. envelope = local peaks of |osc|
  4. least-squares fit of ln(envelope) vs t over the linear regime:
     t >= 5 s (kick ramp and inlet ramp both finished) and envelope < 0.15 D
     (below the amplitude where the response saturates)

Usage:  growth_rate_onset.py            (all cases that have a cache)
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

import os
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = P('/media/iman/data/coconut/examples/turek')
CACHE = os.path.join(BASE, 'tip_cache')
OUT = os.path.join(BASE, 'growth_rate_onset_t03d.png')

D = 0.1
T_FIT_START = 5.0          # kick ramp ends at 4 s, inlet ramp at 4 s
A_FIT_MAX = 0.15 * D       # above this the response is no longer linear
DETREND_S = 2.0

CASES = [                  # tag, U*, f_n [Hz], colour
    ('UP25', 25, 0.4000, '#2a78d6'),
    ('UP30', 30, 0.3333, '#eda100'),
    ('UP35', 35, 0.2857, '#1baf7a'),
    ('UP50', 50, 0.2000, '#eb6834'),
    ('UP70', 70, 0.1429, '#4a3aa7'),
    ('UP100', 100, 0.1000, '#e34948'),
]


def growth_rate(t, uy):
    """Exponential growth rate [1/s] of the tip oscillation envelope."""
    dt = t[1] - t[0]
    osc = uy - uniform_filter1d(uy, int(DETREND_S / dt), mode='nearest')
    idx, _ = find_peaks(np.abs(osc), distance=int(0.15 / dt))
    tp, ap = t[idx], np.abs(osc)[idx]
    m = (tp >= T_FIT_START) & (ap > 1e-7) & (ap < A_FIT_MAX)
    if m.sum() < 5:
        return None
    slope, icpt = np.polyfit(tp[m], np.log(ap[m]), 1)
    return dict(sigma=slope, icpt=icpt, tp=tp[m], ap=ap[m],
                t0=tp[m].min(), t1=tp[m].max(), n=int(m.sum()))


rows = []
for tag, up, fn, colour in CASES:
    path = os.path.join(CACHE, f'tip_{tag}.npz')
    if not os.path.isfile(path):
        print(f'{tag}: no cache (run extract_tip_displacement.py {tag}), skipped')
        continue
    z = np.load(path)
    g = growth_rate(z['t'], z['uy'])
    if g is None:
        print(f'{tag}: too few envelope peaks in the fit window, skipped')
        continue
    g.update(tag=tag, up=up, fn=fn, colour=colour, t_end=float(z['t'][-1]))
    rows.append(g)
    print(f'{tag}: U*={up:3d}  sigma = {g["sigma"]:+.4f} 1/s  '
          f'(sigma/f_n = {g["sigma"] / fn:+.3f})  fit {g["t0"]:.2f}-{g["t1"]:.2f} s, '
          f'{g["n"]} peaks   -> {"GROWING" if g["sigma"] > 0 else "decaying"}')

rows.sort(key=lambda r: r['up'])
u = np.array([r['up'] for r in rows], float)
s = np.array([r['sigma'] for r in rows])

crossings = []
for j in np.where(np.diff(np.sign(s)))[0]:
    u0 = u[j] - s[j] * (u[j + 1] - u[j]) / (s[j + 1] - s[j])
    crossings.append((u[j], u[j + 1], u0))
    print(f'\nsigma changes sign between U* = {u[j]:.0f} and {u[j + 1]:.0f}'
          f'   ->  critical U* ~ {u0:.1f}  (linear interpolation)')

# ----------------------------------------------------------------- figure ---
plt.rcParams.update({
    'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 10,
    'axes.edgecolor': '#8a8a85', 'axes.linewidth': 0.8,
    'xtick.color': '#52514e', 'ytick.color': '#52514e',
    'text.color': '#0b0b0b', 'axes.labelcolor': '#0b0b0b',
    'figure.facecolor': '#fcfcfb', 'axes.facecolor': '#fcfcfb',
    'legend.frameon': False,
})
fig, (ax_e, ax_s) = plt.subplots(1, 2, figsize=(12.0, 5.2))
fig.subplots_adjust(left=0.075, right=0.98, top=0.86, bottom=0.20, wspace=0.22)

for ax in (ax_e, ax_s):
    ax.grid(True, color='#dedcd6', lw=0.6)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)

# (a) envelopes and their fits
for k, r in enumerate(rows):
    ax_e.semilogy(r['tp'], r['ap'] / D, 'o', ms=4, color=r['colour'], alpha=0.55,
                  label=f"$U^*$ = {r['up']}")
    tt = np.linspace(r['t0'], r['t1'], 20)
    ax_e.semilogy(tt, np.exp(r['icpt'] + r['sigma'] * tt) / D, '-',
                  color=r['colour'], lw=1.8)
    ax_e.annotate(rf"$\sigma$ = {r['sigma']:+.2f} s$^{{-1}}$",
                  (r['t1'], np.exp(r['icpt'] + r['sigma'] * r['t1']) / D),
                  textcoords='offset points', xytext=(8, [-2, 12, -14, 12, -14][k % 5]),
                  va='center', fontsize=9, color=r['colour'], fontweight='bold')
ax_e.set_xlabel('time  [s]')
ax_e.set_ylabel(r'tip oscillation envelope  $|y_{osc}|/D$')
ax_e.set_title('(a)  envelope of the kicked response (log scale) + exponential fit', loc='left')
ax_e.set_xlim(T_FIT_START - 0.5, max(r['t1'] for r in rows) + 4.5)
ax_e.legend(loc='lower right', fontsize=9, ncol=2)

# (b) sigma vs U*
ax_s.axhline(0, color='#52514e', lw=1.0, ls=':')
ax_s.plot(u, s, '-', color='#8a8a85', lw=1.2, zorder=1)
for r in rows:
    ax_s.plot(r['up'], r['sigma'], 'o', ms=11, color=r['colour'],
              mec='#fcfcfb', mew=1.5, zorder=3)
    ax_s.annotate(f"{r['sigma']:+.2f}", (r['up'], r['sigma']),
                  textcoords='offset points', xytext=(0, 13), ha='center',
                  fontsize=9, color=r['colour'], fontweight='bold')
for ulo, uhi, u0 in crossings:
    ax_s.axvline(u0, color='#e34948', ls='--', lw=1.2)
    ax_s.annotate(rf'critical $U^*\approx${u0:.0f}', (u0, s.max() * 0.30),
                  textcoords='offset points', xytext=(-8, 0), ha='right',
                  fontsize=10.5, color='#e34948', fontweight='bold')
ax_s.set_xlabel(r'$U^{*} = U/(f_n D)$')
ax_s.set_ylabel(r'growth rate  $\sigma$  [s$^{-1}$]')
ax_s.set_title(r'(b)  $\sigma(U^*)$ — zero crossing = onset of flapping', loc='left')
ax_s.set_ylim(min(s.min() * 1.7, -0.1), s.max() * 1.30)
ax_s.fill_between([u.min() - 5, u.max() + 5], ax_s.get_ylim()[0], 0,
                  color='#8a8a85', alpha=0.08, lw=0)
ax_s.set_xlim(u.min() - 5, u.max() + 5)
ax_s.annotate('decaying', (u.min() - 3.5, s.min() * 1.35), fontsize=9, color='#52514e')

fig.suptitle('Turek FSI, flexible flag  t/D = 0.3, Re = 151  —  onset of self-excited flapping',
             fontsize=12.5, y=0.965)
fig.text(0.075, 0.065,
         f'Growth rate from a least-squares fit of ln(envelope) over t >= {T_FIT_START:.0f} s '
         f'(after the 4 s kick and inlet ramps), envelope < {A_FIT_MAX / D:.2f} D; static '
         'deflection removed first with a 2 s moving average.',
         fontsize=8.5, color='#52514e')
fig.text(0.075, 0.035,
         'All cases share the same 0.001 m kick, so sigma is comparable across U*. '
         'Sub- and super-critical flags look alike by amplitude for ~15 s; the sign of sigma '
         'separates them in ~6 s.',
         fontsize=8.5, color='#52514e')

fig.savefig(OUT, dpi=200)
fig.savefig(OUT.replace('.png', '.pdf'))
with open(OUT.replace('.png', '.csv'), 'w') as fh:
    fh.write('U_star,f_n_Hz,sigma_1_per_s,sigma_over_fn,fit_t0_s,fit_t1_s,n_peaks,t_end_s\n')
    for r in rows:
        fh.write(f"{r['up']},{r['fn']},{r['sigma']:.5f},{r['sigma'] / r['fn']:.5f},"
                 f"{r['t0']:.2f},{r['t1']:.2f},{r['n']},{r['t_end']:.2f}\n")
print('written:', OUT)
