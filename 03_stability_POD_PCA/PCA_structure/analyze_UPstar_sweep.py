#!/usr/bin/env python3
"""Extract the flutter onset UP* from the t/D=0.3 flexibility sweep.

Each case is released from a 1e-3 m deflection at t = T_RELEASE = 4 s (see
apply_initial_kick_process.py). After release the tip settles onto the least
stable coupled FSI mode, so

    u_y(t) - u_inf  ~  A * exp(sigma * t) * cos(omega * t + phi)

sigma < 0  -> the flag damps back down, flow-induced motion dies    (stable)
sigma > 0  -> the deflection grows on its own                       (FLUTTER)

The onset UP* is where sigma(UP*) crosses zero; this script interpolates that
crossing. sigma is measured three ways (Hilbert envelope, log-peak slope,
nonlinear least squares on the full waveform) and disagreement between them is
reported, because a single fit is easy to fool by the mean drift.

Usage
-----
    <coconut_env python> analyze_UPstar_sweep.py                 # all cases
    <coconut_env python> analyze_UPstar_sweep.py --t0 5 --t1 15  # pick the window
"""

import argparse
import os
import warnings

import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from coconut.examples.post_processing.post_processing import PostProcess

HERE = os.path.dirname(os.path.abspath(__file__))
T_RELEASE = 4.0          # s, kick ramp ends -> free evolution starts
KICK = 1.0e-3            # m, released amplitude
MESH_LIMIT = 5.5e-3      # m, hex mesh-motion failure (see triangular mesh notes)

CASES = [
    ('UP25', 25, 'openfoam2d_kratos_structure2d_t03d_UP25'),   # existing, unkicked
    ('UP35', 35, 'openfoam2d_kratos_structure2d_t03d_UP35'),
    ('UP50', 50, 'openfoam2d_kratos_structure2d_t03d_UP50'),
    ('UP70', 70, 'openfoam2d_kratos_structure2d_t03d_UP70'),
    ('UP100', 100, 'openfoam2d_kratos_structure2d_t03d_UP100'),
]

C = {25: '#6a6a66', 35: '#2a78d6', 50: '#1baf7a', 70: '#eb6834', 100: '#a4368f'}
INK, INK2, GRID = '#1a1a19', '#4a4a46', '#d8d8d2'


def tip_history(case_dir):
    """(t, u_y) of the flag tip, averaged over the plateEnd face nodes."""
    pickle_path = os.path.join(case_dir, 'case_results.pickle')
    if not os.path.isfile(pickle_path):
        return None, None
    pp = PostProcess(pickle_path)
    sub = pp.add_subset(interface='interface_x', model_part='plateEnd_input')
    uy = np.mean(sub.get_values('displacement', component='y'), axis=1)
    return sub.get_all_times(), uy


def fit_growth(t, u):
    """Return dict of sigma estimates [1/s] and the dominant frequency [Hz]."""
    from scipy.signal import hilbert
    out = {}
    if len(t) < 50:
        return out

    u = u - np.mean(u[-max(len(u) // 5, 1):])     # remove the settled offset
    dt = np.median(np.diff(t))

    # -- dominant frequency (drives which peaks are physical) ----------------
    win = np.hanning(len(u))
    spec = np.abs(np.fft.rfft(u * win))
    freq = np.fft.rfftfreq(len(u), dt)
    spec[0] = 0.0
    f_dom = freq[np.argmax(spec)]
    out['f'] = f_dom

    # -- 1. Hilbert envelope slope -------------------------------------------
    env = np.abs(hilbert(u))
    good = env > env.max() * 1e-6
    if good.sum() > 20:
        out['sigma_hilbert'] = np.polyfit(t[good], np.log(env[good]), 1)[0]

    # -- 2. slope through the log of successive |peaks| -----------------------
    from scipy.signal import find_peaks
    dist = max(int(0.5 / max(f_dom, 1e-6) / dt), 1) if f_dom > 0 else 1
    pk, _ = find_peaks(np.abs(u), distance=dist)
    if len(pk) > 3:
        amp = np.abs(u[pk])
        ok = amp > amp.max() * 1e-6
        if ok.sum() > 3:
            out['sigma_peaks'] = np.polyfit(t[pk][ok], np.log(amp[ok]), 1)[0]

    # -- 3. nonlinear fit of the full waveform -------------------------------
    from scipy.optimize import curve_fit

    def model(tt, a, s, w, p):
        return a * np.exp(s * tt) * np.cos(w * tt + p)

    try:
        p0 = [np.abs(u).max(), out.get('sigma_hilbert', 0.0), 2 * np.pi * max(f_dom, 1e-3), 0.0]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            popt, _ = curve_fit(model, t - t[0], u, p0=p0, maxfev=20000)
        out['sigma_fit'] = popt[1]
        out['f_fit'] = abs(popt[2]) / (2 * np.pi)
    except Exception:
        pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--t0', type=float, default=T_RELEASE + 1.0,
                    help='start of the fit window [s] (default: 1 s after release)')
    ap.add_argument('--t1', type=float, default=1e9, help='end of the fit window [s]')
    args = ap.parse_args()

    results, series = [], []
    for label, up, rel in CASES:
        case_dir = os.path.join(HERE, rel)
        t, u = tip_history(case_dir)
        if t is None:
            print(f'{label:>6}: no case_results.pickle yet')
            continue
        series.append((label, up, t, u))

        m = (t >= args.t0) & (t <= args.t1)
        if m.sum() < 50:
            print(f'{label:>6}: only t <= {t[-1]:.2f} s, fit window not reached yet')
            continue
        g = fit_growth(t[m], u[m])
        sigmas = [g[k] for k in ('sigma_hilbert', 'sigma_peaks', 'sigma_fit') if k in g]
        if not sigmas:
            print(f'{label:>6}: fit failed')
            continue
        results.append({
            'label': label, 'up': up, 't_end': t[-1],
            'sigma': float(np.median(sigmas)), 'spread': float(np.ptp(sigmas)),
            'f': g.get('f_fit', g.get('f', np.nan)),
            'amp_end': float(np.abs(u[m][-len(u[m]) // 10:]).max()),
        })

    if not results:
        print('\nNo case has reached the fit window yet. Re-run once t > '
              f'{args.t0:.1f} s.')
        return

    print(f'\n{"case":>6} {"UP*":>5} {"t_end":>7} {"sigma [1/s]":>13} {"spread":>9} '
          f'{"f [Hz]":>8} {"|u_y| [m]":>11}  verdict')
    print('-' * 82)
    for r in sorted(results, key=lambda x: x['up']):
        verdict = 'FLUTTER (growing)' if r['sigma'] > 0 else 'stable (decaying)'
        if r['amp_end'] > MESH_LIMIT:
            verdict += ' [past hex mesh limit -> rerun on triangular]'
        print(f'{r["label"]:>6} {r["up"]:>5} {r["t_end"]:>7.2f} {r["sigma"]:>13.4f} '
              f'{r["spread"]:>9.4f} {r["f"]:>8.4f} {r["amp_end"]:>11.3e}  {verdict}')
    print('-' * 82)

    # -- onset: where sigma(UP*) crosses zero --------------------------------
    rs = sorted(results, key=lambda x: x['up'])
    ups = np.array([r['up'] for r in rs], float)
    sig = np.array([r['sigma'] for r in rs], float)
    onset = None
    for i in range(len(rs) - 1):
        if sig[i] < 0 <= sig[i + 1] or sig[i] <= 0 < sig[i + 1]:
            onset = ups[i] + (ups[i + 1] - ups[i]) * (-sig[i]) / (sig[i + 1] - sig[i])
            break
    if onset is not None:
        print(f'\n>> flutter onset:  UP*_crit = {onset:.1f}   '
              f'(E = {6.390952e8 / onset ** 2:.4g} Pa, '
              f'KB = {(6.390952e8 / onset ** 2 / 1000) * (0.03 / 0.35) ** 3:.4f})')
    elif np.all(sig < 0):
        print(f'\n>> all cases stable up to UP* = {ups.max():g}: onset is HIGHER, '
              f'extend the sweep softer.')
    else:
        print(f'\n>> all cases unstable down to UP* = {ups.min():g}: onset is LOWER, '
              f'extend the sweep stiffer.')

    # ------------------------------------------------------------------ plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 4.8))
    for label, up, t, u in series:
        ax1.plot(t, u, lw=1.0, color=C.get(up, INK2), label=f'UP*={up}')
    ax1.axvline(T_RELEASE, color=INK2, ls='--', lw=0.9)
    ax1.annotate('release', (T_RELEASE, 0), xytext=(4, 6), textcoords='offset points',
                 fontsize=8, color=INK2)
    for s in (1, -1):
        ax1.axhline(s * MESH_LIMIT, color='#c0392b', ls=':', lw=0.9)
    ax1.set_xlabel('time [s]'), ax1.set_ylabel(r'tip $u_y$ [m]')
    ax1.set_title('Tip response after release', color=INK)
    ax1.legend(frameon=False, fontsize=8), ax1.grid(color=GRID, lw=0.5)

    ax2.axhline(0, color=INK2, lw=1.0)
    ax2.plot(ups, sig, 'o-', color='#2a78d6', lw=1.4, ms=6)
    if onset is not None:
        ax2.axvline(onset, color='#c0392b', ls='--', lw=1.0)
        ax2.annotate(f'onset UP*={onset:.1f}', (onset, 0), xytext=(6, 10),
                     textcoords='offset points', fontsize=9, color='#c0392b')
    ax2.set_xlabel('UP*'), ax2.set_ylabel(r'growth rate $\sigma$ [1/s]')
    ax2.set_title('Flutter boundary', color=INK), ax2.grid(color=GRID, lw=0.5)

    fig.tight_layout()
    out = os.path.join(HERE, 'UPstar_sweep_growth.png')
    fig.savefig(out, dpi=150)
    print(f'\nwrote {out}')


if __name__ == '__main__':
    main()
