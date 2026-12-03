#!/usr/bin/env python3
"""
Step 2 of the flap-PCA pipeline: beam_field.npz -> pca_results.npz + figures/

PCA (== POD) of the flap-surface displacement field.  The snapshot matrix is the
mean-removed displacement of the P ordered surface points, both components
stacked, over a time window that excludes the startup transient:

    X (Kw, M=2P) = [ Ux - mean_x | Uy - mean_y ]
    X = U S V^T   ->  modes = V (spatial), coeffs = U S (temporal), energy = S^2

Outputs fig1..fig9 exactly as the original pipeline:
  1 mean shape   2 energy spectrum   3 mode shapes   4 temporal coefficients
  5 spectra      6 a1-a2 phase plane 7 reconstruction error
  8 tip Hilbert envelope + instantaneous frequency    9 oscillation phase

Usage:  python3 pca_analysis.py <tag> [<tag> ...]   (default: every case extracted)
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import hilbert

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = json.load(open(os.path.join(HERE, 'cases.json')))
N_MODE_PLOT = 4
# pca_results.npz keeps only the leading modes/coefficients: beyond ~mode 5 the
# energy share is below 1e-6 and storing all 404 of them on the (very slow)
# exFAT results drive costs hundreds of MB for nothing.  The FULL sigma/energy/
# relE/cumE spectra are always kept.
N_KEEP = int(CFG.get('keep_modes', 25))
CACHE = os.environ.get('PCA_CACHE_DIR') or CFG.get(
    'beam_cache_dir', os.path.join(HERE, 'cache'))

# See extract_beam_field.py: the output tree is on exFAT, where many small
# writes are pathologically slow, so files are staged on local disk first.
STAGE = os.environ.get('PCA_STAGE_DIR') or tempfile.gettempdir()


def _stage_out(path, writer):
    os.makedirs(STAGE, exist_ok=True)
    tmp = os.path.join(STAGE, 'pca_stage_' + os.path.basename(path))
    writer(tmp)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    shutil.copyfile(tmp, path)
    os.remove(tmp)


def save_npz(path, **arrays):
    # path already ends in .npz, so np.savez will not append a second suffix
    _stage_out(path, lambda tmp: np.savez(tmp, **arrays))


def savefig(fig, path, **kw):
    _stage_out(path, lambda tmp: fig.savefig(tmp, **kw))


def write_text(path, text):
    _stage_out(path, lambda tmp: open(tmp, 'w').write(text))


def dominant_frequency(sig, dt):
    """Peak of the one-sided FFT amplitude spectrum, ignoring the DC bin."""
    s = sig - sig.mean()
    n = len(s)
    w = np.hanning(n)
    A = np.abs(np.fft.rfft(s * w))
    f = np.fft.rfftfreq(n, dt)
    k = 1 + int(np.argmax(A[1:]))
    return float(f[k]), f, A


def analyse(tag):
    cdir = os.path.join(HERE, 'cases', tag)
    bf = np.load(os.path.join(CACHE, tag, 'beam_field.npz'), allow_pickle=True)
    X0, t, Ux, Uy = bf['X0'], bf['t'], bf['Ux'], bf['Uy']
    dt = float(bf['dt'])
    tip_idx = int(bf['tip_idx'])
    P = X0.shape[0]
    M = 2 * P

    # --- transient cut ------------------------------------------------------
    frac = CFG['transient_fraction']
    i0 = int(round(frac * len(t)))
    tw = t[i0:]
    Uxw, Uyw = Ux[i0:], Uy[i0:]
    Kw = len(tw)

    # --- PCA ----------------------------------------------------------------
    mean_x = Uxw.mean(axis=0)
    mean_y = Uyw.mean(axis=0)
    Xm = np.hstack([Uxw - mean_x, Uyw - mean_y])          # (Kw, M)

    U, sigma, Vt = np.linalg.svd(Xm, full_matrices=False)
    modes = Vt.T                                           # (M, r) spatial modes
    coeffs = U * sigma                                     # (Kw, r) temporal
    energy = sigma ** 2
    relE = energy / energy.sum()
    cumE = np.cumsum(relE)
    n90 = int(np.searchsorted(cumE, 0.90) + 1)
    n99 = int(np.searchsorted(cumE, 0.99) + 1)

    # --- tip signal, Hilbert ------------------------------------------------
    tip_uy = Uyw[:, tip_idx].copy()
    f_dom, f_axis, A_tip = dominant_frequency(tip_uy, dt)
    ana = hilbert(tip_uy - tip_uy.mean())
    env = np.abs(ana)
    phase = np.unwrap(np.angle(ana))
    inst_freq = np.gradient(phase, dt) / (2 * np.pi)
    # Amplitude-weighted mean: the Hilbert phase derivative is meaningless where
    # the envelope collapses, so weight by env**2 and drop the non-physical band.
    good = (inst_freq > 0) & (inst_freq < 0.5 / dt)
    f_inst_mean = (float(np.average(inst_freq[good], weights=env[good] ** 2))
                   if good.any() else float('nan'))

    res = dict(
        case=str(bf['case']), tag=tag, UP=int(bf['UP']), tD=float(bf['tD']),
        t_window=tw, dt=dt, X0=X0, P=P, M=M, Kw=Kw,
        mean_x=mean_x, mean_y=mean_y,
        sigma=sigma, energy=energy, relE=relE, cumE=cumE,
        modes=modes[:, :N_KEEP], coeffs=coeffs[:, :N_KEEP], n90=n90, n99=n99,
        tip_idx=tip_idx, tip_uy=tip_uy, env=env, phase=phase,
        inst_freq=inst_freq, f_dom=f_dom, f_inst_mean=f_inst_mean)
    save_npz(os.path.join(cdir, 'pca_results.npz'), **res)

    make_figures(cdir, tag, res, f_axis, A_tip)
    write_summary(cdir, tag, res, bf)
    print(f"[{tag}] Kw={Kw} ({tw[0]:.3f}-{tw[-1]:.3f}s)  mode1={100*relE[0]:.2f}%  "
          f"mode2={100*relE[1]:.2f}%  n90={n90} n99={n99}  "
          f"f_dom={f_dom:.4f} Hz  f_inst={f_inst_mean:.4f} Hz", flush=True)
    return res


def deformed(X0, mean_x, mean_y, vx, vy, scale):
    return X0[:, 0] + mean_x + scale * vx, X0[:, 1] + mean_y + scale * vy


def make_figures(cdir, tag, r, f_axis, A_tip):
    fdir = os.path.join(cdir, 'figures')
    os.makedirs(fdir, exist_ok=True)
    X0, P = r['X0'], r['P']
    ttl = f"{tag}  (U*={r['UP']}, t/D={r['tD']})"

    # fig1 - mean deformed shape
    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.plot(X0[:, 0], X0[:, 1], '-', c='0.7', lw=1, label='undeformed')
    ax.plot(X0[:, 0] + r['mean_x'], X0[:, 1] + r['mean_y'], '-', c='C0', lw=1.6,
            label='mean deformed')
    ax.plot(*deformed(X0, r['mean_x'], r['mean_y'], 0, 0, 0)[0:2], alpha=0)
    ax.set_aspect('equal'); ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
    ax.set_title(f'Mean flap shape - {ttl}'); ax.legend(fontsize=8)
    fig.tight_layout(); savefig(fig, f'{fdir}/fig1_mean_shape.png', dpi=150); plt.close(fig)

    # fig2 - energy spectrum
    n = min(20, len(r['relE']))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    ax[0].semilogy(np.arange(1, n + 1), 100 * r['relE'][:n], 'o-')
    ax[0].set_xlabel('mode'); ax[0].set_ylabel('energy [%]'); ax[0].grid(alpha=.3)
    ax[1].plot(np.arange(1, n + 1), 100 * r['cumE'][:n], 's-')
    ax[1].axhline(90, ls='--', c='r', lw=.8); ax[1].axhline(99, ls=':', c='r', lw=.8)
    ax[1].set_xlabel('mode'); ax[1].set_ylabel('cumulative [%]'); ax[1].grid(alpha=.3)
    fig.suptitle(f'PCA energy - {ttl}  (n90={r["n90"]}, n99={r["n99"]})')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig2_energy.png', dpi=150); plt.close(fig)

    # fig3 - mode shapes (deformed-shape view, symmetric +/- scaling).
    # Every mode is drawn at the same displacement scale and in the same frame,
    # so panels can be compared by eye.
    span = max(np.ptp(X0[:, 0]), 1e-9)
    fig, axs = plt.subplots(N_MODE_PLOT, 1, figsize=(8, 2.1 * N_MODE_PLOT), sharex=True)
    curves = []
    for k in range(N_MODE_PLOT):
        vx, vy = r['modes'][:P, k], r['modes'][P:, k]
        s = 0.15 * span / max(np.abs(np.hstack([vx, vy])).max(), 1e-16)
        curves.append([deformed(X0, r['mean_x'], r['mean_y'], vx, vy, sg * s)
                       for sg in (+1, -1)])
    allx = np.concatenate([c[0] for cc in curves for c in cc] + [X0[:, 0]])
    ally = np.concatenate([c[1] for cc in curves for c in cc] + [X0[:, 1]])
    padx, pady = 0.03 * np.ptp(allx), 0.08 * np.ptp(ally)
    for k, a in enumerate(axs):
        a.plot(X0[:, 0] + r['mean_x'], X0[:, 1] + r['mean_y'], c='0.75', lw=1)
        for (cx, cy), c in zip(curves[k], ('C3', 'C0')):
            a.plot(cx, cy, c=c, lw=1.3)
        a.set_xlim(allx.min() - padx, allx.max() + padx)
        a.set_ylim(ally.min() - pady, ally.max() + pady)
        a.set_aspect('equal'); a.set_ylabel('y [m]')
        a.set_title(f'Mode {k+1}: {100*r["relE"][k]:.2f} %', fontsize=9)
    axs[-1].set_xlabel('x [m]')
    fig.suptitle(f'PCA mode shapes - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig3_modes.png', dpi=150); plt.close(fig)

    # fig4 - temporal coefficients
    fig, axs = plt.subplots(N_MODE_PLOT, 1, figsize=(9, 1.9 * N_MODE_PLOT), sharex=True)
    for k in range(N_MODE_PLOT):
        axs[k].plot(r['t_window'], r['coeffs'][:, k], lw=.8)
        axs[k].set_ylabel(f'$a_{k+1}$'); axs[k].grid(alpha=.3)
    axs[-1].set_xlabel('t [s]')
    fig.suptitle(f'PCA temporal coefficients - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig4_temporal.png', dpi=150); plt.close(fig)

    # fig5 - spectra of a_k and of the tip signal
    fig, ax = plt.subplots(figsize=(8, 4))
    for k in range(N_MODE_PLOT):
        fk, f, A = dominant_frequency(r['coeffs'][:, k], r['dt'])
        ax.semilogy(f, A / max(A.max(), 1e-300),
                    lw=.9, label=f'$a_{k+1}$  ({fk:.3f} Hz)')
    ax.semilogy(f_axis, A_tip / max(A_tip.max(), 1e-300), 'k--', lw=1.1,
                label=f'tip $u_y$  ({r["f_dom"]:.3f} Hz)')
    ax.set_xlim(0, min(12, f_axis[-1])); ax.set_ylim(1e-6, 2)
    ax.set_xlabel('f [Hz]'); ax.set_ylabel('normalised amplitude')
    ax.legend(fontsize=8); ax.grid(alpha=.3)
    ax.set_title(f'Spectra - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig5_spectra.png', dpi=150); plt.close(fig)

    # fig6 - a1-a2 phase plane
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot(r['coeffs'][:, 0], r['coeffs'][:, 1], lw=.5, c='C0')
    ax.set_xlabel('$a_1$'); ax.set_ylabel('$a_2$'); ax.set_aspect('equal')
    ax.grid(alpha=.3); ax.set_title(f'Phase plane - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig6_phase_a1a2.png', dpi=150); plt.close(fig)

    # fig7 - reconstruction error vs number of modes
    nmax = min(20, r['modes'].shape[1])
    tot = r['energy'].sum()
    err = np.sqrt(np.maximum(1.0 - r['cumE'][:nmax], 0.0))
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.semilogy(np.arange(1, nmax + 1), 100 * err, 'o-')
    ax.set_xlabel('modes retained'); ax.set_ylabel('relative RMS error [%]')
    ax.grid(alpha=.3); ax.set_title(f'Reconstruction error - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig7_recon_error.png', dpi=150); plt.close(fig)

    # fig8 - tip signal, Hilbert envelope, instantaneous frequency
    fig, axs = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True)
    axs[0].plot(r['t_window'], r['tip_uy'], lw=.7, label='tip $u_y$')
    m = r['tip_uy'].mean()
    axs[0].plot(r['t_window'], m + r['env'], 'r', lw=1)
    axs[0].plot(r['t_window'], m - r['env'], 'r', lw=1, label='Hilbert envelope')
    axs[0].set_ylabel('$u_y$ [m]'); axs[0].legend(fontsize=8); axs[0].grid(alpha=.3)
    axs[1].plot(r['t_window'], r['inst_freq'], lw=.7)
    axs[1].axhline(r['f_dom'], ls='--', c='r', lw=.9,
                   label=f'FFT peak {r["f_dom"]:.3f} Hz')
    fin = r['inst_freq'][np.isfinite(r['inst_freq'])]
    if fin.size:
        lo, hi = np.percentile(fin, [1, 99])
        axs[1].set_ylim(min(lo, 0), max(hi, 2 * r['f_dom']))
    axs[1].set_xlabel('t [s]'); axs[1].set_ylabel('$f_{inst}$ [Hz]')
    axs[1].legend(fontsize=8); axs[1].grid(alpha=.3)
    fig.suptitle(f'Tip envelope / instantaneous frequency - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig8_hilbert_envelope.png', dpi=150); plt.close(fig)

    # fig9 - oscillation phase: analytic orbit and phase-velocity orbit
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.4))
    sig = r['tip_uy'] - r['tip_uy'].mean()
    axs[0].plot(sig, np.imag(hilbert(sig)), lw=.5)
    axs[0].set_xlabel('$u_y\'$'); axs[0].set_ylabel('$H[u_y\']$')
    axs[0].set_aspect('equal'); axs[0].grid(alpha=.3); axs[0].set_title('analytic orbit')
    axs[1].plot(sig, np.gradient(sig, r['dt']), lw=.5, c='C1')
    axs[1].set_xlabel('$u_y\'$'); axs[1].set_ylabel('$\\dot u_y$')
    axs[1].grid(alpha=.3); axs[1].set_title('phase-velocity orbit')
    fig.suptitle(f'Oscillation phase - {ttl}')
    fig.tight_layout(); savefig(fig, f'{fdir}/fig9_oscillation_phase.png', dpi=150); plt.close(fig)


def write_summary(cdir, tag, r, bf):
    lines = [
        f"Case: {tag}   ({r['case']})",
        f"U* = {r['UP']}   t/D = {r['tD']}   E = {float(bf['E']):.6g} Pa",
        f"Source pickle: {str(bf['pickle_file'])}",
        f"Raw dt = {float(bf['dt_raw']):g} s, stride {int(bf['stride'])} -> "
        f"analysis dt = {r['dt']:g} s",
        f"Snapshots used: {r['Kw']}  ({r['t_window'][0]:.4f} ... {r['t_window'][-1]:.4f} s)",
        f"Surface points: {r['P']}   DOF: {r['M']}   tip index: {r['tip_idx']}",
        "",
        f"Tip u_y: mean={r['tip_uy'].mean():.6e} m  "
        f"peak-to-peak={np.ptp(r['tip_uy']):.6e} m  "
        f"final envelope={r['env'][-1]:.6e} m",
        f"Tip frequency: FFT peak = {r['f_dom']:.5f} Hz, "
        f"mean instantaneous = {r['f_inst_mean']:.5f} Hz",
        f"Modes for 90% / 99% energy: {r['n90']} / {r['n99']}",
        "",
        f"HIGHEST-ENERGY MODE: Mode 1  ({100*r['relE'][0]:.4f} %)",
        "",
        f"{'Mode':>4} {'Energy[%]':>15} {'Cumulative[%]':>20}",
    ]
    for k in range(min(15, len(r['relE']))):
        lines.append(f"{k+1:>4} {100*r['relE'][k]:>15.6e} {100*r['cumE'][k]:>20.4f}")
    txt = "\n".join(lines) + "\n"
    write_text(os.path.join(cdir, 'SUMMARY.txt'), txt)


def main(argv):
    tags = [a for a in argv if not a.startswith('--')]
    if not tags:
        tags = [c['tag'] for c in CFG['cases']
                if os.path.exists(os.path.join(CACHE, c['tag'], 'beam_field.npz'))]
    for tag in tags:
        analyse(tag)


if __name__ == '__main__':
    main(sys.argv[1:])
