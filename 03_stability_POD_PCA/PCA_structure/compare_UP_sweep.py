#!/usr/bin/env python3
"""
Step 3: cross-case comparison of the per-case PCA results over the U* sweep.

Reads cases/<tag>/pca_results.npz for every case of the sweep family (t/D = 0.3)
and writes, into sweep/:

  pca_UP_sweep.csv              one row per U*: energies, mode counts, tip stats
  fig_energy_vs_UP.png          mode-1/2/3 energy share and n90/n99 vs U*
  fig_frequency_vs_UP.png       tip FFT peak + mean instantaneous frequency vs U*
  fig_amplitude_vs_UP.png       tip peak-to-peak and final envelope vs U*
  fig_mode1_shapes.png          mode-1 shape for every U* on one axis
  fig_mode2_shapes.png          mode-2 shape for every U* on one axis
  fig_energy_spectra.png        energy spectrum of every case overlaid
  fig_phase_planes.png          a1-a2 phase plane, one panel per U*
  SWEEP_SUMMARY.txt

Usage:  python3 compare_UP_sweep.py [--family t03d]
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

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = json.load(open(os.path.join(HERE, 'cases.json')))

# See extract_beam_field.py: the output tree is on exFAT; stage writes locally.
STAGE = os.environ.get('PCA_STAGE_DIR') or tempfile.gettempdir()


def _stage_out(path, writer):
    os.makedirs(STAGE, exist_ok=True)
    tmp = os.path.join(STAGE, 'pca_stage_' + os.path.basename(path))
    writer(tmp)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    shutil.copyfile(tmp, path)
    os.remove(tmp)


def savefig(fig, path, **kw):
    _stage_out(path, lambda tmp: fig.savefig(tmp, **kw))


def write_text(path, text):
    _stage_out(path, lambda tmp: open(tmp, 'w').write(text))


def sign_fix(modes, P):
    """Fix the arbitrary SVD sign so mode shapes are comparable between cases:
    make the tip (last Top point) y-component positive."""
    out = modes.copy()
    for k in range(out.shape[1]):
        v = out[P:, k]
        j = int(np.argmax(np.abs(v)))
        if v[j] < 0:
            out[:, k] *= -1
    return out


def load(family):
    rows = []
    for c in CFG['cases']:
        if c['family'] != family:
            continue
        f = os.path.join(HERE, 'cases', c['tag'], 'pca_results.npz')
        if not os.path.exists(f):
            print(f"  (missing {c['tag']}, skipped)")
            continue
        r = dict(np.load(f, allow_pickle=True))
        r['UP'] = int(r['UP'])
        r['tag'] = str(r['tag'])
        r['modes'] = sign_fix(r['modes'], int(r['P']))
        rows.append(r)
    rows.sort(key=lambda r: r['UP'])
    return rows


def main(argv):
    family = CFG['sweep_family']
    for a in argv:
        if a.startswith('--family'):
            family = a.split('=')[-1] if '=' in a else argv[argv.index(a) + 1]
    rows = load(family)
    if not rows:
        sys.exit('no pca_results.npz found - run pca_analysis.py first')
    sdir = os.path.join(HERE, 'sweep')
    os.makedirs(sdir, exist_ok=True)
    UP = np.array([r['UP'] for r in rows], float)
    cols = plt.cm.viridis(np.linspace(0, .9, len(rows)))

    # ---------------- CSV ----------------
    hdr = ("UP,tD,tag,Kw,t_start,t_end,dt,P,mode1_pct,mode2_pct,mode3_pct,"
           "cum2_pct,n90,n99,f_dom_Hz,f_inst_Hz,tip_mean_m,tip_p2p_m,"
           "tip_env_final_m,tip_env_first_m,env_trend")
    lines = [hdr]
    for r in rows:
        env, t = r['env'], r['t_window']
        n = max(1, len(env) // 10)
        e0, e1 = float(env[:n].mean()), float(env[-n:].mean())
        trend = 'growing' if e1 > 1.05 * e0 else ('decaying' if e1 < 0.95 * e0 else 'saturated')
        lines.append(",".join([
            f"{r['UP']}", f"{float(r['tD'])}", r['tag'], f"{int(r['Kw'])}",
            f"{t[0]:.4f}", f"{t[-1]:.4f}", f"{float(r['dt']):g}", f"{int(r['P'])}",
            f"{100*r['relE'][0]:.4f}", f"{100*r['relE'][1]:.4f}", f"{100*r['relE'][2]:.4f}",
            f"{100*r['cumE'][1]:.4f}", f"{int(r['n90'])}", f"{int(r['n99'])}",
            f"{float(r['f_dom']):.5f}", f"{float(r['f_inst_mean']):.5f}",
            f"{r['tip_uy'].mean():.6e}", f"{np.ptp(r['tip_uy']):.6e}",
            f"{e1:.6e}", f"{e0:.6e}", trend]))
    write_text(os.path.join(sdir, 'pca_UP_sweep.csv'), "\n".join(lines) + "\n")

    # ---------------- energy vs U* ----------------
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for k, lab in enumerate(['mode 1', 'mode 2', 'mode 3']):
        ax[0].plot(UP, [100 * r['relE'][k] for r in rows], 'o-', label=lab)
    ax[0].set_xlabel('$U^*$'); ax[0].set_ylabel('energy share [%]')
    ax[0].set_yscale('log'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.3)
    ax[1].plot(UP, [int(r['n90']) for r in rows], 's-', label='modes for 90%')
    ax[1].plot(UP, [int(r['n99']) for r in rows], '^-', label='modes for 99%')
    ax[1].set_xlabel('$U^*$'); ax[1].set_ylabel('# modes')
    ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
    fig.suptitle(f'PCA energy distribution vs $U^*$  (t/D = {rows[0]["tD"]})')
    fig.tight_layout(); savefig(fig, f'{sdir}/fig_energy_vs_UP.png', dpi=150)
    savefig(fig, f'{sdir}/fig_energy_vs_UP.pdf'); plt.close(fig)

    # ---------------- frequency vs U* ----------------
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(UP, [float(r['f_dom']) for r in rows], 'o-', label='tip FFT peak')
    ax.plot(UP, [float(r['f_inst_mean']) for r in rows], 's--',
            label='mean instantaneous (Hilbert)')
    ax.set_xlabel('$U^*$'); ax.set_ylabel('f [Hz]'); ax.grid(alpha=.3)
    ax.legend(fontsize=8); ax.set_title('Tip oscillation frequency vs $U^*$')
    fig.tight_layout(); savefig(fig, f'{sdir}/fig_frequency_vs_UP.png', dpi=150)
    savefig(fig, f'{sdir}/fig_frequency_vs_UP.pdf'); plt.close(fig)

    # ---------------- amplitude vs U* ----------------
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.semilogy(UP, [np.ptp(r['tip_uy']) for r in rows], 'o-', label='tip $u_y$ peak-to-peak')
    ax.semilogy(UP, [float(r['env'][-1]) for r in rows], 's--', label='final Hilbert envelope')
    ax.set_xlabel('$U^*$'); ax.set_ylabel('amplitude [m]'); ax.grid(alpha=.3, which='both')
    ax.legend(fontsize=8); ax.set_title('Tip oscillation amplitude vs $U^*$')
    fig.tight_layout(); savefig(fig, f'{sdir}/fig_amplitude_vs_UP.png', dpi=150)
    savefig(fig, f'{sdir}/fig_amplitude_vs_UP.pdf'); plt.close(fig)

    # ---------------- mode shapes overlaid ----------------
    for k in (0, 1):
        fig, ax = plt.subplots(figsize=(8.5, 3.4))
        for r, c in zip(rows, cols):
            X0, P = r['X0'], int(r['P'])
            vx, vy = r['modes'][:P, k], r['modes'][P:, k]
            s = 0.15 * np.ptp(X0[:, 0]) / max(np.abs(np.hstack([vx, vy])).max(), 1e-16)
            ax.plot(X0[:, 0] + s * vx, X0[:, 1] + s * vy, color=c, lw=1.3,
                    label=f"$U^*$={r['UP']} ({100*r['relE'][k]:.1f}%)")
        ax.plot(rows[0]['X0'][:, 0], rows[0]['X0'][:, 1], c='0.75', lw=1, zorder=0)
        ax.set_aspect('equal'); ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
        ax.legend(fontsize=7, ncol=2); ax.set_title(f'PCA mode {k+1} shape across the $U^*$ sweep')
        fig.tight_layout(); savefig(fig, f'{sdir}/fig_mode{k+1}_shapes.png', dpi=150)
        savefig(fig, f'{sdir}/fig_mode{k+1}_shapes.pdf'); plt.close(fig)

    # ---------------- energy spectra overlaid ----------------
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for r, c in zip(rows, cols):
        n = min(15, len(r['relE']))
        ax.semilogy(np.arange(1, n + 1), 100 * r['relE'][:n], 'o-', color=c,
                    ms=3.5, lw=1, label=f"$U^*$={r['UP']}")
    ax.set_xlabel('mode'); ax.set_ylabel('energy share [%]'); ax.grid(alpha=.3)
    ax.legend(fontsize=7, ncol=2); ax.set_title('PCA energy spectra across the $U^*$ sweep')
    fig.tight_layout(); savefig(fig, f'{sdir}/fig_energy_spectra.png', dpi=150)
    savefig(fig, f'{sdir}/fig_energy_spectra.pdf'); plt.close(fig)

    # ---------------- phase planes ----------------
    n = len(rows)
    nc = min(4, n); nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.0 * nc, 3.0 * nr), squeeze=False)
    for a in axs.ravel()[n:]:
        a.axis('off')
    for a, r, c in zip(axs.ravel(), rows, cols):
        a.plot(r['coeffs'][:, 0], r['coeffs'][:, 1], lw=.4, color=c)
        a.set_title(f"$U^*$={r['UP']}", fontsize=9)
        a.set_xlabel('$a_1$'); a.set_ylabel('$a_2$'); a.grid(alpha=.3)
        a.ticklabel_format(style='sci', scilimits=(-2, 2), axis='both')
    fig.suptitle('$a_1$-$a_2$ phase planes across the $U^*$ sweep')
    fig.tight_layout(); savefig(fig, f'{sdir}/fig_phase_planes.png', dpi=150)
    savefig(fig, f'{sdir}/fig_phase_planes.pdf'); plt.close(fig)

    # ---------------- text summary ----------------
    out = [f"PCA of the flap-surface displacement field - U* sweep (family {family})",
           f"transient cut: first {100*CFG['transient_fraction']:.0f}% of each record discarded",
           "",
           f"{'U*':>4} {'mode1%':>9} {'mode2%':>9} {'cum2%':>8} {'n90':>4} {'n99':>4} "
           f"{'f_FFT[Hz]':>10} {'tip p2p[m]':>12} {'env trend':>10}"]
    for r, ln in zip(rows, lines[1:]):
        f = ln.split(',')
        out.append(f"{r['UP']:>4} {float(f[8]):>9.3f} {float(f[9]):>9.3f} "
                   f"{float(f[11]):>8.3f} {int(f[12]):>4} {int(f[13]):>4} "
                   f"{float(f[14]):>10.4f} {float(f[17]):>12.4e} {f[20]:>10}")
    txt = "\n".join(out) + "\n"
    write_text(os.path.join(sdir, 'SWEEP_SUMMARY.txt'), txt)
    print(txt)
    print(f"wrote {sdir}")


if __name__ == '__main__':
    main(sys.argv[1:])
