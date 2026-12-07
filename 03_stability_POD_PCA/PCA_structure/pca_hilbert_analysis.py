#!/usr/bin/env python3
"""
pca_hilbert_analysis.py
=======================
POD / PCA analysis of the Turek FSI flap surface displacement field for a
single CoCoNuT case, *plus* Hilbert-transform diagnostics (instantaneous
amplitude/envelope, instantaneous phase & frequency) and oscillation /
phase-portrait plots.

Usage
-----
    python3 pca_hilbert_analysis.py <case_dir> [t_start]

    <case_dir>   path of a turek case holding  case_results.pickle
    t_start      [s] start of the analysis window (skip startup transient).
                 Default: 30%% of the total record length.

Outputs   ->  <case_dir>/pca_analysis/
    beam_field.npz / beam_field.mat   raw extracted surface field
    pca_results.npz                   modes, coeffs, energies, hilbert data
    figures/*.png                     all diagnostic figures

The flap structural interface is described by three model parts
(plateBottom_input, plateTop_input, plateEnd_input), each carrying the nodal
vector `displacement`. The single-cell-thick 2-D extrusion duplicates every
(x,y) point at z = +/-0.005; the two z-layers are averaged into one planar
point. Geometry (root/tip/thickness) is derived from the data, so the same
script works for any thickness / stiffness variant.
"""
import sys as _sys, pathlib as _pl  # repository root on sys.path, for paths.py
if "paths" not in _sys.modules:
    _sys.path.insert(0, str(next(_q for _q in _pl.Path(__file__).resolve().parents if (_q / "paths.py").is_file())))
from paths import P  # noqa: E402

import os
import sys
import numpy as np
from scipy.io import savemat
from scipy.signal import hilbert

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, P('/media/iman/data/coconut'))
from coconut.examples.post_processing.post_processing import PostProcess

INTERFACE   = 'interface_x'
MODEL_PARTS = ['plateBottom_input', 'plateTop_input', 'plateEnd_input']
DEC         = 7          # rounding decimals to match duplicated z-layer nodes


# ----------------------------------------------------------------- extraction
def collect_unique_planar_points(pp):
    parts = {}
    times = None
    for mp in MODEL_PARTS:
        sub    = pp.add_subset(interface=INTERFACE, model_part=mp)
        coords = sub.get_all_initial_coordinates()      # (N, 3)
        disp   = sub.get_values('displacement')         # (K, N, 3)
        t      = sub.get_all_times()                    # (K,)
        if times is None:
            times = t
        elif not np.allclose(times, t):
            raise RuntimeError(f'Time base mismatch in model part {mp}')

        keys = [tuple(np.round(coords[n, :2], DEC)) for n in range(coords.shape[0])]
        groups = {}
        for n, k in enumerate(keys):
            groups.setdefault(k, []).append(n)
        pts = {}
        for k, cols in groups.items():
            ux = disp[:, cols, 0].mean(axis=1)
            uy = disp[:, cols, 1].mean(axis=1)
            pts[k] = (ux, uy)
        parts[mp] = pts
        print(f'  {mp:18s}: {coords.shape[0]:4d} nodes -> {len(pts):4d} planar points')
    return parts, times


def build_outline_ordering(parts):
    bottom = sorted(parts['plateBottom_input'].keys(), key=lambda p: p[0])    # x asc
    end    = sorted(parts['plateEnd_input'].keys(),    key=lambda p: p[1])    # y asc
    top    = sorted(parts['plateTop_input'].keys(),    key=lambda p: -p[0])   # x desc
    ordered_keys, ordered_data, seen = [], [], set()

    def take(seq, source):
        for k in seq:
            if k in seen:
                continue
            seen.add(k)
            ordered_keys.append(k)
            ordered_data.append(parts[source][k])

    take(bottom, 'plateBottom_input')
    take(end,    'plateEnd_input')
    take(top,    'plateTop_input')
    return ordered_keys, ordered_data


def extract_field(pickle_path):
    print(f'Loading pickle:\n  {pickle_path}')
    pp = PostProcess(pickle_path)
    parts, times = collect_unique_planar_points(pp)
    keys, data = build_outline_ordering(parts)
    P, K = len(keys), times.size
    X0 = np.array(keys, dtype=float)
    Ux = np.empty((K, P)); Uy = np.empty((K, P))
    for j, (ux, uy) in enumerate(data):
        Ux[:, j] = ux; Uy[:, j] = uy
    print(f'Field: P={P} points, K={K} snapshots, dt={times[1]-times[0]:.4g} s, '
          f't=[{times[0]:.3f},{times[-1]:.3f}] s')
    return X0, times, Ux, Uy


# --------------------------------------------------------------------- driver
def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    case_dir = os.path.abspath(sys.argv[1])
    pickle_path = os.path.join(case_dir, 'case_results.pickle')
    outdir = os.path.join(case_dir, 'pca_analysis')
    figdir = os.path.join(outdir, 'figures')
    os.makedirs(figdir, exist_ok=True)
    case_name = os.path.basename(case_dir)

    X0, t, Ux, Uy = extract_field(pickle_path)
    P = X0.shape[0]
    dt = float(t[1] - t[0])

    # geometry from data
    x_root, x_tip = X0[:, 0].min(), X0[:, 0].max()
    y_lo,   y_hi  = X0[:, 1].min(), X0[:, 1].max()
    flap_len = x_tip - x_root
    h_flap   = y_hi - y_lo
    print(f'Geometry: x_root={x_root:.4f}, x_tip={x_tip:.4f}, h_flap={h_flap:.4f} m')

    # save raw field
    savemat(os.path.join(outdir, 'beam_field.mat'),
            {'X0': X0, 't': t.reshape(1, -1), 'Ux': Ux, 'Uy': Uy,
             'case': case_name}, do_compression=True)
    np.savez_compressed(os.path.join(outdir, 'beam_field.npz'),
                        X0=X0, t=t, Ux=Ux, Uy=Uy, case=case_name)

    # analysis window (skip startup transient)
    t_start = float(sys.argv[2]) if len(sys.argv) > 2 else 0.30 * (t[-1] - t[0])
    sel = t >= t_start
    tw  = t[sel]; Kw = tw.size
    S = np.vstack([Ux[sel].T, Uy[sel].T])      # (2P x Kw)
    M = S.shape[0]
    print(f'Analysis window t in [{t_start:.3f},{t[-1]:.3f}] s -> '
          f'snapshot matrix {M} x {Kw}')

    # PCA / POD
    Smean = S.mean(axis=1, keepdims=True)
    Sfluc = S - Smean
    mean_x, mean_y = Smean[:P, 0], Smean[P:, 0]
    U, sigma, Vt = np.linalg.svd(Sfluc, full_matrices=False)
    energy = sigma**2
    relE   = energy / energy.sum()
    cumE   = np.cumsum(relE)
    A = (Vt.T) * sigma          # (Kw x r) temporal coefficients
    n90 = int(np.argmax(cumE >= 0.90) + 1)
    n99 = int(np.argmax(cumE >= 0.99) + 1)
    print('Modal energy (leading):')
    for j in range(min(6, sigma.size)):
        print(f'  mode {j+1}: {100*relE[j]:6.2f}%  (cum {100*cumE[j]:6.2f}%)')
    print(f'  modes for 90%: {n90}, 99%: {n99}')

    # --- Hilbert analysis on the flap-tip vertical displacement -------------
    tip_idx = int(np.argmax(X0[:, 0]))          # free-tip point
    tip_uy_full = Uy[:, tip_idx]
    tip_uy = tip_uy_full[sel]
    tip_fluc = tip_uy - tip_uy.mean()
    analytic = hilbert(tip_fluc)
    env   = np.abs(analytic)                    # instantaneous amplitude
    phase = np.unwrap(np.angle(analytic))       # instantaneous phase
    inst_freq = np.gradient(phase, tw) / (2*np.pi)   # Hz

    # Hilbert on leading POD temporal coefficient
    a1 = A[:, 0]
    a1f = a1 - a1.mean()
    an1 = hilbert(a1f)
    env1 = np.abs(an1)

    # dominant FFT frequency of tip signal (limit-cycle frequency)
    Y = np.fft.rfft(tip_fluc)
    freq = np.fft.rfftfreq(Kw, dt)
    f_dom = freq[1:][np.argmax(np.abs(Y[1:]))]
    # mean instantaneous frequency over central 60% (avoid edge effects)
    a, b = int(0.2*Kw), int(0.8*Kw)
    f_inst_mean = float(np.mean(inst_freq[a:b]))
    print(f'Tip oscillation: dominant FFT freq = {f_dom:.4f} Hz, '
          f'mean Hilbert inst. freq = {f_inst_mean:.4f} Hz')

    # ===================================================================
    #  FIGURES
    # ===================================================================
    plt.rcParams.update({'font.size': 11, 'figure.dpi': 110})
    tag = case_name

    # auto scale for mode shapes
    mode_disp = np.sqrt(U[:P, 0]**2 + U[P:, 0]**2).max()
    scale = 0.15 * flap_len / max(mode_disp, 1e-30)

    def close_loop(a):
        return np.append(a, a[0])

    # Fig 1: mean deformed shape
    fig, ax = plt.subplots(figsize=(7.6, 3.6))
    ax.plot(close_loop(X0[:, 0]), close_loop(X0[:, 1]), 'k--', lw=1, label='undeformed')
    ax.plot(close_loop(X0[:, 0]+mean_x), close_loop(X0[:, 1]+mean_y), 'b-', lw=1.4,
            label='mean deformed')
    ax.set_aspect('equal'); ax.grid(True); ax.legend()
    ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
    ax.set_title(f'{tag}\nUndeformed vs temporal-mean deformed (t>={t_start:.2f} s)')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig1_mean_shape.png'); plt.close(fig)

    # Fig 2: energy spectrum + cumulative
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.4))
    n = min(20, sigma.size)
    ax[0].bar(range(1, n+1), 100*relE[:n], color=[0.2, 0.4, 0.8])
    ax[0].set_yscale('log'); ax[0].grid(True)
    ax[0].set_xlabel('mode j'); ax[0].set_ylabel('relative energy [%]')
    ax[0].set_title('POD energy spectrum')
    ax[1].plot(range(1, n+1), 100*cumE[:n], 'o-', mfc='w')
    ax[1].axhline(90, color='r', ls='--'); ax[1].axhline(99, color='k', ls=':')
    ax[1].grid(True); ax[1].set_xlabel('# modes'); ax[1].set_ylabel('cumulative energy [%]')
    ax[1].set_title('Cumulative captured energy')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig2_energy.png'); plt.close(fig)

    # Fig 3: leading mode shapes
    fig, axes = plt.subplots(2, 2, figsize=(9, 6.2))
    for j, ax in enumerate(axes.ravel()):
        phx, phy = U[:P, j], U[P:, j]
        ax.plot(close_loop(X0[:, 0]), close_loop(X0[:, 1]), 'k--', lw=0.8)
        ax.plot(close_loop(X0[:, 0]+scale*phx), close_loop(X0[:, 1]+scale*phy),
                '-', lw=1.4, color=[0.85, 0.2, 0.2])
        ax.set_aspect('equal'); ax.grid(True)
        ax.set_title(f'Mode {j+1} ({100*relE[j]:.2f}% energy)')
        ax.set_xlabel('x [m]'); ax.set_ylabel('y [m]')
    fig.suptitle(f'{tag}  POD mode shapes (deflection x{scale:.3g})')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig3_modes.png'); plt.close(fig)

    # Fig 4: temporal coefficients
    fig, axes = plt.subplots(4, 1, figsize=(8.2, 5.2), sharex=True)
    for j, ax in enumerate(axes):
        ax.plot(tw, A[:, j], lw=1.2); ax.grid(True); ax.set_ylabel(f'a{j+1}(t)')
    axes[0].set_title(f'{tag}  POD temporal coefficients')
    axes[-1].set_xlabel('t [s]')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig4_temporal.png'); plt.close(fig)

    # Fig 5: spectra of temporal coefficients
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    for j in range(4):
        Yj = np.fft.rfft(A[:, j] - A[:, j].mean())
        Pw = np.abs(Yj) / Kw; Pw[1:-1] *= 2
        ax.plot(freq, Pw, lw=1.3, label=f'a{j+1}')
    ax.set_xlim(0, min(20, 0.5/dt)); ax.grid(True); ax.legend()
    ax.set_xlabel('frequency [Hz]'); ax.set_ylabel('amplitude')
    ax.set_title(f'{tag}  spectra of temporal coefficients')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig5_spectra.png'); plt.close(fig)

    # Fig 6: POD phase portrait a1 vs a2
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    ax.plot(A[:, 0], A[:, 1], lw=1)
    ax.plot(A[0, 0], A[0, 1], 'go', label='start')
    ax.plot(A[-1, 0], A[-1, 1], 'rs', label='end')
    ax.grid(True); ax.legend(); ax.set_xlabel('a1(t)'); ax.set_ylabel('a2(t)')
    ax.set_title(f'{tag}  phase portrait a1-a2')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig6_phase_a1a2.png'); plt.close(fig)

    # Fig 7: reconstruction error
    fluc_norm = np.linalg.norm(Sfluc)
    kmax = min(30, sigma.size)
    err = np.array([np.linalg.norm(Sfluc - (U[:, :k]*sigma[:k]) @ Vt[:k]) / fluc_norm
                    for k in range(1, kmax+1)])
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.semilogy(range(1, kmax+1), err, 'o-', mfc='w'); ax.grid(True)
    ax.set_xlabel('# retained modes r'); ax.set_ylabel('rel. reconstruction error')
    ax.set_title(f'{tag}  truncated-POD reconstruction error')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig7_recon_error.png'); plt.close(fig)

    # Fig 8: HILBERT envelope on tip uy (full record + window)
    env_phase = np.unwrap(np.angle(analytic))
    fig, ax = plt.subplots(2, 1, figsize=(8.4, 5.4), sharex=True)
    ax[0].plot(t, (tip_uy_full - tip_uy.mean())*1e3, color=[0.5, 0.5, 0.5], lw=0.6,
               label='tip $u_y$ (full)')
    ax[0].plot(tw, tip_fluc*1e3, 'b', lw=0.8, label='tip $u_y$ (window)')
    ax[0].plot(tw,  env*1e3, 'r', lw=1.6, label='Hilbert envelope')
    ax[0].plot(tw, -env*1e3, 'r', lw=1.6)
    ax[0].axvline(t_start, color='k', ls=':')
    ax[0].grid(True); ax[0].legend(loc='upper left')
    ax[0].set_ylabel('tip $u_y$ - mean [mm]')
    ax[0].set_title(f'{tag}  tip vertical displacement & Hilbert envelope')
    ax[1].plot(tw, inst_freq, 'm', lw=1.0)
    ax[1].axhline(f_dom, color='k', ls='--', label=f'FFT peak {f_dom:.3f} Hz')
    ax[1].set_ylim(0, max(2*f_dom, 1)); ax[1].grid(True); ax[1].legend()
    ax[1].set_xlabel('t [s]'); ax[1].set_ylabel('inst. freq [Hz]')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig8_hilbert_envelope.png'); plt.close(fig)

    # Fig 9: Hilbert analytic-signal phase portrait (oscillation plot)
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.3))
    ax[0].plot(np.real(analytic)*1e3, np.imag(analytic)*1e3, lw=0.7)
    ax[0].plot(np.real(analytic[0])*1e3, np.imag(analytic[0])*1e3, 'go', label='start')
    ax[0].plot(np.real(analytic[-1])*1e3, np.imag(analytic[-1])*1e3, 'rs', label='end')
    ax[0].set_aspect('equal'); ax[0].grid(True); ax[0].legend()
    ax[0].set_xlabel('tip $u_y$\' [mm]'); ax[0].set_ylabel('Hilbert(tip $u_y$\') [mm]')
    ax[0].set_title('Analytic-signal orbit (tip)')
    # velocity-displacement style phase plot using derivative
    vel = np.gradient(tip_fluc, tw)
    ax[1].plot(tip_fluc*1e3, vel*1e3, lw=0.7)
    ax[1].grid(True); ax[1].set_xlabel('tip $u_y$\' [mm]')
    ax[1].set_ylabel('d/dt tip $u_y$\' [mm/s]')
    ax[1].set_title('Phase portrait (disp-velocity)')
    fig.suptitle(f'{tag}  oscillation / phase portraits')
    fig.tight_layout(); fig.savefig(f'{figdir}/fig9_oscillation_phase.png'); plt.close(fig)

    # save results
    np.savez_compressed(os.path.join(outdir, 'pca_results.npz'),
        case=case_name, t_window=tw, dt=dt, X0=X0, P=P, M=M, Kw=Kw,
        mean_x=mean_x, mean_y=mean_y, sigma=sigma, energy=energy,
        relE=relE, cumE=cumE, modes=U, coeffs=A, n90=n90, n99=n99,
        tip_idx=tip_idx, tip_uy=tip_uy, env=env, phase=phase,
        inst_freq=inst_freq, f_dom=f_dom, f_inst_mean=f_inst_mean)

    # one-line verdict on amplitude trend (growing / decaying / limit cycle)
    half = Kw // 2
    growth = (env[half:].mean() - env[:half].mean()) / max(env.mean(), 1e-30)
    trend = ('GROWING (unstable)' if growth > 0.10 else
             'DECAYING' if growth < -0.10 else 'LIMIT CYCLE (steady)')
    print(f'\nEnvelope trend over window: {growth*100:+.1f}%  -> {trend}')
    print(f'Done. Figures + results in {outdir}')
    return dict(case=case_name, P=P, Kw=Kw, t_start=t_start, t_end=float(t[-1]),
                relE=relE[:4], n90=n90, n99=n99, f_dom=f_dom,
                f_inst_mean=f_inst_mean, growth=growth, trend=trend)


if __name__ == '__main__':
    res = main()
