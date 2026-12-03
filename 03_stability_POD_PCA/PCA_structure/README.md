# Flap PCA across the reduced-velocity (U*) sweep

PCA (= POD) of the **flap-surface displacement field** for every flexible
Turek-flag FSI case in the U* sweep, reproducing the pipeline that produced
`/home/iman/POD_real_velocity/0.1D_base_flow/pca_analysis` (figures
`fig1_mean_shape` … `fig9_oscillation_phase`, `pca_results.npz`, `SUMMARY.txt`).

Everything here is written to `Expansion3` on purpose: **`/media/iman/data` is
100 % full**, so nothing can be written next to the cases themselves.

## Cases

Sweep family `t03d` (t/D = 0.3, rho_s = 10000 kg/m^3, nu = 0.4, E ~ 1/U*^2):

| U* | E [Pa] | source |
|----|--------|--------|
| 5  | 25 563 809.6 | `openfoam2d_kratos_structure2d_t03d_UP5`  (backup `UP5_case_results_ts369000_backup.pickle`) |
| 15 | 2 840 423.3  | `openfoam2d_kratos_structure2d_t03d_UP15` |
| 25 | 1 022 000.0  | `openfoam2d_kratos_structure2d_t03d_UP25` |
| 30 | 710 105.8    | `openfoam2d_kratos_structure2d_t03d_UP30` |
| 35 | 521 710.4    | `openfoam2d_kratos_structure2d_t03d_UP35` |
| 50 | 255 638.1    | `openfoam2d_kratos_structure2d_t03d_UP50` |
| 70 | 130 427.6    | `openfoam2d_kratos_structure2d_t03d_UP70` |

Plus `t01d_UP25` (t/D = 0.1) — analysed for reference but **excluded from the
sweep plots**, because it is a different thickness, not another point on the
U* sweep.

Notes on the sources:

* `t03d_UP5/case_results.pickle` (7.1 GB) is **truncated** — the run was killed
  mid-write. Its `case_results_ts385000_backup.pickle` is a symlink to a
  **0-byte file** in `Expansion3/ubuntu_system/turek_results_backups/`: that
  backup copy never completed. The newest intact copy is
  `turek_results_backups/UP5_case_results_ts369000_backup.pickle` (6.0 GB,
  t to 36.9 s), which is what this sweep uses. Two other backups there are
  also 0 bytes and should be treated as lost:
  `UP15_case_results_ts370000_backup.pickle` and
  `L3_case_results_ts58500_backup.pickle`. (UP15's own
  `case_results.pickle` is intact, so only the UP5 chain was affected.)
* The `t03d_UP25_fresh_dt00015_CN`, `_fresh_dt1e-4_v94` and
  `_restart_ts43000_euler` directories contain **no** `case_results*.pickle`
  and are therefore not part of the sweep.

## Why `case_results.pickle` and not the VTK output

`CSM/VTK_Output` is written every `save_restart` steps, i.e. every 0.1 s for
most of these cases (200–440 frames), which is far too coarse to resolve a
~2 Hz limit-cycle cleanly. `case_results.pickle` carries the coupled interface
at **every** timestep (dt = 1e-4 s for the t03d cases, 5e-4 s for t01d), so the
displacement history is taken from there and decimated to a uniform analysis
step of 5e-4 s (`target_dt` in `cases.json`).

## Where things are written (important)

This drive is **exFAT over USB and writes at roughly 150 kB/s**, and many small
writes are worse still. The pipeline therefore:

* keeps the bulky, fully regenerable `beam_field.npz` intermediates on **local
  disk** — `beam_cache_dir` in `cases.json` (default
  `/home/iman/.cache/pca_UP_sweep`), overridable with `$PCA_CACHE_DIR`.
  Delete that cache to force a re-extraction;
* stages every file it *does* write here on local disk first and copies it
  across in one sequential pass (`$PCA_STAGE_DIR`, a temp dir by default);
* stores only the leading `keep_modes` (10) mode shapes and time coefficients in
  `pca_results.npz`. The **full** `sigma / energy / relE / cumE` spectra are
  always kept — only modes past ~5, whose energy share is below 1e-6, are
  dropped.

So this folder holds the scripts and the results; re-running `run_all.sh`
rebuilds the cache from the pickles if it is gone.

## Pipeline

```
./run_all.sh                 # everything, one case at a time
# or, per step:
python3 extract_beam_field.py [tag ...] [--force]   # pickle -> <cache>/<tag>/beam_field.npz
python3 pca_analysis.py      [tag ...]              # -> pca_results.npz, figures/, SUMMARY.txt
python3 compare_UP_sweep.py                         # -> sweep/
```

### 1. `extract_beam_field.py`

The CoCoNuT interface stores the flag surface as a 2-layer extruded 2D mesh, so
each (x, y) appears twice (z = 0 and z = thickness). The extractor de-duplicates
on (x, y) and orders the result as one open loop

```
Top (root -> tip)  +  End (interior only, top -> bottom)  +  Bottom (tip -> root)
```

which gives **202 points** (99 + 4 + 99) for this mesh; `tip_idx = 98` is the
top-surface tip node. Output `beam_field.npz`: `X0 (P,2)`, `t (K,)`,
`Ux (K,P)`, `Uy (K,P)` plus the case metadata — the same layout as the original
`beam_field.npz`.

### 2. `pca_analysis.py`

Discards the first `transient_fraction` (0.30) of each record, removes the
temporal mean, stacks both components,

```
X (Kw, 2P) = [Ux - mean_x | Uy - mean_y] = U S V^T
modes = V   coeffs = U S   energy = S^2
```

and writes `pca_results.npz` (`sigma, energy, relE, cumE, modes, coeffs, n90,
n99, mean_x, mean_y, tip_uy, env, phase, inst_freq, f_dom, f_inst_mean, …`),
`SUMMARY.txt`, and the nine figures.

### 3. `compare_UP_sweep.py`

Cross-case figures in `sweep/`: energy share and n90/n99 vs U*, tip frequency
vs U*, tip amplitude vs U*, mode-1 and mode-2 shapes overlaid, energy spectra
overlaid, a1–a2 phase planes — plus `pca_UP_sweep.csv` and `SWEEP_SUMMARY.txt`.
SVD sign ambiguity is removed by forcing the largest tip-side y-component of
each mode positive, so mode shapes are directly comparable between cases.

## Validation

Re-running this pipeline on `t01d_UP25` reproduces the surviving reference
result in `/home/iman/POD_real_velocity/0.1D_base_flow/pca_analysis`:

| | rebuilt | reference |
|---|---|---|
| snapshots / window | 30731, 6.585–21.950 s | 30731, 6.585–21.950 s |
| mode 1 / mode 2 energy | 70.6694 % / 26.5720 % | 70.6694 % / 26.5720 % |
| modes for 90 % / 99 % | 2 / 3 | 2 / 3 |
| tip FFT peak | 2.01751 Hz | 2.01751 Hz |

`tip_uy`, `env`, `phase` and `inst_freq` are bit-identical to the reference.
The only quantity that differs is the scalar `f_inst_mean` (2.0223 vs 2.0329 Hz):
the original's averaging rule for it was not recoverable, so this pipeline uses
an envelope-squared-weighted mean of `inst_freq`, which suppresses the phase
noise that appears wherever the Hilbert envelope collapses.

## Results

From `sweep/SWEEP_SUMMARY.txt` (t/D = 0.3, 30 % transient cut):

```
  U*    mode1%    mode2%    cum2%  n90  n99  f_FFT[Hz]   tip p2p[m]  env trend
   5    99.997     0.003  100.000    1    1     1.7034   8.6316e-04   decaying
  15    99.956     0.044  100.000    1    1     0.6912   2.9145e-03   decaying
  25    93.615     6.197   99.812    1    2     0.0785   8.5845e-05   decaying
  30    75.317    14.971   90.288    2    3     1.6071   1.4165e-01    growing
  35    70.169    20.710   90.880    2    4     1.4285   1.6300e-01    growing
  50    69.478    25.611   95.090    2    3     1.1428   2.4526e-01    growing
  70    76.297    19.183   95.480    2    3     0.9285   2.9305e-01    growing
```

The sweep splits sharply between U\* = 25 and U\* = 30:

* **U\* <= 25 - stable.** One PCA mode carries ~100 % of the (tiny) energy and
  `n90 = 1`: the flap holds a single static deflection shape whose amplitude
  decays. The `a1-a2` phase planes spiral *inward*. The quoted `f_FFT` for these
  cases describes the decay, not an oscillation - in particular U\* = 25's
  0.0785 Hz is just the slow settling of an 8.6e-5 m residual.
* **U\* >= 30 - self-sustained oscillation.** Energy splits across a mode pair
  (mode 1 ~70-76 %, mode 2 ~15-26 %, `n90 = 2`) - the signature of a travelling
  bending oscillation, which needs two modes in quadrature. The phase planes are
  closed outward-spiralling orbits, and tip amplitude jumps by three orders of
  magnitude (8.6e-5 -> 1.4e-1 m between U\* = 25 and 30).
* **Frequency falls monotonically with U\*** across the oscillating branch:
  1.607 -> 1.429 -> 1.143 -> 0.929 Hz for U\* = 30, 35, 50, 70, consistent with
  the structure softening as E ~ 1/U\*^2.

## Caveats

* The `env_trend` column in `pca_UP_sweep.csv` compares the mean Hilbert
  envelope over the first and last 10 % of the analysis window. A `decaying`
  case has not reached a limit cycle, so its FFT peak describes the decay, not
  a sustained oscillation — read `mode1 ≈ 100 %` for such a case as "one static
  settling shape", not "one clean oscillation mode".
* **The four oscillating cases have `env_trend = growing`**: their Hilbert
  envelope is still rising at the end of the record, so the tip amplitudes in
  the table are *not* converged limit-cycle amplitudes, only lower bounds. The
  frequencies and mode shapes are already well converged; the amplitudes are
  not, and the amplitude-vs-U* figure should be read with that in mind.
* Records have different physical lengths (see `t_start`/`t_end` in the CSV);
  the 30 % transient cut is relative, not an absolute time.
