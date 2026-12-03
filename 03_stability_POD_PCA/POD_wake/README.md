# POD of the real velocity field — multi-case

POD by the **method of snapshots** applied directly to the OpenFOAM velocity
field `U` (real velocity, not image/pixel data). One script, three cases.

## Run
```bash
python3 pod_analysis.py        # runs all three cases
```
Requires `numpy`, `matplotlib`, `fluidfoam` (`pip install fluidfoam`).
Single-case original is kept as `pod_real_velocity.py` (0.2D only).

## Method
For each snapshot: `u'(x,t) = U(x,t) - <U(x)>` (ensemble/time mean).
Stack `u,v` into `B` (2·Ncells × Nsnap). Solve `C = (1/N)BᵀB`, eigen-decompose,
spatial modes `Φ = B·A` (unit-normalised), temporal coeffs `a_k = Φₖᵀu'`.
Cases with no `times.txt` are sub-sampled to ≤250 snapshots.

## Cases & outputs
Each case writes to `<tag>/`: `modes/mode_01..10.png`, `POD_energy_spectrum.png`,
`POD_time_coefficients.png`, `SUMMARY.txt`, and `data/*.npy`
(`POD_modes`, `POD_eigenvalues`, `POD_time_coeffs`, `POD_mean_field`, `cell_centers`).

| tag | path | snaps | cells |
|-----|------|-------|-------|
| `0.2D_simplefoam`  | `…/Expansion2/ubuntu_system/0.2D_simplefoam` | 191 | 97 952 |
| `0.1D_base_flow`   | `…/data/stability_analysis/simpleFoam_base_flow_0.1D` | 200 | 97 502 |
| `0.3D_simpleFoam`  | `…/data/stability_analysis/0.3D_simpleFoam` | 200 (sub-sampled from 401, t=0→10) | 97 952 |
| `0.775D_stability` | `…/Expansion2/ubuntu_system/0.775D_stability` | 250 (sub-sampled from 3001) | 104 252 |

All four cases are produced by the **same** `pod_analysis.py` / `dmd_compare.py`
code path (identical mesh handling, `seismic` 41-level `tricontourf`, percentile
clipping, DPI) so the image processing is uniform across cases.

## Highest-energy mode (result)
**In every case the highest-energy mode is Mode 1**, part of a mode-1/2
complex-conjugate pair = the dominant oscillatory wake / vortex-shedding mode.

| case | highest mode | mode 1 | mode 2 | mode 3 |
|------|--------------|--------|--------|--------|
| 0.2D_simplefoam  | **Mode 1** | 51.59 % | 48.41 % | ~1e-5 % |
| 0.1D_base_flow   | **Mode 1** | 53.39 % | 46.61 % | ~1e-6 % |
| 0.3D_simpleFoam  | **Mode 1** | 45.00 % | 10.85 % | 7.50 % |
| 0.775D_stability | **Mode 1** | 46.30 % | 44.17 % | 4.48 % |

The saturated-window cases (0.2D, 0.1D) are nearly pure single-frequency limit
cycles (modes 1+2 ≈ 100 %). The full-transient cases carry a broad harmonic
tail: `0.775D_stability` (t=0→15) keeps visible modes 3–7, and `0.3D_simpleFoam`
(t=0→10) is the broadest — its leading modes capture the slow mean-field
growth/drift, so it needs ~18 modes for 99 % energy. Its mode 1/2 are therefore
transient (centerline jet) structures rather than a clean shedding pair.

---

## DMD comparison — Frequency vs Growth Rate (most unstable modes)
Reproduces the bottom-left panel of `VIV_modes.pdf` for the three cases.
Run: `python3 dmd_compare.py`  → `DMD_frequency_vs_growthrate.png/.pdf`,
`DMD_most_unstable_summary.txt`.

Exact DMD on the fluctuation matrix; eigenvalue map `omega = ln(lambda)/dt`,
growth `sigma = Re(omega)` [1/s], frequency `f = Im(omega)/2pi` [Hz]. The
dominant shedding mode is selected by a **uniform rule for all cases**: the
most-unstable oscillatory (f>0) mode of the full energy-truncated DMD spectrum.
(For the saturated rank-2 cases this equals the single shedding pair; for the
transient cases it correctly isolates the ~1.4 Hz shedding mode instead of the
highly energetic slow mean-field drift a fixed rank-2 truncation would return.)
Its growth rate is cross-checked against the independent energy-growth slope
`d/dt ln||u'||`.

| case | sigma_max [1/s] | f [Hz] | energy-slope check |
|------|-----------------|--------|--------------------|
| 0.2D_simplefoam  | 0.070 | 1.48 | 0.110 |
| 0.1D_base_flow   | **0.606** (most unstable) | 1.41 | 0.600 |
| 0.3D_simpleFoam  | -0.363 (decaying in window) | 1.39 | -0.141 |
| 0.775D_stability | 0.066 | 1.44 | 0.117 |

All four flows shed at ~1.4 Hz. 0.1D/0.2D/0.775D are globally unstable
(sigma > 0); 0.1D is by far the most unstable. NOTE: the apparent growth rate
depends on the analysis time window — 0.1D's window catches strong linear growth
(~20x rise in ||u'||), 0.2D/0.775D sit nearer saturation, and 0.3D spans the
full t=0→10 transient and is net-decaying over that window (E-slope < 0).
