# Stability, modal decomposition and validation codes

| Folder | Method | Paper |
|---|---|---|
| `DMD/dmd_all_cases.py` | exact DMD of stabilityFoam snapshots (mean-subtracted, 99.99 % SVD energy, omega = ln(lambda)/dt) | Sec. 3.3, Fig. 4 |
| `../02_cases/lsa_felics_v3/thickness_analysis/tools/dmd_uniform_windows.py`, `dmd_07D_window_scan.py` | DMD on uniformly sampled windows (h/D = 0.4 and 0.7 records with a changing write interval) | Fig. 4 |
| `POD_wake/pod_analysis.py`, `pod_analysis_more_cases.py` (same method, more thicknesses), `pod_vorticity.py` | snapshot POD of the velocity (C = B^T B / N), mode vorticity | Sec. 3.4 |
| `PCA_structure/` | PCA/POD of plate-surface velocity/deflection from CoCoNuT `case_results.pickle` (`extract_beam_field.py` → `pca_analysis.py` → `compare_UP_sweep.py`), plus the extraction of the cached shapes/series/histories/vorticity used by Figs. 5–6 and Tables 2, 4 | Sec. 3.5, Table 4 |
| `../04_figures/src/publication/validation/fsi2/` | Turek–Hron FSI2 and bare-cylinder LSA/DMD validation (data + figure scripts) | Sec. 6 / Supplementary |

Pickle readers need `01_solvers` on the Python path (`export PYTHONPATH=<repository>/01_solvers`) so that CoCoNuT's Interface class can be unpickled.
