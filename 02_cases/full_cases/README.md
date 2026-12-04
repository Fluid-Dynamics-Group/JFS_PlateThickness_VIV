# Two complete, ready-to-run cases

Each folder is self-contained: mesh included, every input file, a run script, and the
reference results of the run behind the paper so a new run can be compared with it.
Nothing has to be generated or copied from elsewhere.

| Folder | Case | Solver | Paper |
|---|---|---|---|
| `rigid_h0.3D_pimpleFoam_v2406/` | rigid plate, h/D = 0.3, L/D = 3.5, Re = 151.5 | OpenFOAM v2406 `pimpleFoam` | Figs. 2–4 (h/D = 0.3, steady wake) |
| `flexible_h0.3D_UPs35_coconut_of11_kratos104/` | flexible plate, h/D = 0.3, U_p* = 35, L/D = 3.5, Re = 150 | CoCoNuT + OpenFOAM 11 + Kratos 10.4 | Figs. 5–6, Table 2 (h/D = 0.3, U_p* = 35) |

Install the solvers first ([`INSTALL.md`](../../INSTALL.md)). `./Allclean` resets a case after a run.

**Getting the data from your own run.** Both cases write their raw output while they run. After the
run, or during it, `python3 get_results.py` in the case folder extracts the results in the same
format as `reference_results/`. It writes `results/*.csv` and prints the key numbers and the
difference from the original run:

| Case | Raw output written by the run | `get_results.py` writes |
|---|---|---|
| rigid | OpenFOAM time folders (U, p, vorticity every 0.1 s), `postProcessing/forces`, `forceCoeff` | `results/force_coefficients.csv` (t, C_D, C_L) |
| flexible | `CFD/` (OpenFOAM time folders, `postProcessing/forces`), `CSM/VTK_Output` (Kratos plate), `case_results.pickle` (CoCoNuT interface history, every 1000 steps), restart points | `results/tip_and_forces.csv` (t, tip u_x, u_y, C_D, C_L) |

Disk space: the original rigid run used about 65 GB (1200 written times, decomposed and
reconstructed) and the flexible run about 8 GB (`CFD/` 3.8 GB, `case_results.pickle` 3.1 GB, `CSM/`
1.2 GB). Raise `writeInterval` in `system/controlDict` to write fewer field times.

The figure-data extraction scripts of the paper (`03_stability_POD_PCA/`, `04_figures/src/`) read
the same raw output.

## Rigid plate, h/D = 0.3

```bash
source /usr/lib/openfoam/openfoam2406/etc/bashrc
cd 02_cases/full_cases/rigid_h0.3D_pimpleFoam_v2406
./Allrun 24          # number of MPI ranks (default: decomposeParDict, 24)
```

* Mesh: 98 252 cells, in `constant/polyMesh/*.gz`. OpenFOAM reads the compressed files
  directly. The mesh is the output of `blockMesh` with `system/blockMeshDict`.
* Δt = 5×10⁻⁴ s, 0–120 s (240 000 steps), uniform inlet U = 1 m/s, slip top and bottom walls,
  no-slip cylinder and plate (Sec. 2 of the paper). About 1–2 days on 24 cores.
* The `velocityCurlMag` function object is compiled at run time (needs the compiler of
  INSTALL.md §0). The warning `Could not load "libadaptiveFvMesh.so"` is harmless; the
  library is not used.
* `reference_results/force_coefficients_every10steps.csv.gz`: C_D and C_L (t = 0–120 s,
  every 5×10⁻³ s) of the original run. The full-resolution record (every step) is in the
  Zenodo data deposit (`full_cases_reference_results/`).
* Expected result: the wake does not shed; at the end of the run C_D = 0.898 and the
  C_L fluctuation is below 10⁻⁷.
* History of the original run: it was restarted several times. The top and bottom walls were
  no-slip for t < 13.1 s and slip from t = 13.1 s to 120 s; this case uses slip from t = 0, as
  stated in the paper. The start-up transient (t < 13.1 s) of the original run therefore differs
  from a new run; the final steady state is the result to compare.

## Flexible plate, h/D = 0.3, U_p* = 35

```bash
source /opt/openfoam11/etc/bashrc
source ~/coconut_env/bin/activate               # Kratos 10.4 + numpy/scipy/pandas
export PYTHONPATH=<repository>/01_solvers:$PYTHONPATH
export COCONUT_MACHINE=container                # generic load commands (see 01_solvers/coconut/solver_modules.py)
cd 02_cases/full_cases/flexible_h0.3D_UPs35_coconut_of11_kratos104
./Allrun                                        # log: log.coconut
```

* `CFD/`: OpenFOAM 11 case (26 109 cells, mesh in `constant/polyMesh/*.gz`, which `Allrun`
  unpacks because CoCoNuT reads the mesh files itself), run on 6 MPI ranks.
  `coconut_foamRun` is compiled automatically on the first run. To put the compiled solver
  outside `~/OpenFOAM`, set `COCONUT_FOAM_USER_DIR=<dir>`.
* `CSM/`: Kratos 10.4 plate (`flag.mdpa`, St Venant–Kirchhoff, ρ_s = 10 000 kg/m³, ν_s = 0.4,
  E = 521 710 Pa for U_p* = 35 in `StructuralMaterials.json`). `apply_initial_kick_process.py`
  applies the 1 mm tip kick, released at t = 4 s. `create_mesh/` rebuilds `flag.mdpa` with Gmsh.
* `parameters.json`: CoCoNuT IQN-ILS coupling, Δt = 10⁻⁴ s, 200 000 steps (20 s), restart
  point every 1000 steps. About 4.4 days on 7 cores.
* `reference_results/tip_and_forces_every10steps.csv.gz`: tip displacement u_x, u_y [m] and
  C_D, C_L of the original run (every 10⁻³ s). Full resolution on Zenodo.
* Expected result: Y_tip = max|u_y|/D = 0.8151 and E = 0.5217 MPa (Table 2 of the paper, row
  U_p* = 35); over the last 5 s, u_y rms/D = 0.568 and mean C_D = 1.86.
* Checked on 2026-12-03 (12 coupled steps from this folder, fluid solver in serial): the tip
  displacement matches the original run exactly and C_D, C_L to within 3×10⁻⁴
  (e.g. C_D = 20.2018, C_L = −0.1121 at t = 10⁻⁴ s).
