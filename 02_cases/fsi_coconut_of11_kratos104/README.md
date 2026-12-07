# Flexible splitter plate FSI (Secs. 2.1.2, 4, 6.1; Figs. 1, 5, 6; Tables 2–4)

CoCoNuT (IQN-ILS, q = 10, omega0 = 0.01) couples OpenFOAM 11 (`coconut_foamRun`, 26 109-cell
blockMesh for h/D = 0.3, Laplacian mesh motion) with Kratos 10.4 (total-Lagrangian quads,
St Venant–Kirchhoff, rho_s = 10 000 kg/m^3, nu_s = 0.4). The folder layout mirrors
`coconut/examples/turek`, because `setup_case.py` copies from `../setup_files` and `../../run_simulation.py`.

```
source /opt/openfoam11/etc/bashrc && source ~/coconut_env/bin/activate
export PYTHONPATH=<repository>/01_solvers:$PYTHONPATH
cd turek/t03d_UP35 && python3 setup_case.py && python3 run_simulation.py    # or ./launch.sh (background + purge watcher)
```

`setup_case.py` builds `CFD/` and `CSM/` for a fresh start from t = 0 (mesh, E, kick, 6 ranks); the time step
and end time come from `parameters.json` (Δt = 10⁻⁴ s, 200 000 steps). `parameters.json` starts at t = 0 and runs as long as the original run did. The
`parameters_as_run.json`, `CSM/ProjectParameters.json` and `CFD_system_as_run/` files kept in each folder are the
files of the original run at its last restart (Kratos
reading a restart file, a later `startTime`); they are records, not inputs. A ready-made copy of the U_p* = 35
case with mesh and reference results is in `../full_cases/`.

| Folder | Paper case |
|---|---|
| `turek/setup_files/{openfoam2d_t03d,kratos_structure2d_t03d}` | h/D = 0.3 fluid/solid templates (mesh scripts, BCs incl. inlet ramp) |
| `turek/setup_files/{openfoam2d_t01d,kratos_structure2d_t01d}` | h/D = 0.1 templates |
| `turek/t03d_UP{5,15,25,30,35,50,70,90}` | h/D = 0.3 U_p* sweep (Table 2 top block, Figs. 5b, 6). `CSM/StructuralMaterials.json` holds E; `CSM/apply_initial_kick_process.py` = 1 mm raised-cosine kick released at t = 4 s; `CFD_system_as_run/` = the controlDict/fvSchemes/fvSolution as run |
| `turek/t01d_UP25`, `turek/revised_reynolds/{0.1D_seed_fe35,0.2D_rampU}` | thickness sweep at U_p* = 25 (Table 2 bottom block) |
| `turek/revised_reynolds/mesh_convergence_0.2D_rampU` | M1/M2/M3 mesh study (Sec. 2.2, Table 3, Fig. 1) |
| `stability_map_generators/LD3p5/make_cases.py` | builds any (h/D, U_p*) case of Fig. 5(a), L/D = 3.5 (E = 6.390952e8 (0.03/h)^2 / U_p*^2 Pa). `cases.csv` = cases run. `templates/job.sl` = SLURM job with self-restart |
| `stability_map_generators/LD5/make_cases_LD.py` | same for L/D = 5 |

E for a given U_p*: Eq. (16) of the paper (Euler–Bernoulli, p1 = 1.875).
dt = 1e-4 s (U_p* sweep) or 5e-4 s (U_p* = 25 thickness sweep). A 20 s run takes about 4.4 days on 7 cores.
