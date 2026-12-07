# Stability-map cases, L/D = 3.5 (Fig. 5a) — generator and cluster scripts

`make_cases.py` builds any (h/D, U_p*) FSI case of the stability map; `cases.csv` lists the cases that were
run (`cases_all_final.csv`: every case with its result). `../LD5/make_cases_LD.py` does the same for L/D = 5.

```bash
source /opt/openfoam11/etc/bashrc           # blockMesh + checkMesh of the rebuilt fluid mesh
python3 make_cases.py                       # all cases of cases.csv -> ./cases/<name>/
CASES_DIR=/scratch/me/map python3 make_cases.py   # elsewhere
```

`tests/test_generators.py` builds one case per L/D and checks E, cell count and `checkMesh` against `cases.csv`.

## What is being run

Every case is the h/D = 0.3 U_p* sweep case (`../../turek/t03d_UP35`) with only the plate thickness and the
Young's modulus changed:

| | |
|---|---|
| fluid | OpenFOAM 11 (Foundation), `coconut_foamRun`, 26 109-cell hex blockMesh, Laplacian mesh motion, 6 MPI ranks |
| structure | Kratos 10.4 (`kratos_structure.v104`), 174 x 14 total-Lagrangian quads, plane strain, rho_s = 10 000, nu = 0.4 |
| coupling | CoCoNuT IQN-ILS (omega 0.01, q 10), dt = 1e-4 s, 200 000 steps = 20 s |
| excitation | 1 mm tip deflection on a raised cosine, released at t = 4 s with the inlet ramp |
| modulus | E = 6.390952e8 (0.03/h)^2 / U_p*^2 Pa: first clamped-free Euler–Bernoulli mode with plain E, f_n,p = U / (U_p* D). The plane-strain FE plate is stiffer (README "Definition of U_p*"; `tests/test_plate_frequency.py`) |

For h/D = 0.3 the t03d meshes are used verbatim.  For other thicknesses both meshes are rebuilt by
`make_cases.py` (same topology and cell counts; checked with `checkMesh`: max
non-orthogonality 26 deg up to h/D = 0.4, 28 / 35 / 43 deg at 0.5 / 0.6 / 0.7 — the
last is the geometric corner where a thick plate meets the cylinder).

## The first batch of cases (`cases.csv`)

Boundary estimate U_p*,c = 27.5 sqrt(h/0.3) (constant bending rigidity through the one
bracketed onset, h/D = 0.3, U_p* 25 | 30): 25.1, 31.8, 35.5, 38.9, 42.0 at
h/D = 0.25, 0.4, 0.5, 0.6, 0.7.

| h/D | priority 1 (brackets the estimate) | priority 2 (widens it) |
|---|---|---|
| 0.25 | 20, 25, 30 | 15 |
| 0.30 | 27.5 | – |
| 0.40 | 30, 35 | 25, 40 |
| 0.50 | 30, 35, 40 | 25, 45 |
| 0.60 | 35, 40, 45 | 30, 50 |
| 0.70 | 40, 45 | 15, 35, 50 |

Priority 1 (14 cases) is enough to draw the boundary on every row; priority 2 (10)
confirms each side.

## Steps

1. **Container** (once, on a machine with root): `cd <repository>/01_solvers/container && sudo ./build_container.sh`,
   then copy `coconut_of11_kratos104.sif` to the cluster.
2. **Stage** the repository on the cluster and check the paths in `cluster_env.sh` (defaults: the repository's
   `01_solvers` for CoCoNuT and `01_solvers/container/coconut_of11_kratos104.sif`).
3. **Prepare** (once, login node): `./prepare_cluster.sh` — compiles `coconut_foamRun` into `foam_user/` (not
   `~/OpenFOAM`, the home quota is usually too small) in the container and checks CoCoNuT + Kratos import.
4. **Submit**: `./submit.sh 1` (priority 1), later `./submit.sh 2`, or `./submit.sh all`, or named cases
   `./submit.sh h0p50_UP35 ...`. Each job: 8 cores, 7 days (a 20 s run takes about 4.4 days). Put your e-mail in
   `templates/job.sl` (`<your_email>`) for SLURM notifications.

`COCONUT_MACHINE=container` (the default) selects the OpenFOAM 11 + Kratos 10.4 entry of `01_solvers/coconut/solver_modules.py`.

## Watching the runs — when to cancel

Every case writes **`tip_displacement.log`** in its folder, one line every 0.01 s:

```
 time [s] |  u_x [mm] |  u_y [mm] | amp_1s [mm] |  amp/D  | trend | note
```

- `amp_1s` — tip oscillation amplitude over the last second (half peak-to-peak u_y)
- `trend` — amp_1s now / amp_1s one second earlier (> 1 growing, < 1 decaying)
- `note` — `kick ramp` until t = 4 s, `released`, then **`OSCILLATING`** whenever
  amp_1s > 5 mm (5x the kick)

For scale: the stable t03d cases stayed below 0.2 mm, the fluttering ones reached ~140 mm.

`./tip_summary.sh` prints the latest line of every case and the time it first became
`OSCILLATING`.  Once a case is clearly oscillating (or clearly decaying well after
release), it has answered its question: `scancel -n <case>`.

For the classification used on the map (C_L,rms >= 5e-3 over the last 5 s, the same
filtering as `extract_flexible.py`), run `tools/status.py` in the container (see its
header); it writes `status.csv`.

## Restarts

A job stopped by the wall-time limit (or cancelled) is continued with
`cd cases/<case> && sbatch job.sl`: `tools/prepare_restart.py` finds the newest step
with a complete restart set (CoCoNuT pickle, Kratos `.rest`, CFD time dir), removes
the state after it, and runs the remaining steps.  The tip log is trimmed and continued.

## Tested locally (OpenFOAM 11 + Kratos 10.4, same CoCoNuT tree)

h0p70_UP45 (thickest plate, softest material): 30 coupled steps, 2.2 coupling
iterations per step, residuals to 1e-9..1e-10; restart from step 30 continued cleanly
and the tip log continued without duplicates.  The container itself is not tested —
build it and run `./prepare_cluster.sh` before submitting.
