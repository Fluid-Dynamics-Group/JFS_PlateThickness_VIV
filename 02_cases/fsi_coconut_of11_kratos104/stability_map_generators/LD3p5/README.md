# Boundary cases of the (U_p*, h/D) stability map — Pronghorn package

24 FSI cases placed on and around the stable/unstable boundary of
`publication/flexible_final/fig_stability_map_onoff`, ready to run on Pronghorn.

## What is being run

Every case is the local t03d U_p* sweep (`../openfoam2d_kratos_structure2d_t03d_UP35`)
with only the plate thickness and the Young's modulus changed:

| | |
|---|---|
| fluid | OpenFOAM 11 (Foundation), `coconut_foamRun`, 26 109-cell hex blockMesh, Laplacian mesh motion, 6 MPI ranks |
| structure | Kratos 10.4 (`kratos_structure.v104`), 174 x 14 total-Lagrangian quads, rho_s = 10 000, nu = 0.4 |
| coupling | CoCoNuT IQN-ILS (omega 0.01, q 10), dt = 1e-4 s, 200 000 steps = 20 s |
| excitation | 1 mm tip deflection on a raised cosine, released at t = 4 s with the inlet ramp |
| modulus | E = 6.390952e8 (0.03/h)^2 / U_p*^2 Pa (first clamped-free mode, f_n = U / (U_p* D)) |

For h/D = 0.3 the t03d meshes are used verbatim, so h0p30_UP27p5 slots straight into
the existing U_p* = 25 | 30 row.  For other thicknesses both meshes are rebuilt by
`make_cases.py` (same topology and cell counts; checked with `checkMesh`: max
non-orthogonality 26 deg up to h/D = 0.4, 28 / 35 / 43 deg at 0.5 / 0.6 / 0.7 — the
last is the geometric corner where a thick plate meets the cylinder).

## The cases (`cases.csv`)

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

1. **Container** (once, on the workstation — needs root):
   `cd container && sudo ./build_container.sh`, then copy
   `coconut_of11_kratos104.sif` to Pronghorn. The old `coconut_foam_kratos.sif` has
   OpenFOAM v2406 (ESI) only and cannot run these cases.
2. **Stage** this folder on Pronghorn, e.g.
   `rsync -av pronghorn_boundary <netid>@pronghorn.rc.unr.edu:<CLUSTER_GROUP_DIR>/`
   and check the three paths in `cluster_env.sh`.
3. **Prepare** (once, login node): `./prepare_cluster.sh` — compiles `coconut_foamRun` into `foam_user/` (not `~/OpenFOAM`: the home quota is too small)
   in the container and checks CoCoNuT + Kratos import.
4. **Submit**: `./submit.sh 1` (priority 1), later `./submit.sh 2`, or
   `./submit.sh all`, or named cases `./submit.sh h0p50_UP35 ...`.
   Each job: 8 cores, 7 days (a local 20 s run took about 4.4 days).

`coconut_src/` is a copy of the local CoCoNuT tree (with its local edits to the
OpenFOAM/Kratos wrappers and coupled solvers); `COCONUT_MACHINE=container` selects its
OF11 + Kratos 10.4 entry in `solver_modules.py`.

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
