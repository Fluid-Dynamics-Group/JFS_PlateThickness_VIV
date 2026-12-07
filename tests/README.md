# Tests

```bash
tests/run_all.sh          # every test below, with a summary; a test whose software is missing is SKIPPED
```

| Test | Checks | Needs | Time |
|---|---|---|---|
| `test_generators.py` | `make_cases.py` (L/D = 3.5) and `make_cases_LD.py` (L/D = 5) build h/D = 0.5, U_p* = 35 with the E, cell count and `checkMesh` result recorded in `cases.csv` | Python; OpenFOAM 11 for the mesh check (otherwise only the files and E) | ~2 s |
| `test_plate_frequency.py` | Kratos eigenvalue analysis of the plate for every thickness of the map (and the full case): ratio of the FE frequency to the beam frequency f_n,p, against `reference/plate_frequency.csv` (±0.5 %) | Kratos 10.4 | ~15 s |
| `test_figures.sh` | builds every figure of the paper and the supplement in a temporary folder and compares it with `figures/` (identical file, or pixel difference below 1 %) | the figure environment + Zenodo data (`./download_data.sh`) | ~20 s on 8 cores |
| `smoke_rigid.sh [N]` | rigid full case, 200 steps (t = 0.1 s) on N ranks (default 4); C_D, C_L against `reference/smoke_rigid.csv` (1e-3 of max\|C\|) | OpenFOAM v2406 | ~1 min |
| `smoke_fsi.sh [N]` | flexible full case, 50 coupled steps on N fluid ranks (default 6); tip displacement, C_D, C_L against the original run (`reference_results/`) and `reference/smoke_fsi.csv` | OpenFOAM 11, Kratos 10.4 | ~30 s (+ ~1 min to compile `coconut_foamRun` the first time) |
| `smoke_stabilityFoam.sh [N]` | compiles `stabilityFoam`, runs the h/D = 1 chain shortened (`simpleFoam` 100 iterations, `stabilityFoam` to t = 0.025); finite U and the Courant numbers against `reference/smoke_stabilityFoam.txt` | OpenFOAM v2406 | ~1 min |

Every test works in a temporary copy (`$TMPDIR`) and leaves the repository unchanged. Solver runs get their own
MPI session directory, so they do not disturb other MPI jobs on the machine.

## Results on the reference machine

Intel Core i9-13900K (24 cores), Ubuntu 22.04, OpenFOAM v2406 and 11 (apt), Kratos 10.4.0 (pip, Python 3.14), figure
environment as in `environment.yml` + `requirements_figures.txt`.

| Test | Result | Largest deviation |
|---|---|---|
| generators | PASS | E and cell counts exact; `Mesh OK` |
| plate frequency | PASS | f_FE / f_n,p = 1.101 (h/D = 0.1) … 1.081 (0.3) … 0.994 (0.775); full case U_p*(FE) = 32.37 |
| figures | PASS | Figs. 2, 4, 5, 6 and both supplementary figures identical files; Fig. 1 PDF pixel-identical; Fig. 3 0.40 % of pixels (anti-aliasing) |
| smoke_rigid | PASS | reproduces the recording to round-off |
| smoke_fsi | PASS | vs the original run: u_y tip 0, C_D 4e-6, C_L 3e-5 (relative) |
| smoke_stabilityFoam | PASS | Courant numbers to round-off |

The solver results depend slightly on the number of MPI ranks and the compiler; the tolerances above allow for
that. `--record` (smoke tests) rewrites the reference after a deliberate change.
