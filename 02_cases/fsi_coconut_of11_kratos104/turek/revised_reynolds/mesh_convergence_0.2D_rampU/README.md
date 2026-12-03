# Fluid mesh convergence study — `0.2D_rampU`

Three grid levels of the fluid mesh used in `revised_reynolds/0.2D_rampU`.
**Only the fluid grid changes.** Every physical and numerical parameter —
structural and fluid — is byte-identical to the case as it actually ran.

## Cell counts

| level | label | **cells** | points | faces | internal faces | h = √(A/N) [m] | r vs prev |
|-------|-------|----------:|-------:|------:|---------------:|---------------:|----------:|
| L1 | base (= `0.2D_rampU` as run) | **32 284** |  65 756 | 129 730 |  63 974 | 0.020813 | —     |
| L2 | refined                      | **59 276** | 120 156 | 237 906 | 117 750 | 0.015360 | 1.355 |
| L3 | double refined               | **107 945** | 218 058 | 432 864 | 214 806 | 0.011382 | 1.350 |

A = 13.9851 m² (2D fluid area = `checkMesh` total volume / 0.01 m span).
Overall L1 → L3: 3.34× cells, r₃₁ = 1.83 linear.

### FSI interface and cylinder resolution

| level | plateTop | plateEnd | plateBottom | **wet interface total** | cylinder |
|-------|---------:|---------:|------------:|------------------------:|---------:|
| L1 |  98 | 5 |  98 | **201** | 133 |
| L2 | 132 | 7 | 132 | **271** | 179 |
| L3 | 178 | 9 | 178 | **365** | 244 |

### Mesh quality (all three report `Mesh OK`)

| level | min cell vol [m³] | max cell vol [m³] | max AR | max non-orth [°] | max skew |
|-------|------------------:|------------------:|-------:|-----------------:|---------:|
| L1 | 3.249e-08 | 7.354e-05 | 22.21 | 26.44 | 0.479 |
| L2 | 1.785e-08 | 4.010e-05 | 23.07 | 26.65 | 0.479 |
| L3 | 9.803e-09 | 2.220e-05 | 21.96 | 26.82 | 0.492 |

Quality is essentially flat across levels — no degradation introduced by the
refinement, so differences in the results are attributable to grid resolution.

## Refinement method

The 0.2D_rampU mesh is a different blocking from the CoCoNuT tutorial (extended
domain x ∈ [−3, 4], y ∈ [−0.8, 1.2], strong inlet/outlet/far-field grading), so
the tutorial's hand-tuned `refined` / `double refined` parameter sets do not
transfer. Instead every block count was scaled by a **constant linear factor**,
r = 1.35 per level:

| | H1 | H2 | H3 | H4 | H5 | V1 | V2 | V3 | V4 | V5 | V6 | GR | GO |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| L1 (×1)      | 100 | 35 |  78 | 120 | 14 | 30 | 35 | 20 | 14 | 30 | 5 | 2.5 | 20 |
| L2 (×1.35)   | 135 | 47 | 105 | 162 | 19 | 41 | 47 | 27 | 19 | 41 | 7 | 2.5 | 20 |
| L3 (×1.35²)  | 182 | 64 | 142 | 219 | 26 | 55 | 64 | 36 | 26 | 55 | 9 | 2.5 | 20 |

- `simpleGrading` expansion ratios (including `GR` = 2.5 and `GO` = 20) are held
  fixed, so all cells shrink roughly in proportion and the near-wall/near-flag
  clustering pattern is preserved.
- The blocking's topology constraints `H2 == V2` and `H5 == V4` are satisfied at
  every level (asserted by the generation script).
- Rounding keeps the realised ratios at r₂₁ = 1.355 and r₃₂ = 1.350 — uniform
  enough for Richardson extrapolation / GCI, and comfortably above the r ≥ 1.3
  rule of thumb. (The tutorial's own shipped triplet only manages r₃₂ = 1.09.)

## What is held fixed

Verified byte-identical across L1/L2/L3 **and** against `0.2D_rampU/CFD`:

`0/U` (staircase inlet ramp 0.01 → 1 m/s), `0/p`, `0/pointDisplacement`,
`constant/physicalProperties` (ν = 6.6e-4 → Re = 151.5), `constant/momentumTransport`,
`constant/dynamicMeshDict`, `system/fvSchemes`, `system/fvSolution`.

`L1_base` `blockMeshDict` is byte-identical to the one `0.2D_rampU` ran; L2/L3
differ from it **only** in the eleven H*/V* count lines.

Structure (all levels, same as `0.2D_rampU`): E = 2.3e6 Pa, ρ_s = 10000 kg/m³,
ν = 0.4, `LinearElasticPlaneStrain2DLaw`, Up* = 25, h = 0.02 m = 0.2 D, L = 0.35 m.
Kratos mesh `flag.mdpa` is taken unchanged from `../../setup_files/kratos_structure2d`
— the structural grid is deliberately *not* refined, so the study isolates the
fluid discretisation.

Coupling (all levels): IQN-I, ω = 0.01, LS model q = 10, linear predictor,
relative-norm 1e-3 OR 15-iteration limit, Δt = 5e-4 s,
`openfoam.v11` + `kratos_structure.v104`. Decomposition is 6 subdomains for
L1/L2 (matching what `t03d_UP15`/`UP5` were using) and 8 for the not-yet-launched
L3 — a resource choice, not a physical parameter.

The only deliberate departure from `0.2D_rampU/parameters.json`:
`timestep_start` 60000 → **0** and `number_of_timesteps` → 60000, since these are
fresh runs (30 s of physical time) rather than a restart.

## Layout

```
mesh_convergence_0.2D_rampU/
├── make_meshes.sh                       # rebuild all three polyMesh dirs
├── mesh_counts.csv                      # the table above, machine-readable
├── render_meshes.py                     # pvbatch mesh previews
├── preview_<level>_{domain,nearfield,zoom}.png
├── setup_files/
│   ├── openfoam2d_L1_base/              # polyMesh already built
│   ├── openfoam2d_L2_refined/
│   └── openfoam2d_L3_double_refined/
├── L1_base/{setup_case.py,parameters.json,CFD/,CSM/,run_simulation.py}
├── L2_refined/…
└── L3_double_refined/…
```

## Viewing the meshes

All three `CFD/` cases are meshed and ready to open in ParaView:

```bash
paraview L1_base/CFD/a.foam            # or L2_refined / L3_double_refined
```

Use the `~/.local/bin/paraview` wrapper (`pv-launcher`), not
`/opt/ParaView-5.13.3/bin/paraview` directly — it clears `LD_LIBRARY_PATH` so the
bundled Qt wins over the system one. In the reader select **internalMesh** and
set the representation to *Surface With Edges*.

Static previews are regenerated with:

```bash
DISPLAY=:1 XAUTHORITY=$HOME/.Xauthority pvbatch --force-offscreen-rendering render_meshes.py
```

(`pvbatch` needs a GL context; over SSH there is no `DISPLAY`, so borrow the
local session's `:1`. It segfaults on shutdown *after* writing every PNG — the
output is complete, the exit code is not.)

## Running

All three are already set up (`CFD/` meshed, `CSM/` with E = 2.3e6 Pa), so:

```bash
cd L2_refined
python run_simulation.py
```

To rebuild a case from scratch, `python setup_case.py` first.

Then compare tip displacement / C_D / C_L across the three levels — note the
usual caveat that per-run drag and lift come from `case_results.pickle`
(`solution_y`), not `forces.dat`.

Requires OpenFOAM Foundation v11 (`/opt/openfoam11`); the ESI v2406 that is in
`$PATH` by default is not what these cases target.

## Run status

Launched 2026-08-12 11:43 (detached via `setsid nohup`, survives logout):

| level | subdomains | driver PID file | log |
|-------|-----------:|-----------------|-----|
| L1_base    | 6 | `L1_base/.driver_pid`    | `L1_base/run_L1_base_*.log` |
| L2_refined | 6 | `L2_refined/.driver_pid` | `L2_refined/run_L2_refined_*.log` |
| L3_double_refined | 8 | — | not launched (held for later) |

Each has a `purge_postprocessing.sh` watcher guarding its driver PID — required
here because the data disk sits at 98% and the per-timestep
`postProcessing/coconut_*/surface/<time>/` directories otherwise thrash the
filesystem until the run crawls.

To check progress:

```bash
tail -f L1_base/run_L1_base_*.log
kill -0 $(cat L1_base/.driver_pid) && echo alive
```

To stop a run cleanly: kill the purge watcher, `kill -TERM` the driver PID, then
kill the orphaned `mpirun`/Kratos children **by explicit PID** — never a `pkill`
pattern (`foamRun -parallel` substring-matches `coconut_foamRun -parallel`).
