# Splitter-plate thickness study — global stability at Re = 150

Linear global stability analysis of a circular cylinder carrying a rigid rear
splitter plate, for eleven plate thicknesses. Each case computes a steady base
flow and then the direct global spectrum, following the workflow validated in
`../Re150`.

## Geometry

Non-dimensionalised with the cylinder diameter and the free-stream velocity, so
`D = 1`, `U = 1` and `MolVisc = 1/150`. The cylinder is centred at the origin;
the plate is attached to its rear face and reaches to `x = 4`, i.e. a plate
length of **3.5 D** measured from the cylinder surface.

| Case | t/D | Corresponding OpenFOAM case |
| --- | --- | --- |
| `cylinder` | — (no plate) | `Expansion2/thickness_analysis/force_element/cylinder` |
| `thin` | 0.008 → meshed as 0 | `New_anlysis_new_mesh/thin` |
| `t0.1D` | 0.100 | `New_anlysis_new_mesh/0.1D` |
| `t0.2D` | 0.200 | `New_anlysis_new_mesh/0.2D` |
| `t0.3D` | 0.300 | `New_anlysis_new_mesh/0.3D` |
| `t0.4D` | 0.400 | `New_anlysis_new_mesh/0.4D` |
| `t0.5D` | 0.500 | `New_anlysis_new_mesh/0.5D` |
| `t0.6D` | 0.600 | `New_anlysis_new_mesh/0.6D` |
| `t0.7D` | 0.700 | `New_anlysis_new_mesh/0.7D` |
| `t0.775D` | 0.775 | `Expansion3/ubuntu_system/0.775D` |
| `full_D` | 1.000 | `Expansion3/full_cylinder_head` |

At `t/D = 1` the plate is flush with the cylinder and the body becomes a single
shape: a semicircular nose followed by a rectangular afterbody. That is exactly
the `full_cylinder_head` geometry, whose `blockMeshDict` uses one `obstacle`
patch instead of separate `cylinder` and `flap` patches.

```{note}
The **whole** domain is meshed, `x` in [-100, 200] and `y` in [-25, 25]. No
symmetry condition is imposed anywhere: the lower boundary `y = -25` carries
the same far-field condition as the upper one. An earlier version of this study
meshed only `y > 0` and closed it with a symmetry plane, which is cheaper but
buys that saving with two assumptions - that the base flow is symmetric, and
that the only mode of interest is the antisymmetric one. On the full domain
neither is assumed: the base flow may come out asymmetric, and the spectrum
contains the symmetric branch as well.
```

```{warning}
Because the half domain filtered the spectrum down to the antisymmetric modes,
the full domain returns *more* eigenvalues in the same window, including
symmetric ones that were previously invisible. The leading eigenvalue that
`run_continuation.py` picks up may therefore belong to a different branch than
in the half-domain results - check the mode shape before comparing the two.
```

## Four deliberate differences from the OpenFOAM cases

1. **The meshes are new.** FELiCS reads Gmsh meshes (`FELiCSMesh.py` calls
   `gmsh.open` then `gmshio.model_to_mesh`); there is no `polyMesh` reader, and
   the OpenFOAM meshes are one-cell-thick 3D hexes whereas FELiCS needs 2D
   triangles for Taylor–Hood P2/P1. `tools/splitter_mesh.py` regenerates the
   geometry parametrically instead.
2. **The domain is much larger**: `x ∈ [-100, 200]`, `y ∈ [-25, 25]`, against
   `±10 D` laterally in the OpenFOAM cases. Lateral confinement at `±10 D`
   shifts eigenvalues, so the stability meshes are sized like the validated
   `Re150` case. Results are therefore *not* directly comparable to the DNS
   domain — see `tools/splitter_mesh.py` if you want a confined variant.
3. **`thin` is meshed at zero thickness.** Its plate is `t = 0.0008 = 0.008 D`,
   thinner than any element that could resolve it, so it is built as a plate of
   exactly zero thickness. On the full domain such a plate has no interior to
   cut out of the mesh, so it is a line *embedded* in the fine surface
   (`gmsh.model.mesh.embed`), which forces mesh nodes onto it and lets the
   no-slip condition be applied to them. The velocity is then represented
   exactly, but the pressure is continuous across the plate, so this plate
   carries no pressure force - a limitation to keep in mind if you want its
   drag rather than its effect on the wake.
4. **Re = 150 exactly**, whereas the OpenFOAM cases have `nu 0.00066` with
   `D = 0.1` and `U = 1`, i.e. Re = 151.5. Change `REYNOLDS_NUMBER` in
   `tools/make_cases.py` and regenerate if you want to match 151.5.

## Running

```bash
conda activate felics
cd tools
python make_cases.py          # regenerate all case scaffolding (safe to repeat)
python run_continuation.py    # solve every case in continuation order
```

`run_continuation.py` skips cases that already have a `spectrum.csv`, so it can
be resumed after an interruption; `--force` re-runs them, `--only <case>` and
`--from <case>` restrict the range. It writes `leading_modes.csv` at the study
root. A single case can also be run by hand — see that case's `README.md`.

The full-domain meshes hold about 70 000 nodes (≈ 640 000 degrees of freedom),
a little over twice the 33 000 of the half-domain version. Both the base flow
and the spectrum are solved with direct factorisations. Measured on `t0.1D`:
**1391 s** for the base flow, 39 Newton iterations over the ten steps of the
default Reynolds ramp, final residuum 5.4e-14. Expect the spectrum to take
longer than that, and watch the memory during the shift-invert solve.

## Why the base flow diverges if you start the ramp at Re = 50

The Newton iteration is started from a crude analytical field: free stream
everywhere, blended to zero over a band around the body. For the bare cylinder
that field is close enough that an undamped Newton at Re = 50 recovers, though
only barely - its first four residuals are 0.237, 0.061, 0.052, 0.016, which is
not the quadratic convergence of a step taken inside the basin.

Attach a plate and the same starting field is much worse: the zero-velocity band
now wraps a body 3.5 D long instead of a disc, so the initial field is a far
larger perturbation of the true solution. Undamped Newton then blows up on the
third step - measured on `t0.1D`, the residuals go 0.233, 0.084, **237**, 1523,
and on to 1e11. Nothing is wrong with the mesh, the boundary conditions or the
linear solves; it is the classic failure of a full Newton step taken outside the
basin of attraction.

Two changes in `tools/thickness_study.py` fix it, and both are needed:

1. **The ramp starts at Re = 1**, not Re = 50. At Re = 1 the problem is
   essentially Stokes flow, which is linear, so Newton converges from any
   starting field at all. Every later step then starts from the converged
   solution of a nearby problem. The default is
   `DEFAULT_REYNOLDS_NUMBER_RAMP = [1, 5, 10, 20, 35, 50, 75, 100, 125]`.
2. **Every Newton step is damped** by a backtracking line search: the full step
   is tried first, and halved (down to 1/64) until the residuum actually
   decreases. A step computed outside the basin is then shortened rather than
   thrown across the solution. The relaxation factor used is printed on each
   iteration line, so a run that needs damping is visible in the log.

If a case still fails to converge, add entries to the ramp rather than raising
the iteration count - the message from `calculate_base_flow` says which Reynolds
number it stalled at.

The default ramp is deliberately conservative, and on the full-domain meshes
every step costs a fresh factorisation of a ~640 000 degree-of-freedom system.
If you are re-running a case you already know converges, pass a shorter ramp to
`calculate_base_flow` - the cost is close to proportional to the total number of
Newton iterations, so halving the number of ramp steps roughly halves the run:

```python
calculate_base_flow('baseflow.json', [1, 10, 40, 90])
```

## How the eigenvalue guess is chosen

`EigenValueGuess` is the **shift** of the shift-invert search, not a physical
parameter: SLEPc returns the `nSolut` eigenvalues *closest to it*. A shift left
in the wrong place silently returns the wrong part of the spectrum — that is
what happened in `../Re150`, where a shift inherited from the Re = 50 tutorial
returned 100 advection-branch eigenvalues and missed the leading mode entirely.

So the study uses **continuation in thickness**: the bare cylinder is solved
first from the known anchor `0.67+0.16j`, and each converged eigenvalue becomes
the shift for the next thickness. The mode moves smoothly with `t`, so the shift
stays centred on it.

```{warning}
Do not set the shift from the DNS shedding frequency. The base-flow global mode
oscillates more slowly than the saturated wake: for the bare cylinder at
Re = 150 the base-flow mode is `omega = 0.6675` (St = 0.106) while real shedding
is St ≈ 0.18. Using the DNS St would place the shift roughly 1.7x too high.
```

A splitter plate of length 3.5 D is strongly stabilising at this Reynolds
number, so several of these cases may well turn out to be globally **stable**
(every eigenvalue damped). That is a result, not a failure — the tooling reports
the least damped eigenvalue whatever its sign.

## Layout

```
tools/
  splitter_mesh.py           parametric full-domain Gmsh generator
  thickness_study.py         shared base-flow routines
  make_cases.py              generates every case directory
  run_continuation.py        solves the study in order, carries the shift forward
  PlotSpectrumAnnotated.py   spectrum plot, copied into each case
<case>/
  splitter_wake.msh          mesh
  baseflow.json  bc.json     base-flow settings
  solveBaseFlow.py           damped Newton solve, Reynolds ramp from 1 to 150
  out/                       base flow output
  base_flow_for_FELiCS.fel   base flow, as modal-analysis input
  modal_analysis/
    modal.json  bc_modal.json
    output_dir/              spectrum.csv and one file per mode
```
