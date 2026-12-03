# `vorticityz/` - z-vorticity of the leading global mode, per case

Every case directory carries a `vorticityz/` folder holding the z-vorticity
`omega_z = dv/dx - du/dy` of its **leading global eigenmode**, ready to open in ParaView and
in Tecplot. 39 cases: the whole thickness sweep, the mesh-convergence twin, and the bare
cylinder Reynolds sweep.

```{note}
These are linear stability eigenmodes, not POD or DMD modes. The DMD results of the study
live in `DMD_first_unstable_cases/`.
```

## Files

| File | Use |
| - | - |
| `vorticity_z.xmf` | **open this in ParaView** (reads `vorticity_z.h5` and `mesh.h5`) |
| `vorticity_z.dat` | **open this in Tecplot** - ASCII FE-triangle zone, ~36 MB per case |
| `vorticity_z.h5` | the five variables, referenced by the `.xmf` |
| `mesh.h5` | nodes and triangles |
| `leading_mode.xmf` / `.h5` | the mode itself, `ux`, `uy`, `p` as real and imaginary parts |
| `leading_mode_vorticity.xmf` / `.h5` | the vorticity as FELiCS wrote it, before phase fixing; kept as provenance |

## Variables

| Variable | Meaning |
| - | - |
| `omega_z_real` | real part, i.e. the snapshot at `t = 0`. **This is the one to plot.** |
| `omega_z_imag` | imaginary part, the same structure a quarter period later |
| `omega_z_mag` | envelope, `sqrt(real^2 + imag^2)` |
| `omega_z_real_unitnorm` | `omega_z_real` at unit velocity norm, for comparing cases |
| `omega_z_mag_unitnorm` | `omega_z_mag` at unit velocity norm |

The physical field of a global mode at time `t` is `Re(omega_z * exp(lambda * t))`, with
`lambda` from `leading_modes_lambda.csv`.

## Two normalisations were applied, and why

An eigenvector has **no absolute amplitude and no absolute phase**. Left untouched, the real
parts of two cases are snapshots of *different instants* at *arbitrary scales*, and laying
them side by side is meaningless.

* **Phase**: each mode is rotated so that the transverse velocity is real and positive where
  its magnitude peaks inside the near-wake window `x` in `(-2, 25)`, `y` in `(-3, 3)`. This is
  the convention `tools/mode_field_extraction.py` already uses for the twelve-panel figures,
  so the exported fields show the same instant of the oscillation in every case.
* **Amplitude**: the `_unitnorm` variables divide by `sqrt(integral of (|ux|^2 + |uy|^2) dA)`
  over that window. `PlotModeFields.py` computes the same measure as a sum over a uniform
  grid; on the unstructured mesh the nodes crowd around the body, so the nodal areas are used
  as weights. The two differ by a constant grid-cell factor, identical for every case.

```{warning}
`peak/norm` varies from about 1 to 1800 across the sweep, because the mode migrates
downstream as the plate thickens and increasingly little of it falls inside the window that
sets the norm. That is physics, not a defect, but it does mean a single shared colour range
across all cases will saturate some panels. Set the range per case, or clip at a percentile.
```

## How it was produced

```bash
python tools/export_leading_mode_vorticity.py          # loads each mode, computes omega_z
python tools/export_leading_mode_vorticity_fields.py   # phase fixes and writes both formats
```

The leading mode is searched across **every** analysis directory of a case
(`modal_analysis`, `modal_analysis_scan`, `branch_search`), because shift-invert only returns
eigenvalues near its shift. For most plates thicker than about 0.4 D the leading mode lives in
`branch_search`, not in `modal_analysis`.

```{warning}
The first script needs the lambda clone on the path, because the main clone cannot re-import
its own mode files:

    PYTHONPATH=/home/iman/FELICS/FELiCS-lambda/src python tools/export_leading_mode_vorticity.py

`Reader._get_list_available_vars` strips the scalar datasets `omega`, `gain` and `number` from
the variable list but not `m`, the wavenumber that `Mode.export_to_h5` writes into every mode
file, so reading one raises `Illegal slicing argument for scalar dataspace`. The fix is in
`FELiCS-lambda` and has not been ported to the main clone.
```

## Verified

Both formats were loaded back in their target applications and agree per case:

| Case | nodes | cells | `omega_z_real` range |
| - | - | - | - |
| `cylinder` | 274998 | 549208 | -2.4219e-02 .. 2.1099e-02 |
| `t0.2D` | 281010 | 560800 | -1.8170e-02 .. 1.8278e-02 |
| `t0.775D` | 277851 | 554468 | -2.1204e-02 .. 2.0674e-02 |
| `full_D` | 276312 | 551400 | -1.9311e-02 .. 1.8888e-02 |

ParaView 5.13 (`XDMFReader`) and Tecplot 360 2021R2 (`pytecplot 1.7.4`) return identical
values on every one.
