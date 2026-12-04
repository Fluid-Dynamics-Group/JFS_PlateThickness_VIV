# Rigid splitter plates (Sec. 2.1.1, Figs. 2–4) — pimpleFoam, OpenFOAM v2406 (ESI-OpenCFD)

One folder per plate thickness h/D (D = 0.1 m, U = 1 m/s, nu = 6.6e-4 m^2/s, so Re = 151.5;
the paper rounds to Re = 150).
Each holds `system/`, `constant/` (without the mesh) and `0/`; the mesh is rebuilt by
`blockMesh` from `system/blockMeshDict` (the h/D = 0.3 mesh has 98 252 cells; `checkMesh` it).
Run `./Allrun`. Schemes (`system/fvSchemes`): backward in time, `cellLimited Gauss linear 1`
gradients, `Gauss linearUpwind grad(U)` convection, as in Sec. 2.1.1.

`snappyHexMeshDict`, `surfaceFeatureExtractDict`, `constant/triSurface` are leftovers of the
template the cases were cloned from and are not used by `Allrun`.

Missing here: the bare cylinder and the "thin" (h/D -> 0) runs, whose original folders
are on an archive disk; their post-processed fields are in the figure-data deposit
(`fields/rigid_cyl.npz`, `fields/rigid_thin.npz`).

**Wall boundary condition.** The paper (Sec. 2) uses slip top and bottom walls. The `0/U` files
in these folders are the initial files of the runs and have **no-slip** top and bottom walls. The
h/D = 0.3 run was switched to slip at t = 13.1 s and ran with slip to t = 120 s (verified from its
time folders). To run with the paper's conditions from the start, set slip in `0/U`:

```bash
foamDictionary -entry boundaryField/top/type    -set slip 0/U
foamDictionary -entry boundaryField/bottom/type -set slip 0/U
```

`../full_cases/rigid_h0.3D_pimpleFoam_v2406` already uses slip walls and includes the mesh.
