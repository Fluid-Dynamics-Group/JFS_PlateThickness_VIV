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
