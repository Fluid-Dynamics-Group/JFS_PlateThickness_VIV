# Linear stability by time stepping (Secs. 3.1–3.3, Fig. 4 DMD points)

Procedure of Kant et al. (2022): `simpleFoam` (8000 iterations) gives the base flow UB;
`tools/seed_paper_procedure.py` writes U = UB + 0.01 e_x and copies UB into `stability/0`;
`stabilityFoam` (01_solvers, OpenFOAM v2406) marches the linearised equations; DMD
(`03_stability_POD_PCA/DMD`, `tools/dmd_full_D.py`) extracts sigma and f of the leading mode.

`DMD_full_D/paper_procedure/run_paper_procedure.sh` runs the chain for h/D = 1. `DMD_cylinder` is
the bare cylinder. The other thicknesses use the same files, with the rigid meshes of
`02_cases/rigid_pimpleFoam_v2406` (see `03_stability_POD_PCA/DMD/dmd_all_cases.py` for the case list).
