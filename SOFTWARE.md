# Software used in this study

| No. | Software / library | Version used | Role in this paper | Licence | Where to get it |
|---|---|---|---|---|---|
| 1 | OpenFOAM (ESI-OpenCFD) | v2406 (build 241212) | Rigid-plate DNS (pimpleFoam, Sec. 2.1.1); steady base flows (simpleFoam, Sec. 3.1); host of stabilityFoam; blockMesh/checkMesh/decomposePar/reconstructPar | GPL-3.0 | https://www.openfoam.com (apt: openfoam2406) |
| 2 | OpenFOAM (Foundation) | 11 | Fluid side of all flexible-plate FSI runs (coconut_foamRun = foamRun incompressibleFluid with Laplacian mesh motion); foamPostProcess vorticity; reconstructPar of FSI cases | GPL-3.0 | https://openfoam.org (apt: openfoam11) |
| 3 | Kratos Multiphysics | 10.4.0 | Structural FEM of the plate: total-Lagrangian quads, St Venant-Kirchhoff, Newmark/Bossak, Newton-Raphson (Sec. 2.1.2) | BSD-4 | pip install KratosMultiphysics==10.4.0 |
| 4 | KratosStructuralMechanicsApplication / KratosLinearSolversApplication | 10.4.0 | Elements/constitutive laws and linear solvers used by Kratos | BSD-4 | pip |
| 5 | CoCoNuT (pyfsi) | master commit 0282dd1 (2025-08-07) + local patches in 01_solvers | Partitioned FSI coupling: IQN-ILS (q = 10, omega0 = 0.01), mapping, OpenFOAM-11 and Kratos-10.4 wrappers | GPL-3.0 | https://github.com/pyfsi/coconut |
| 6 | coconut_foamRun | in CoCoNuT tree, compiled with OpenFOAM 11 wmake | OpenFOAM-11 solver driven by CoCoNuT | GPL-3.0 | 01_solvers/coconut/coupling_components/solver_wrappers/openfoam/v11/coconut_foamRun |
| 7 | stabilityFoam (in-house) | this archive; based on Kant et al. (2022), OpenFOAM v2406 | Linearised N-S time stepper about a frozen base flow (Sec. 3.2), source of the DMD snapshots | GPL-3.0 | 01_solvers/stabilityFoam |
| 8 | FELiCS | v3.0.0 (commit 98340943) | Global linear stability eigenvalues/eigenmodes about the base and mean flows (Sec. 5.4, Fig. 4) | GPL-3.0 | https://gitlab.com/felics-group/FELiCS |
| 9 | FEniCSx / DOLFINx | 0.9.0 | Finite-element backend of FELiCS | LGPL-3.0 | conda-forge fenics-dolfinx=0.9 |
| 10 | PETSc / petsc4py (complex build) | 3.22.4 | Sparse linear algebra for FELiCS | BSD-2 | conda-forge |
| 11 | SLEPc / slepc4py | 3.22.2 | Shift-invert eigenvalue solver for FELiCS | BSD-2 | conda-forge |
| 12 | Gmsh (Python API) | 4.15.2 | Unstructured meshes of the FELiCS cases (splitter_mesh.py) | GPL-2.0+ | conda-forge python-gmsh |
| 13 | Python (figures) | 3.14.6 | Figure builders; numpy 2.4.4, scipy 1.17.1, matplotlib 3.10.8, Pillow 12.2.0 | PSF | https://python.org / miniforge |
| 14 | Python (field extraction) | 3.10.12 | fluidfoam 0.2.9 (OpenFOAM field reader), numpy 1.26.4, scipy 1.15.3, matplotlib 3.5.1 | PSF | Ubuntu 22.04 system Python |
| 15 | Python (CoCoNuT driver) | 3.14 workstation / 3.12 container | numpy 2.4.6, scipy 1.17.1, pandas 3.0.3, matplotlib 3.10.9 | PSF |  |
| 16 | DMD, POD (snapshot), PCA codes (in-house) | this archive | Leading-mode growth rate/frequency (Sec. 3.3), wake POD (Sec. 3.4), structural PCA (Sec. 3.5, Table 4) | GPL-3.0 | 03_stability_POD_PCA |
| 17 | Tecplot 360 EX | 2021 R2 | Mean-flow streamline/vorticity panels of Fig. 3(a-i) (layouts in 04_figures) and FELiCS mode panels of Fig. 4(d-f) (commercial) | Commercial | https://tecplot.com |
| 18 | ParaView | 5.13.3 | Inspection and vorticity rendering of OpenFOAM/FELiCS fields | BSD-3 | https://paraview.org |
| 19 | Open MPI | 4.1.2 | Parallel runs of OpenFOAM | BSD-3 | apt |
| 20 | GCC | 11.4.0 | Compilation of stabilityFoam and coconut_foamRun | GPL-3.0 | apt build-essential |
| 21 | Ubuntu | 22.04.5 LTS (workstation) / 24.04 (container) | Operating system |  |  |
| 22 | Singularity / Apptainer + SLURM | — | Container runtime and scheduler on the UNR Pronghorn cluster (stability-map runs) | BSD-3 | 01_solvers/container/coconut_of11_kratos104.def |

System packages needed before installing the solvers: see `INSTALL.md` §0.
