# Passive control strategy for vortex shedding suppression from circular cylinders using an attached splitter plate

**Iman Mirafzal, Tulsi Ram Sahu, Aditya G. Nair**
Department of Mechanical Engineering, University of Nevada, Reno

Code, case files and figure scripts for the paper submitted to the *Journal of Fluids and Structures*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24803877.svg)](https://doi.org/10.5281/zenodo.24803877)

<p align="center">
  <img src="assets/fig1_setup_mesh.png" width="100%">
</p>
<p align="center"><em>Cylinder of diameter D with an attached splitter plate of length L and thickness h, the M1–M3 meshes, and the mesh-convergence check (Fig. 1 of the paper).</em></p>

## Overview

We study a fixed circular cylinder with an attached rigid or flexible splitter plate at Re = 150. The plate thickness h/D is varied from 0.1 to 1. For L/D = 3.5, plates with h/D ≈ 0.23–0.73 suppress von Kármán shedding completely, and the wake becomes steady. Outside this range the wake returns to periodic shedding. For flexible plates, the plate reduced velocity U<sub>p</sub>* = U/(f<sub>n,p</sub> D) sets whether the steady state survives and when the plate tip locks in to the plate's natural frequency. The study is extended to L/D = 5.

The repository contains everything needed to:

- **re-run the simulations:**
  - rigid plates (OpenFOAM v2406, `pimpleFoam`);
  - flexible plates (FSI: OpenFOAM 11 + Kratos 10.4, coupled by CoCoNuT);
- **re-run the stability analysis:**
  - linear stability by time stepping (`stabilityFoam`) followed by DMD;
  - global eigenvalues with FELiCS;
- **re-run the modal analysis:** wake POD and structural PCA/POD;
- **re-draw every figure of the paper** (Figs. 1–6) from Python.

## Numerical framework

| Part of the study | Tool | Folder |
|---|---|---|
| Rigid plate, unsteady flow | OpenFOAM v2406 `pimpleFoam` | `02_cases/rigid_pimpleFoam_v2406` |
| Flexible plate, fluid side | OpenFOAM 11, `coconut_foamRun` | `01_solvers/coconut`, `02_cases/fsi_coconut_of11_kratos104` |
| Flexible plate, structure | Kratos Multiphysics 10.4 (Structural Mechanics) | same |
| Fluid–structure coupling | CoCoNuT (IQN-ILS / IBQN), patched | `01_solvers/coconut` |
| Base flows | OpenFOAM v2406 `simpleFoam` | `02_cases/lsa_stabilityFoam_v2406` |
| Linear stability by time stepping | in-house `stabilityFoam` (OpenFOAM v2406) | `01_solvers/stabilityFoam` |
| Growth rate and frequency from snapshots | DMD (Python) | `03_stability_POD_PCA/DMD` |
| Global eigenvalue problem | FELiCS v3.0.0 (FEniCSx 0.9, SLEPc) | `02_cases/lsa_felics_v3` |
| Wake modes / plate modes | POD and PCA (Python) | `03_stability_POD_PCA/POD_wake`, `03_stability_POD_PCA/PCA_structure` |

<p align="center">
  <img src="assets/fig4_stability.png" width="100%">
</p>
<p align="center"><em>Growth rate and frequency of the leading global mode from LSA (FELiCS), DMD of the linearised runs, and DNS (Fig. 4).</em></p>

## Key result: stability map

<p align="center">
  <img src="assets/fig5_stability_map.png" width="100%">
</p>
<p align="center"><em>Steady and shedding regimes of flexible plates in the (h/D, U<sub>p</sub>*) plane for L/D = 3.5 and 5, tip response and loads (Fig. 5).</em></p>

## Repository contents

| Path | Description |
|---|---|
| `01_solvers/coconut/` | CoCoNuT as used, with the OpenFOAM 11 FSI solver `coconut_foamRun` and the Kratos 10.4 wrapper |
| `01_solvers/coconut_local_changes_vs_upstream_0282dd1.patch` | Every change made to upstream CoCoNuT (commit `0282dd1`) |
| `01_solvers/stabilityFoam/` | Linearised Navier–Stokes solver (OpenFOAM v2406) |
| `01_solvers/container/` | Singularity/Apptainer recipe used on the HPC cluster (Ubuntu 24.04 + OpenFOAM 11 + Kratos 10.4) |
| `02_cases/full_cases/` | **Two complete, ready-to-run cases** with mesh and reference results: rigid plate h/D = 0.3 (OpenFOAM v2406) and flexible plate h/D = 0.3, U<sub>p</sub>* = 35 (CoCoNuT + OpenFOAM 11 + Kratos 10.4) |
| `02_cases/rigid_pimpleFoam_v2406/` | Rigid plates, h/D = 0.1 … 0.9, 0.775 and 1 (input files, `Allrun`) |
| `02_cases/fsi_coconut_of11_kratos104/` | Flexible plates: the U<sub>p</sub>* sweep at h/D = 0.3, the h/D sweep, the M1–M3 mesh study, and the generators of the L/D = 3.5 and 5 stability maps |
| `02_cases/lsa_stabilityFoam_v2406/` | Base-flow and `stabilityFoam` cases (h/D = 1 and bare cylinder) |
| `02_cases/lsa_felics_v3/` | FELiCS inputs for each thickness and the conda environment used |
| `03_stability_POD_PCA/` | DMD, wake POD, plate PCA/POD, and the Turek–Hron FSI2 validation |
| `figures/` | The figure files of the paper and supplement **as submitted** (PNG; Fig. 1 also PDF), with the script that builds each one |
| `04_figures/src/` | The builders of Figs. 1–6 (`publication/first_draft_figures_oct24/jfs_v2/make_fig?.py`), every script and small data file they read, and the scripts that extracted that data from the simulations |
| `04_figures/LARGE_INPUT_DATA_MANIFEST.csv` | The 32 larger figure inputs (234 MB), deposited separately, with sha256 checksums |
| `configure.py` | Rewrites the absolute paths in the scripts to the location of this repository |
| `SOFTWARE.md`, `software_table.csv` | Every program and library used, with versions and licences |
| `INSTALL.md` | Full installation instructions |
| `FIGURES.md` | Figure → builder script → data → extraction script |
| `DATA_AVAILABILITY.md` | What data is where |

## Software

| Software | Version |
|---|---|
| OpenFOAM (ESI) | v2406 |
| OpenFOAM (Foundation) | 11 |
| Kratos Multiphysics | 10.4.0 |
| CoCoNuT | commit `0282dd1` + patch in `01_solvers/` |
| FELiCS | v3.0.0 (commit `98340943`), with DOLFINx 0.9.0, PETSc/SLEPc 3.22 (complex), Gmsh 4.15.2 |
| Python (analysis, figures) | 3.10–3.14 with numpy, scipy, matplotlib, Pillow, fluidfoam 0.2.9 |
| Open MPI / GCC | 4.1.2 / 11.4.0 |
| Operating system | Ubuntu 22.04 (workstation), Ubuntu 24.04 (container) |
| Optional, figure panels only | Tecplot 360 EX 2021 R2, ParaView 5.13.3 |

The full list is in [`SOFTWARE.md`](SOFTWARE.md).

## Installation

Tested on Ubuntu 22.04 and 24.04. The detailed guide is [`INSTALL.md`](INSTALL.md).

**1. System packages (install these first)**

```bash
sudo apt-get update
sudo apt-get install -y build-essential flex bison zlib1g-dev cmake git wget curl \
    ca-certificates gnupg software-properties-common \
    libopenmpi-dev openmpi-bin \
    libreadline-dev libncurses-dev libgmp-dev libmpfr-dev libboost-system-dev \
    libboost-thread-dev libscotch-dev libptscotch-dev libfftw3-dev \
    python3 python3-dev python3-pip python3-venv \
    libgl1 libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1
```

**2. Clone this repository**

```bash
git clone https://github.com/Imanmirafzal/JFS_PlateThickness_VIV.git
cd JFS_PlateThickness_VIV
```

**3. OpenFOAM v2406 (rigid plates, base flows, stabilityFoam)**

```bash
curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo apt-get install -y openfoam2406-default
source /usr/lib/openfoam/openfoam2406/etc/bashrc
cd 01_solvers/stabilityFoam && wmake && cd -
```

**4. OpenFOAM 11 (fluid side of the FSI runs)**

Open a new shell for this step. v2406 and 11 can be installed side by side, but only one may be sourced per shell.

```bash
sudo sh -c "wget -O - https://dl.openfoam.org/gpg.key > /etc/apt/trusted.gpg.d/openfoam.asc"
sudo add-apt-repository http://dl.openfoam.org/ubuntu
sudo apt-get update && sudo apt-get install -y openfoam11
```

**5. Kratos 10.4 and CoCoNuT (Python ≥ 3.11)**

```bash
python3 -m venv ~/coconut_env && source ~/coconut_env/bin/activate
pip install -r requirements_coconut.txt
export PYTHONPATH=$PWD/01_solvers:$PYTHONPATH
export COCONUT_MACHINE=container
python3 -c "import coconut, KratosMultiphysics.StructuralMechanicsApplication; print('ok')"
```

`coconut_foamRun` is compiled automatically with OpenFOAM 11 the first time an FSI case runs. To use the container instead of steps 4–5, run `cd 01_solvers/container && sudo ./build_container.sh`.

**6. FELiCS v3.0.0 (global stability eigenvalues)**

```bash
git clone https://gitlab.com/felics-group/FELiCS.git && cd FELiCS && git checkout 98340943
conda env create -f installation/felics_v3.0.0_env.yml -n felics
conda activate felics && pip install -e installation/
```

The exact environment used is in `02_cases/lsa_felics_v3/felics_conda_env_as_used.yml`.

**7. Python packages for the analysis and figures**

```bash
pip install -r requirements_figures.txt
```

## Usage

### Reproduce the figures

```bash
# 1. download the large figure inputs (Zenodo, see "Data availability") and
#    extract them into 04_figures/src/ (paths are in 04_figures/LARGE_INPUT_DATA_MANIFEST.csv)
# 2. point the scripts at this folder
python3 configure.py
# 3. build Figs. 1-6
cd 04_figures/src/publication/first_draft_figures_oct24/jfs_v2
for i in 1 2 3 4 5 6; do python3 make_fig$i.py; done
```

`configure.py --undo` restores the original paths. `configure.py --raw-data DIR` also maps the paths of the raw simulation output, which the extraction scripts need.

Outputs: Fig. 1 is written to `04_figures/src/publication/first_draft_figures_oct24/`, Figs. 2–6 to `jfs_v2/`.

**Supplementary figures** (from the repository root)

```bash
cd 04_figures/src/publication/validation/fsi2
python3 plot_validation.py              # Turek–Hron FSI2 validation   -> validation_fsi2_turek.png
python3 make_felics_onset_lsa_dmd.py    # LSA / DMD validation          -> fig_felics_onset_lsa_dmd.png
```

**Check against the submitted manuscript** (2026-12-03, clean copy of this repository plus the Zenodo data):

| Figure | Result |
|---|---|
| Fig. 1 (PDF) | identical page (pixel for pixel; only the creation date inside the PDF differs) |
| Figs. 2, 4, 5, 6 | identical files (byte for byte) |
| Fig. 3 | visually identical; 0.4 % of pixels differ by anti-aliasing along streamlines and text |
| Supplementary FSI2 and LSA/DMD figures | identical files (byte for byte) |

[`FIGURES.md`](FIGURES.md) lists, for each panel, the script, the data it reads and the script that produced that data.

### Re-run the simulations

The quickest start is the two complete cases in [`02_cases/full_cases/`](02_cases/full_cases/README.md):

```bash
# rigid plate, h/D = 0.3 (OpenFOAM v2406)
source /usr/lib/openfoam/openfoam2406/etc/bashrc
cd 02_cases/full_cases/rigid_h0.3D_pimpleFoam_v2406 && ./Allrun 24

# flexible plate, h/D = 0.3, U_p* = 35 (new shell: OpenFOAM 11 + Kratos 10.4 + CoCoNuT)
source /opt/openfoam11/etc/bashrc && source ~/coconut_env/bin/activate
export PYTHONPATH=$PWD/01_solvers:$PYTHONPATH COCONUT_MACHINE=container
cd 02_cases/full_cases/flexible_h0.3D_UPs35_coconut_of11_kratos104 && ./Allrun
```

Each folder has the reference results of the original run to compare with. Every other case:

| Case | Command |
|---|---|
| Rigid plate, h/D = 0.3 (OpenFOAM v2406) | `cd 02_cases/rigid_pimpleFoam_v2406/h_0.3D && ./Allrun` |
| Flexible plate, h/D = 0.3, U<sub>p</sub>* = 35 (OpenFOAM 11 + Kratos + CoCoNuT) | `cd 02_cases/fsi_coconut_of11_kratos104/turek/t03d_UP35 && python3 setup_case.py && python3 run_simulation.py` |
| Any point (h/D, U<sub>p</sub>*) of the stability map | `python3 02_cases/fsi_coconut_of11_kratos104/stability_map_generators/LD3p5/make_cases.py` (`LD5/make_cases_LD.py` for L/D = 5) |
| LSA by time stepping and DMD | `02_cases/lsa_stabilityFoam_v2406/DMD_full_D/paper_procedure/run_paper_procedure.sh`, then `03_stability_POD_PCA/DMD/dmd_all_cases.py` |
| Global LSA eigenvalues (FELiCS) | see `02_cases/lsa_felics_v3/thickness_analysis/t0.3D/README.md` |
| Wake POD / plate PCA | `03_stability_POD_PCA/POD_wake/pod_analysis.py`, `03_stability_POD_PCA/PCA_structure/` |

Each case folder has its own README.

Approximate cost:

| Run | Resources | Wall time |
|---|---|---|
| Rigid plate, 120 s | 24 MPI ranks | 1–2 days |
| Flexible plate, 20 s at Δt = 1e-4 s | 6 fluid ranks + 1 Kratos | ~4.4 days |
| `stabilityFoam` LSA, 20 s | 8 ranks | ~1 day |
| FELiCS eigenproblem per thickness | 1 node | up to 1 h |

## Data availability

The raw simulation output (several TB) is not in this repository. [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md) describes the tiers:

| Tier | Content | Where |
|---|---|---|
| 1 | Code, solver sources and patches, case inputs, analysis and figure scripts | this repository, archived on Zenodo: [10.5281/zenodo.24803877](https://doi.org/10.5281/zenodo.24803877) |
| 2 | Larger figure inputs (234 MB, listed in `04_figures/LARGE_INPUT_DATA_MANIFEST.csv`) | Zenodo, DOI: *to be added* |
| 3 | Reduced output: force and tip-displacement histories, base flows, FELiCS spectra | Zenodo, DOI: *to be added* |
| 4 | Full raw output (OpenFOAM time folders, CoCoNuT result files) | on request from the corresponding author |

Three panel groups were made interactively and cannot be rebuilt from a script:

- Fig. 1(b–g): a raster image.
- Fig. 3(a–i): Tecplot renders; layouts are included.
- Fig. 4(d–f): Tecplot renders; the input data are included.

## Citation

If you use this code, please cite:

**I. Mirafzal, T. R. Sahu, A. G. Nair**, *Passive control strategy for vortex shedding suppression from circular cylinders using an attached splitter plate*, submitted to the Journal of Fluids and Structures (2026). The DOI will be added on publication.

```bibtex
@article{Mirafzal2026splitter,
  author  = {Mirafzal, Iman and Sahu, Tulsi Ram and Nair, Aditya G.},
  title   = {Passive control strategy for vortex shedding suppression from circular cylinders using an attached splitter plate},
  journal = {Journal of Fluids and Structures},
  year    = {2026},
  note    = {Submitted}
}
```

Please also cite the solvers this work builds on:

- OpenFOAM;
- Kratos Multiphysics;
- CoCoNuT (Delaissé et al.);
- FELiCS.

## License

Released under the GNU General Public License v3.0 ([`LICENSE`](LICENSE)), because the solvers derive from OpenFOAM, CoCoNuT and FELiCS, which are all GPL-3.0. The upstream licence files are kept in their folders.
