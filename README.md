# Passive control strategy for vortex shedding suppression from circular cylinders using an attached splitter plate

**Iman Mirafzal, Tulsi Ram Sahu, Aditya G. Nair**
Department of Mechanical Engineering, University of Nevada, Reno

Code, case files and figure scripts for the paper submitted to the *Journal of Fluids and Structures*.

Code: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24803877.svg)](https://doi.org/10.5281/zenodo.24803877) &nbsp; Data: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24803988.svg)](https://doi.org/10.5281/zenodo.24803988)

<p align="center">
  <img src="assets/fig1_setup_mesh.png" width="100%">
</p>
<p align="center"><em>Cylinder of diameter D with an attached splitter plate of length L and thickness h, the M1–M3 meshes, and the mesh-convergence check (Fig. 1 of the paper).</em></p>

## Overview

We study a fixed circular cylinder with an attached rigid or flexible splitter plate at Re = 151.5 (U = 1 m/s, D = 0.1 m, ν = 6.6×10⁻⁴ m²/s; the paper rounds to 150, and the FELiCS eigenvalue problems are solved at Re = 150). The plate thickness h/D is varied from 0.1 to 1. For L/D = 3.5, plates with h/D ≈ 0.23–0.73 suppress von Kármán shedding completely, and the wake becomes steady. Outside this range the wake returns to periodic shedding. For flexible plates, the plate reduced velocity U<sub>p</sub>* = U/(f<sub>n,p</sub> D) sets whether the steady state survives and when the plate tip locks in to the plate's natural frequency. The study is extended to L/D = 5.

**Definition of U<sub>p</sub>\*.** f<sub>n,p</sub> is the first clamped–free Euler–Bernoulli frequency of the plate with the plain Young's modulus, (1.875²/2π)·√(E h²/(12 ρ<sub>s</sub> L⁴)); the case generators set E from it. The plate is modelled in Kratos in plane strain (ν = 0.4), whose first in-vacuo frequency is higher by 8.1 % at h/D = 0.3 (1.10 at h/D = 0.1 down to 0.99 at h/D = 0.775, where shear deformation of the short, thick plate lowers it). `tests/test_plate_frequency.py` computes this for every thickness of the stability map.

## Quick start

```bash
git clone https://github.com/Imanmirafzal/JFS_PlateThickness_VIV.git && cd JFS_PlateThickness_VIV
conda env create -f environment.yml && conda activate jfs-figures
pip install -r requirements_figures.txt   # pinned figure environment
./download_data.sh            # figure input data from Zenodo (sha256-checked)
./reproduce_figures.sh        # all figures -> figures/rebuilt/, compared with figures/
tests/run_all.sh              # every test; solver tests run if OpenFOAM/Kratos are installed (INSTALL.md)
```

| What | Needs | Time |
|---|---|---|
| Rebuild all figures (`./reproduce_figures.sh`) | the figure environment + Zenodo data | ~1–5 min on a laptop |
| All tests (`tests/run_all.sh`), incl. short runs of the rigid, FSI and stabilityFoam cases | OpenFOAM v2406, OpenFOAM 11, Kratos 10.4 | ~5 min on 8 cores |
| Rigid plate, full run (120 s) | OpenFOAM v2406 | 1–2 days on 24 cores |
| Flexible plate, full run (20 s at Δt = 10⁻⁴ s) | OpenFOAM 11 + Kratos 10.4 + CoCoNuT | ~4.4 days on 7 cores |
| `stabilityFoam` LSA + DMD (20 s) | OpenFOAM v2406 | ~1 day on 8 cores |
| FELiCS eigenproblem, per thickness | FELiCS v3.0.0 | up to 1 h |

## Numerical framework

| Part of the study | Tool | Folder |
|---|---|---|
| Rigid plate, unsteady flow | OpenFOAM v2406 `pimpleFoam` | `02_cases/rigid_pimpleFoam_v2406` |
| Flexible plate, fluid side | OpenFOAM 11, `coconut_foamRun` | `01_solvers/coconut`, `02_cases/fsi_coconut_of11_kratos104` |
| Flexible plate, structure | Kratos Multiphysics 10.4 (Structural Mechanics) | same |
| Fluid–structure coupling | CoCoNuT (IQN-ILS), patched | `01_solvers/coconut` |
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
| `01_solvers/container/` | Singularity/Apptainer recipe (Ubuntu 24.04 + OpenFOAM 11 + Kratos 10.4) |
| `02_cases/full_cases/` | **Two complete, ready-to-run cases** with mesh and reference results: rigid plate h/D = 0.3 and flexible plate h/D = 0.3, U<sub>p</sub>* = 35 |
| `02_cases/rigid_pimpleFoam_v2406/` | Rigid plates, h/D = 0.1 … 0.9, 0.775 and 1 |
| `02_cases/fsi_coconut_of11_kratos104/` | Flexible plates: the U<sub>p</sub>* sweep at h/D = 0.3, the h/D sweep, the M1–M3 mesh study, and the generators of the L/D = 3.5 and 5 stability maps |
| `02_cases/lsa_stabilityFoam_v2406/` | Base-flow and `stabilityFoam` cases (h/D = 1 and bare cylinder), one script each |
| `02_cases/lsa_felics_v3/` | FELiCS inputs and results for each thickness, and the conda environment used |
| `03_stability_POD_PCA/` | DMD, wake POD, plate PCA/POD |
| `04_figures/src/` | The figure builders (`publication/paper_figures/final/make_fig?.py`, `publication/validation/fsi2/` for the supplement), every script and small data file they read (`stability_map/`: the stability-map tables), and the scripts that extracted the data from the simulations |
| `figures/` | The figure files of the paper and supplement **as submitted** |
| `tests/` | Test suite ([`tests/README.md`](tests/README.md)) |
| `paths.py` | Maps the workstation paths named in the scripts to this repository or to `$JFS_DATA` |
| `download_data.sh`, `reproduce_figures.sh`, `Makefile` | Fetch the figure data; rebuild the figures; entry points (`make help`) |
| `environment.yml` + `requirements_figures.txt`, `requirements_coconut.txt` | Python environments (figures; CoCoNuT + Kratos) |
| `SOFTWARE.md`, `INSTALL.md`, `FIGURES.md`, `DATA_AVAILABILITY.md` | Software and versions; installation; figure → script → data; what data is where |

## Installation

Tested on Ubuntu 22.04 and 24.04. **[`INSTALL.md`](INSTALL.md)** has every step: the system packages to install first, OpenFOAM v2406 (+ `stabilityFoam`), OpenFOAM 11, Kratos 10.4 + CoCoNuT, FELiCS v3.0.0, and the Python environments. Only the figure environment (`environment.yml` + `requirements_figures.txt`) is needed to rebuild the figures.

## Usage

### Reproduce the figures

```bash
./download_data.sh          # or: ./download_data.sh --zip JFS_PlateThickness_VIV_figure_data.zip
./reproduce_figures.sh
```

Every figure of the paper (Figs. 1–6) and the supplement (Turek–Hron FSI2 validation, LSA/DMD validation) is written to `figures/rebuilt/` and compared with the submitted file in `figures/`. With the pinned environment (`environment.yml` + `requirements_figures.txt`):

| Figure | Result |
|---|---|
| Fig. 1 (PDF) | identical page, pixel for pixel (only the creation date inside the PDF differs) |
| Figs. 2, 4, 5, 6 and both supplementary figures | identical files, byte for byte |
| Fig. 3 | visually identical; 0.4 % of pixels differ by anti-aliasing along streamlines and text |

With other library versions the figures are visually identical. [`FIGURES.md`](FIGURES.md) lists, for each panel, the script, the data it reads and the script that produced that data. The scripts name files by their original paths and resolve them through `paths.py`; nothing has to be configured.

### Re-run the simulations

The quickest start is the two complete cases in [`02_cases/full_cases/`](02_cases/full_cases/README.md); each has `Allrun`, `get_results.py` and the results of the original run to compare with.

```bash
# rigid plate, h/D = 0.3 (OpenFOAM v2406)
source /usr/lib/openfoam/openfoam2406/etc/bashrc
cd 02_cases/full_cases/rigid_h0.3D_pimpleFoam_v2406 && ./Allrun 24 && python3 get_results.py

# flexible plate, h/D = 0.3, U_p* = 35 (new shell: OpenFOAM 11 + Kratos 10.4 + CoCoNuT)
source /opt/openfoam11/etc/bashrc && source ~/coconut_env/bin/activate
export PYTHONPATH=$PWD/01_solvers:$PYTHONPATH
cd 02_cases/full_cases/flexible_h0.3D_UPs35_coconut_of11_kratos104 && ./Allrun && python3 get_results.py
```

Every other case:

| Case | Command |
|---|---|
| Rigid plate, any thickness (OpenFOAM v2406) | `cd 02_cases/rigid_pimpleFoam_v2406/h_0.3D && ./Allrun` |
| Flexible plate, U<sub>p</sub>* sweep at h/D = 0.3 (and h/D = 0.1) | `cd 02_cases/fsi_coconut_of11_kratos104/turek/t03d_UP35 && python3 setup_case.py && python3 run_simulation.py` |
| Any point (h/D, U<sub>p</sub>*) of the stability maps | `python3 02_cases/fsi_coconut_of11_kratos104/stability_map_generators/LD3p5/make_cases.py` (`LD5/make_cases_LD.py` for L/D = 5); SLURM job scripts included |
| LSA by time stepping + DMD (h/D = 1; bare cylinder) | `02_cases/lsa_stabilityFoam_v2406/DMD_full_D/paper_procedure/run_paper_procedure.sh 8` (`DMD_cylinder/...`) |
| Global LSA eigenvalues (FELiCS) | see `02_cases/lsa_felics_v3/thickness_analysis/t0.3D/README.md` |
| Wake POD / plate PCA | `03_stability_POD_PCA/POD_wake/pod_analysis.py`, `03_stability_POD_PCA/PCA_structure/` |

The extraction and analysis scripts read the raw simulation output; put it under `$JFS_DATA` (default `data/`) in the layout described in `paths.py`.

### Tests

`tests/run_all.sh` runs every test and prints a summary ([`tests/README.md`](tests/README.md)): the stability-map generators against the recorded case tables, the plate frequency (Kratos eigenvalue analysis), all figures against `figures/`, and short runs of the rigid case (200 steps), the FSI case (50 coupled steps, compared with the original run) and the `stabilityFoam` chain. The tests that need no CFD solver also run on GitHub Actions on every push.

## Data availability

The raw simulation output (several TB) is not in this repository. [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md) describes the tiers:

| Tier | Content | Where |
|---|---|---|
| 1 | Code, solver sources and patches, case inputs, analysis and figure scripts, tests | this repository, archived on Zenodo: [10.5281/zenodo.24803877](https://doi.org/10.5281/zenodo.24803877) |
| 2 | Figure input data (234 MB, `04_figures/LARGE_INPUT_DATA_MANIFEST.csv`), the submitted figures, and the full-resolution reference results of the two complete cases | Zenodo: [10.5281/zenodo.24803988](https://doi.org/10.5281/zenodo.24803988) (`./download_data.sh`) |
| 3 | Complete output of the two complete cases (rigid h/D = 0.3; flexible h/D = 0.3, U<sub>p</sub>* = 35) | same Zenodo record: [10.5281/zenodo.24803988](https://doi.org/10.5281/zenodo.24803988) |
| 4 | Full raw output of all other runs (several TB) | on request from the corresponding author |

Three panel groups were made interactively and cannot be rebuilt from a script; the figure scripts crop them from the images they were rendered into:

- Fig. 1(b–g): a raster image of the M1–M3 meshes and vorticity (its script was not kept).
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
