# Installation

Tested on Ubuntu 22.04 (workstation) and Ubuntu 24.04 (container). Versions: `SOFTWARE.md`.

## 0. System packages (install these first)

```bash
sudo apt-get update
sudo apt-get install -y build-essential flex bison zlib1g-dev cmake git wget curl \
    ca-certificates gnupg software-properties-common \
    libopenmpi-dev openmpi-bin \
    libreadline-dev libncurses-dev libgmp-dev libmpfr-dev libboost-system-dev \
    libboost-thread-dev libscotch-dev libptscotch-dev libfftw3-dev \
    python3 python3-dev python3-pip python3-venv \
    libgl1 libglu1-mesa libxrender1 libxcursor1 libxft2 libxinerama1   # gmsh / paraview GUIs
```

`flex`, `bison`, `zlib1g-dev` and a C++ compiler are what `wmake` needs to compile
`coconut_foamRun` and `stabilityFoam`. The OpenFOAM apt packages bring their own OpenMPI.

## 1. OpenFOAM v2406 (ESI): rigid plates, base flows, stabilityFoam

```bash
curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo apt-get install -y openfoam2406-default
source /usr/lib/openfoam/openfoam2406/etc/bashrc
```

Compile stabilityFoam:
```bash
cd 01_solvers/stabilityFoam && wmake        # -> $FOAM_USER_APPBIN/stabilityFoam
```

## 2. OpenFOAM 11 (Foundation): FSI fluid solver

```bash
sudo sh -c "wget -O - https://dl.openfoam.org/gpg.key > /etc/apt/trusted.gpg.d/openfoam.asc"
sudo add-apt-repository http://dl.openfoam.org/ubuntu
sudo apt-get update && sudo apt-get install -y openfoam11
```

v2406 and 11 can be installed side by side. **Source only one per shell.** v2406 cannot
reconstruct the CoCoNuT FSI cases (missing `boundaryProcAddressing`), so post-process them with 11.

## 3. Kratos 10.4 + CoCoNuT (Python >= 3.11)

```bash
python3 -m venv ~/coconut_env && source ~/coconut_env/bin/activate
pip install -r requirements_coconut.txt          # numpy scipy pandas matplotlib + Kratos 10.4.0
export PYTHONPATH=$PWD/01_solvers:$PYTHONPATH    # parent folder of the `coconut` package
# COCONUT_MACHINE defaults to 'container' (generic load commands); 'local' holds the authors' workstation paths.
# If OpenFOAM 11 is not in /opt/openfoam11: export FOAM11_BASHRC=<path>/etc/bashrc
python3 -c "import coconut, KratosMultiphysics.StructuralMechanicsApplication; print('ok')"
```

`coconut_foamRun` is compiled automatically by the CoCoNuT OpenFOAM wrapper on first use
(`wmake` with OpenFOAM 11 sourced). To build it by hand:
`source /opt/openfoam11/etc/bashrc && cd 01_solvers/coconut/coupling_components/solver_wrappers/openfoam/v11/coconut_foamRun && wmake`.

Local changes to CoCoNuT (full diff: `01_solvers/coconut_local_changes_vs_upstream_0282dd1.patch`):
* new Kratos 10.4 wrapper `kratos_structure/v104.py` (+ `run_kratos_structural_v104.py`). Upstream only has v94, and its version parser reads "10.4" as "1.";
* `ibqn.py`: `scipy.sparse.linalg.gmres(tol=...)` changed to `rtol=...` (SciPy >= 1.14);
* OpenFOAM wrapper: `&>` replaced by `> ... 2>&1` (`/bin/sh` = dash);
* `solver_modules.py`: `local` (authors' workstation) and `container` (generic; also used in the HPC container)
  load commands for OpenFOAM 11 + Kratos 10.4. With `container`, `COCONUT_FOAM_USER_DIR=<dir>` puts the
  compiled `coconut_foamRun` in `<dir>/bin` instead of `~/OpenFOAM`.

### Alternative: the container used on the cluster

```bash
cd 01_solvers/container && sudo ./build_container.sh   # Ubuntu 24.04 + OpenFOAM 11 + Kratos 10.4
```

## 4. FELiCS v3.0.0 (global stability eigenvalues)

```bash
git clone https://gitlab.com/felics-group/FELiCS.git && cd FELiCS && git checkout 98340943
conda env create -f installation/felics_v3.0.0_env.yml -n felics   # dolfinx 0.9, complex PETSc/SLEPc, gmsh
conda activate felics && pip install -e installation/
```

The exact environment used is exported in `02_cases/lsa_felics_v3/felics_conda_env_as_used.yml`.
The run scripts in `02_cases/lsa_felics_v3` take the FELiCS location and Python from the environment:
`export FELICS_SRC=<FELiCS clone>/src FELICS_PY=$CONDA_PREFIX/bin/python`.

## 5. Python for the figures and analysis

```bash
conda env create -f environment.yml && conda activate jfs-figures   # pinned: figures rebuild identical
# or, any Python >= 3.10:  pip install -r requirements_figures.txt  (figures visually identical)
```

`fluidfoam` (in `requirements_figures.txt`) is needed only by the extraction scripts that read raw OpenFOAM output.

Optional, for a few rendering helpers only: Tecplot 360 (`pytecplot`) and ParaView (`pvpython`).

## 6. Check the installation

```bash
tests/run_all.sh     # ~5 min on 8 cores; FOAM2406_BASHRC, FOAM11_BASHRC, KRATOS_ENV override the default locations
```

Each test whose software is not found is reported as SKIPPED with the reason. See `tests/README.md`.

## Compute cost (for planning)

| Run | Resources | Wall time |
|---|---|---|
| Rigid plate, 120 s, 98 k cells | 24–25 MPI ranks | ~1–2 days |
| Flexible FSI, 20 s at dt = 1e-4 s (200 000 steps) | 6 fluid ranks + 1 Kratos | ~4.4 days |
| stabilityFoam LSA, 20 s | 8 ranks | ~1 day |
| FELiCS eigenproblem per thickness | 1 node | minutes–1 h |
