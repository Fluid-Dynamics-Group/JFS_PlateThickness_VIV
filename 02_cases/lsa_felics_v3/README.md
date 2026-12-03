# Global linear stability with FELiCS v3.0.0 (Sec. 5.4, Fig. 4 a–c LSA points)

`thickness_analysis/t<h>D/`: one case per thickness (Re = 150, D = U = 1). Each has `README.md`,
`solveBaseFlow.py` (steady Newton base flow), `bc.json`, `baseflow.json`,
`modal_analysis/modal.json` + `bc_modal.json` (shift-invert eigenproblem), and the resulting
`spectrum.csv`. Meshes are made with Gmsh by `thickness_analysis/tools/splitter_mesh.py`
(`tools/make_cases.py`); the `.msh`/`.fel`/`.h5` files are not included (rebuilt by the scripts).
`thickness_analysis/tools/run_continuation.py` runs the whole sweep in continuation order.
`mean_flow_thickness/`: the same eigenproblem about the time-averaged DNS flow (filled symbols in Fig. 4c).
Conda environment: `felics_conda_env_as_used.yml`.
