# Data availability

| Tier | What | Size | Where |
|---|---|---|---|
| 1 | Code, solver sources and patches, case inputs, two complete cases, analysis and figure scripts, tests (this repository) | ~17 MB (code zip) | GitHub; Zenodo [10.5281/zenodo.24803877](https://doi.org/10.5281/zenodo.24803877) |
| 2 | Figure inputs too large for tier 1 (`04_figures/LARGE_INPUT_DATA_MANIFEST.csv`, sha256 listed): post-processed fields, load/tip series, raster panels; the submitted figure files (`figures_as_submitted/`); every-step force and tip histories of the two complete cases (`full_cases_reference_results/`) | 248 MB zipped | Zenodo [10.5281/zenodo.24803988](https://doi.org/10.5281/zenodo.24803988); `./download_data.sh` fetches and checks it |
| 3 | Complete output of the two complete cases of `02_cases/full_cases/`: every written field time, force histories, logs; for the FSI case also the Kratos output, `case_results.pickle` and every restart point | ~15 GB | Zenodo [10.5281/zenodo.24803988](https://doi.org/10.5281/zenodo.24803988) |
| 4 | Full raw output of all other runs: OpenFOAM time folders, CoCoNuT `case_results.pickle`, restart files | several TB | on reasonable request from the corresponding author |

Every figure of the paper and the supplement is regenerated from tiers 1 + 2 (`./reproduce_figures.sh`), and every
simulation can be re-run from tier 1 alone (`02_cases/`). The tables' statistics come from the raw output (tier 3) through
the extraction scripts named in `FIGURES.md`; the values they produced are in the tier-2 files.

The figure files in `figures/` are kept out of the code zip (`.gitattributes`, `export-ignore`) to keep it small; they are
on GitHub and in the tier-2 record.

Not reproducible from scripts (made interactively), with what is provided instead:
* Fig. 1 (b–g): cropped from a raster composite whose script was not kept. The meshes are rebuilt by the case files.
* Fig. 3 (a–i): mean-flow panels rendered in Tecplot 360. Layouts for six cases are in `04_figures/src/publication/bubble_streams_final/tecplot_layouts/`.
* Fig. 4 (d–f): FELiCS leading modes rendered in Tecplot from the `vorticity_z.dat` exports.
