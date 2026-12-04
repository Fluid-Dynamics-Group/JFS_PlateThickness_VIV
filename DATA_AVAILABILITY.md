# Data availability

| Tier | What | Size | Where |
|---|---|---|---|
| 1 | Code, solver sources and patches, case inputs, analysis and figure scripts (this archive) | < 25 MB | GitHub + Zenodo DOI |
| 2 | Inputs of the figure builders too large for tier 1 (`04_figures/LARGE_INPUT_DATA_MANIFEST.csv`, sha256 listed): post-processed fields, load/tip series, raster panels | 234 MB | Zenodo (same record or a linked one) |
| 2b | Every-step force (and tip) histories of the two complete cases in `02_cases/full_cases/` (`full_cases_reference_results/`) | 5 MB | Zenodo, with tier 2 |
| 3 | Reduced simulation output: forces.dat and tip-displacement histories of every run, steady base flows of the LSA cases, FELiCS spectra and leading modes, interface histories subsampled in time | tens of GB | Zenodo / institutional repository |
| 4 | Full raw output: OpenFOAM time folders, CoCoNuT `case_results.pickle`, restart files | several TB | on request from the corresponding author |

Every number in the paper can be regenerated from tier 1 + 2 (figures) or tier 1 + 3
(statistics), and every simulation can be re-run from tier 1 alone.

Not reproducible from scripts (made interactively), with what is provided instead:
* Fig. 1 (b–g): cropped from a raster composite whose script was not kept. The meshes are rebuilt by the case files.
* Fig. 3 (a–i): mean-flow panels rendered in Tecplot 360. Layouts for six cases are in `04_figures/src/publication/bubble_streams_final/tecplot_layouts/`.
* Fig. 4 (d–f): FELiCS leading modes rendered in Tecplot from the `vorticity_z.dat` exports.
