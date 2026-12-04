# Figures as submitted

The figure files of the manuscript and its supplement, exactly as submitted to the
*Journal of Fluids and Structures*. Each one is rebuilt by the script listed (see `FIGURES.md`);
the check of the rebuilt files against these is in the main README.

| File | Figure | Built by (under `04_figures/src/publication/`) |
|---|---|---|
| `main/fig1_schematic_mesh_vorticity_tip.pdf` (used in the paper) and `.png` | Fig. 1 | `first_draft_figures_oct24/make_fig1_composite.py` (via `jfs_v2/make_fig1.py`) |
| `main/fig2_wake_grid_forces.png` | Fig. 2 | `first_draft_figures_oct24/jfs_v2/make_fig2.py` |
| `main/fig3_bubbles_circulation.png` | Fig. 3 | `first_draft_figures_oct24/jfs_v2/make_fig3.py` |
| `main/fig4_stability_pod.png` | Fig. 4 | `first_draft_figures_oct24/jfs_v2/make_fig4.py` |
| `main/fig5_stability_flex.png` | Fig. 5 | `first_draft_figures_oct24/jfs_v2/make_fig5.py` |
| `main/fig6_flexible_cases.png` | Fig. 6 | `first_draft_figures_oct24/jfs_v2/make_fig6.py` |
| `supplementary/validation_fsi2_turek.png` | Supplement: Turek–Hron FSI2 validation | `validation/fsi2/plot_validation.py` |
| `supplementary/fig_felics_onset_lsa_dmd.png` | Supplement: LSA/DMD validation | `validation/fsi2/make_felics_onset_lsa_dmd.py` |

This folder (21 MB) is left out of the downloadable code zip to keep it under 25 MB; it is in
the GitHub repository and in the Zenodo data deposit (`figures_as_submitted/`).
