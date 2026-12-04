# Figure → code → data

All builders are in `04_figures/src/publication/first_draft_figures_oct24/jfs_v2/` and share
`jfs_style.py` (190 mm canvas, STIX 8 pt, stable band h/D = 0.23–0.74). Paths below are
relative to `04_figures/src/`. Files marked **(L)** are large inputs listed in
`04_figures/LARGE_INPUT_DATA_MANIFEST.csv` (Zenodo deposit). The others are in this archive.

| Fig. | Builder | Data read | Produced upstream by |
|---|---|---|---|
| 1 (whole figure) | `make_fig1.py`, which runs `first_draft_figures_oct24/make_fig1_composite.py` (output `first_draft_figures_oct24/fig1_schematic_mesh_vorticity_tip.pdf`, 13.22 × 5.40 in, as in the paper) | the panels below | — |
| 1 (a) schematic | `make_fig1_composite.py` | `first_draft_figures_oct24/schematic_fig1_slip.png` | `first_draft_figures_oct24/make_schematic_fig1.py` |
| 1 (b–g) M1–M3 meshes and ω_z | `make_fig1_composite.py` | `publication/figures/mesh_vorticity_tip_L1L2L3_re152_fig2.png` **(L)** (cropped raster panels) | no script survives for this composite. Meshes: `02_cases/fsi_coconut_of11_kratos104/turek/revised_reynolds/mesh_convergence_0.2D_rampU` |
| 1 (h, i) tip history and mesh deviation | `make_fig1_composite.py` → `make_hi_panels.py` | `first_draft_figures_oct24/data/L{1,2,3}.npz` **(L)** | `first_draft_figures_oct24/make_hi_panels.py` (from the three CoCoNuT pickles) |
| 2 (a–i) ω_z, rigid plates | `make_fig2.py` | `first_draft_figures_oct24/fields/rigid_*.npz` **(L)** | `first_draft_figures_oct24/fields/extract_rigid.py` (fluidfoam, OpenFOAM v2406 cases of `02_cases/rigid_pimpleFoam_v2406`) |
| 2 force panels / St | `make_fig2.py` | `publication/results_section/plot_force_coefficient_comparison.py` (data table) | `publication/rms_final/compute_rms.py` (forces.dat of the rigid runs) |
| 3 (a–i) mean streamlines | `make_fig3.py` → `make_fig3_bubbles.py` | `publication/stable_point_final.jpg` **(L)**, `fig3_src/thin_panel_nolabels.png`, `data/circ_field_0p1D.npz` **(L)** | panels rendered in **Tecplot 360** (`publication/bubble_streams_final/tecplot_layouts/*.lay`); critical points `fields/critical_points.py`; C_front/C_rear loops `extract_circ_field_0p1D.py` |
| 3 (j) S, R_u | `make_fig3.py` | `fig3_src/crit_Ru.py`, `bubble_streams_final/critical_points/geom.json` | `fields/critical_points.py`, `publication/extract_reattachment.py` |
| 3 (k) Γ_front, Γ_rear | `make_fig3.py` | `fig3_src/circ_front_rear.py` (table) | `fields/circulation.py` |
| 3 (l) C_p on plate | `make_fig3.py` | `publication/cp_data_slip.npz`, `reattachment_slip.npz` | `publication/extract_cp.py`, `publication/extract_reattachment.py` |
| 4 (a–c) LSA / DMD / DNS | `make_fig4.py` → `make_fig4_stability_pod.py` | `FELiCS_workDir/thickness_analysis/{leading_modes_lambda,LSA_vs_DMD_comparison}.csv`, `.../dmd_uniform_windows/*.csv`, `DMD_full_D/`, `DMD_cylinder/`, `FELiCS_workDir/mean_flow_thickness/*/output_dir/spectrum.csv`, `publication/validation/fsi2/*.csv` | FELiCS (`02_cases/lsa_felics_v3`), stabilityFoam + DMD (`03_stability_POD_PCA/DMD/dmd_all_cases.py`, `.../tools/dmd_uniform_windows.py`, `dmd_07D_window_scan.py`) |
| 4 (d–f) leading LSA mode ω_z | `make_fig4.py` | `FELiCS_workDir/thickness_analysis/{thin,t0.3D,t0.775D}/vorticityz/vorticity_real_range.jpeg` | FELiCS eigenmode → `02_cases/lsa_felics_v3/thickness_analysis/tools/export_leading_mode_vorticity_fields.py` → **Tecplot** render |
| 5 (a) stability map L/D = 3.5 and 5 | `make_fig5.py` | `hdd_ubuntu_system/pronghorn_boundary/make_stability_map_onoff.py` (C_L,rms table), `pronghorn_boundary_LD_build/map/make_stability_map_LD5_as_of_20261118.py` (the L/D = 5 runs available when the paper's figure was made), `hdd_ubuntu_system/pronghorn_boundary_LD/cluster_results/*/stability.txt` | cluster runs from `02_cases/.../stability_map_generators/{LD3p5,LD5}`; classification `pronghorn_boundary/tools/check_case.py` |
| 5 (b) Y_tip, F vs U_p* | `make_fig5.py` | `publication/flexible_final/make_summary_figure.py`, `flexible_final/series/c*_*.npz` **(L)** | `03_stability_POD_PCA/PCA_structure/flexible_final_extraction/extract_flexible.py` (CoCoNuT pickles) |
| 5 (c, d) C_D,rms, C_L,rms | `make_fig5.py` | `first_draft_figures_oct24/fig5_src/data/boundary_loads.csv`, `pronghorn_boundary/regime_table/regime_table.csv` | `fig5_src/boundary_loads.py` (cluster forces.dat), `regime_table/regime_table.py` |
| 6 plate shapes + POD modes | `make_fig6.py` | `flexible_final/shapes/*.npz`, `make_shape_figure.py`, `make_pod_modes_figure.py`, `mode_content.py` | `flexible_final_extraction/extract_shapes.py` |
| 6 Y/D(t), f | `make_fig6.py` | `flexible_final/histories/*.npz` | `flexible_final_extraction/extract_histories.py` |
| 6 ω_z | `make_fig6.py` | `flexible_final/vort/*.npz` **(L)**, `make_vorticity_figure.py` | `flexible_final_extraction/export_vorticity.py` (OpenFOAM 11 `foamPostProcess -func vorticity`) |
| Table 2 | — | — | `flexible_final_extraction/make_flex_E_table.py` |
| Table 4 | — | — | `flexible_final_extraction/make_pod_energy_table.py`, `make_mode_content_table.py` |
| Supplement, Turek–Hron FSI2 validation (`validation_fsi2_turek.png`) | `publication/validation/fsi2/plot_validation.py` | `validation/fsi2/fsi2_run.npz`, `validation/reference_data/ref_fsi2.point` | `validation/fsi2/extract_fsi2_run.py` (CoCoNuT pickle of the FSI2 run) |
| Supplement, LSA/DMD validation (`fig_felics_onset_lsa_dmd.png`) | `publication/validation/fsi2/make_felics_onset_lsa_dmd.py` | `validation/fsi2/*.csv`, `FELiCS_workDir/thickness_analysis/cylinder_Re*/modal_analysis/output_dir/spectrum.csv` | FELiCS (`02_cases/lsa_felics_v3`), DMD (`03_stability_POD_PCA/DMD`) |

The extraction scripts need the raw simulation output (OpenFOAM time folders, CoCoNuT
`case_results.pickle`). That output is not in this archive (`DATA_AVAILABILITY.md`).

## Scripts that are not used for the paper

* `jfs_v2/make_fig1_restyled_20261108_not_in_paper.py`: a later 7.5 in restyle of Fig. 1.
* `jfs_v2/make_fig5_with_LD5_batch6_not_in_paper.py`: Fig. 5 with five more L/D = 5 runs that
  finished after the paper's figure was made: (h/D, U_p*) = (0.20, 30), (0.35, 40), (0.45, 40),
  (0.50, 40), (0.60, 30).
