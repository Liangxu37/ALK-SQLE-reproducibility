# Figure reproduction guide

Use the default prepared workspace, or append `--work /path/to/work` to each command. Input paths are relative to that workspace. Figure scripts link to the public source tree. The `analyse` commands run upstream computations separately. A figure that reads archived tables continues to use those tables unless explicitly stated.

[Download the full figure map as TSV](../figure_map.tsv).

## Figure 1

Clinical adverse events and hepatic lipid responses.

- **Source** · CROWN Table A1 (PMID 38819031); HuH7 Tables S1–S7 (PMID 36077379); GSE299455 mouse liver; LINCS HepG2 Level 5
- **Inputs** · `figures/F1/source_inputs/`; `figures/F1/data/`; `figures/F1/validation/CROWN5_A1_selected_rows.json`; `project/inputs/analysis_v8/hepatic/`
- **Analysis scripts** · [`run.py`](../clinical_functional_analysis/run.py); [`run_mouse_liver.R`](../transcriptome_analysis/run_mouse_liver.R); [`mouse_regulatory_analysis.R`](../transcriptome_analysis/mouse_regulatory_analysis.R); [`analyze_lincs_hepg2.R`](../transcriptome_analysis/analyze_lincs_hepg2.R); [`reanalyse_host_programs.R`](../transcriptome_analysis/reanalyse_host_programs.R); [`camera_ranked.R`](../transcriptome_analysis/camera_ranked.R)
- **Plotting scripts** · [`prepare_lipids.py`](../figures/Figure_1/prepare_lipids.py); [`verify_panel_sources.py`](../figures/Figure_1/verify_panel_sources.py); [`draw.R`](../figures/Figure_1/draw.R); [`isolate_pdf_labels.py`](../figures/Figure_1/isolate_pdf_labels.py)
- **Reproduction scope** · Published clinical and lipid summaries plus processed pathway matrices. The renderer verifies selected inputs and reads archived pathway results.
- **Output** · `plates/Figure_1.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse functional
python run.py analyse hepatic
python run.py figure F1
```

## Figure 2

Sterol pathway and cross-screen SQLE nomination.

- **Source** · Reactome R-HSA-191273; Emmer (PMID 33513160); Hamilton (PMID 37228746); HGNC; Human-GEM
- **Inputs** · `figures/F2/inputs/`; `figures/F2/data/`; `figures/F2/pathway/tables/`; `functional_clinical/inputs/`
- **Analysis scripts** · [`run.py`](../clinical_functional_analysis/run.py); [`run_mouse_liver.R`](../transcriptome_analysis/run_mouse_liver.R); [`mouse_regulatory_analysis.R`](../transcriptome_analysis/mouse_regulatory_analysis.R); [`analyze_lincs_hepg2.R`](../transcriptome_analysis/analyze_lincs_hepg2.R); [`reanalyse_host_programs.R`](../transcriptome_analysis/reanalyse_host_programs.R); [`camera_ranked.R`](../transcriptome_analysis/camera_ranked.R); [`build_functional_ledger.py`](../clinical_functional_analysis/build_functional_ledger.py); [`integrate_full_candidates.py`](../clinical_functional_analysis/integrate_full_candidates.py)
- **Plotting scripts** · [`make_inputs.py`](../figures/Figure_2/make_inputs.py); [`screen_layers.R`](../figures/Figure_2/screen_layers.R); [`render_figure3.py`](../figures/shared/render_sterol_network.py); [`compose.py`](../figures/Figure_2/compose.py)
- **Reproduction scope** · Workbook and processed gene effects for analysis; archived pathway geometry and effect tables for rendering.
- **Output** · `plates/Figure_2.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse functional
python run.py analyse hepatic
python run.py analyse ledger
python run.py analyse target
python run.py figure F2
```

## Figure 3

LDL uptake after SQLE loss across LDLR backgrounds.

- **Source** · Emmer supplementary Tables S10 and S14 (PMID 33513160)
- **Inputs** · `figures/F3/inputs/`; `figures/F3/data/sterol_members.csv`; `figures/F3/oldF5/`
- **Analysis scripts** · [`run.py`](../clinical_functional_analysis/run.py)
- **Plotting scripts** · [`prepare.py`](../figures/Figure_3/prepare.py); [`draw.R`](../figures/Figure_3/draw.R)
- **Reproduction scope** · Published screen workbooks and archived guide-level reference tables; the figure command recomputes matched rows.
- **Output** · `plates/Figure_3.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse functional
python run.py figure F3
```

## Figure 4

Spatial protein–lipid associations in human liver.

- **Source** · Tian et al. dualSIMS (doi:10.1016/j.devcel.2024.01.025)
- **Inputs** · `project/inputs/analysis_v8/spatial/dual_sims/`; `figures/F4/data/`
- **Analysis scripts** · [`decode_dualsims.py`](../spatial_analysis/decode_dualsims.py); [`analyze_dualsims.py`](../spatial_analysis/analyze_dualsims.py)
- **Plotting scripts** · [`draw.R`](../figures/shared/spatial/draw.R); [`set_page_box.py`](../figures/shared/spatial/set_page_box.py)
- **Reproduction scope** · Processed Zarr intensities for analysis; archived spatial associations, blocks and coordinates for drawing.
- **Output** · `plates/Figure_4.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse dualsims
python run.py figure F4
```

## Figure 5

Spatial cholesterol transport and macrophage programs.

- **Source** · Guilliams et al. (doi:10.1016/j.cell.2021.12.018); GSM5764424–GSM5764428
- **Inputs** · `project/inputs/analysis_v8/spatial/visium/`; `figures/F5/data/`
- **Analysis scripts** · [`analyze_visium.py`](../spatial_analysis/analyze_visium.py)
- **Plotting scripts** · [`draw.R`](../figures/shared/spatial/draw.R); [`set_page_box.py`](../figures/shared/spatial/set_page_box.py)
- **Reproduction scope** · Processed spatial counts and positions for analysis; frozen donor/section tables and spot scores for drawing.
- **Output** · `plates/Figure_5.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse visium
python run.py figure F5
```

## Figure 6

Docking and consensus rescoring at human SQLE.

- **Source** · DrugCentral parent records; RCSB PDB 6C6P and 6C6N; archived screening poses and scores
- **Inputs** · `drug_md/inputs/screen/`; `figures/F6/data/`
- **Analysis scripts** · [`recalculate.py`](../structural_analysis/recalculate.py)
- **Plotting scripts** · [`render.R`](../figures/shared/sqle/render.R); [`established_panels.R`](../figures/shared/sqle/established_panels.R)
- **Reproduction scope** · Archived poses and scores are the default calculation inputs. Separate engines can rescore existing poses.
- **Output** · `plates/Figure_6.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse drug
python run.py figure F6
```

## Figure 7

Trajectory contacts, occupancy and endpoint energies.

- **Source** · Archived belumosudil and terbinafine trajectory coordinates and Amber samples; RCSB PDB 6C6P
- **Inputs** · `drug_md/inputs/trajectories/`; `drug_md/inputs/amber/`; `figures/F7/data/`
- **Analysis scripts** · [`recalculate.py`](../structural_analysis/recalculate.py)
- **Plotting scripts** · [`render.R`](../figures/shared/sqle/render.R); [`established_panels.R`](../figures/shared/sqle/established_panels.R)
- **Reproduction scope** · Archived trajectory coordinates and energies are the default inputs. Full original DCDs are not included.
- **Output** · `plates/Figure_7.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse drug
python run.py figure F7
```

## Figure S1

Study design and example spatial and structural inputs.

- **Source** · Observed dualSIMS and Visium coordinates, SQLE pocket data, and attributed illustrations
- **Inputs** · `figures/S1/inputs/`; `figures/S1/assets/`; `figures/S1/Artwork_sources.tsv`
- **Analysis scripts** · No separate analysis step.
- **Plotting scripts** · [`workflow.py`](../figures/Figure_S1/workflow.py); [`vector_primitives.py`](../figures/Figure_S1/vector_primitives.py); [`render_svg.py`](../figures/Figure_S1/render_svg.py)
- **Reproduction scope** · Assembles editable artwork from archived inputs; illustration attribution is provided.
- **Output** · `plates/Figure_S1.pdf`

```sh
python run.py figure S1
```

## Figure S2

Mouse sequencing and HepG2 perturbation coverage.

- **Source** · GSE299455; LINCS HepG2 Level 5
- **Inputs** · `figures/S2/final_plot_object.rds`; `figures/S2/S2/`; `project/inputs/analysis_v8/hepatic/`
- **Analysis scripts** · [`run_mouse_liver.R`](../transcriptome_analysis/run_mouse_liver.R); [`mouse_regulatory_analysis.R`](../transcriptome_analysis/mouse_regulatory_analysis.R); [`analyze_lincs_hepg2.R`](../transcriptome_analysis/analyze_lincs_hepg2.R); [`reanalyse_host_programs.R`](../transcriptome_analysis/reanalyse_host_programs.R); [`camera_ranked.R`](../transcriptome_analysis/camera_ranked.R)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S2/redraw.R)
- **Reproduction scope** · The figure command redraws the archived R plot object. The analysis command separately recomputes hepatic results.
- **Output** · `plates/Figure_S2.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse hepatic
python run.py figure S2
```

## Figure S3

Exposure duration and model-specific pathway responses.

- **Source** · GSE299455; LINCS; E-MTAB-11342; GSE188406
- **Inputs** · `figures/S3/sources/S3ab.pdf`; `figures/S3/sources/SQLE_exposure.pdf`; `figures/S3/data/`; `project/inputs/analysis_v4/`
- **Analysis scripts** · [`run_mouse_liver.R`](../transcriptome_analysis/run_mouse_liver.R); [`mouse_regulatory_analysis.R`](../transcriptome_analysis/mouse_regulatory_analysis.R); [`analyze_lincs_hepg2.R`](../transcriptome_analysis/analyze_lincs_hepg2.R); [`reanalyse_host_programs.R`](../transcriptome_analysis/reanalyse_host_programs.R); [`camera_ranked.R`](../transcriptome_analysis/camera_ranked.R); [`tumor.R`](../transcriptome_analysis/tumor.R)
- **Plotting scripts** · [`assemble_s3.py`](../figures/Figure_S3/assemble_s3.py)
- **Reproduction scope** · The figure command assembles two archived vector layers. The analysis commands recalculate underlying results separately.
- **Output** · `plates/Figure_S3.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse hepatic
python run.py analyse tumor
python run.py figure S3
```

## Figure S4

Sterol reaction capacity.

- **Source** · Human-GEM and hepatic/tumor expression models
- **Inputs** · `figures/S4/tables/`; `figures/S4/chemistry/`; `project/work/20261114_机制深化审查/01_drug_metabolism/`
- **Analysis scripts** · [`analyze_reactions.py`](../metabolism_analysis/analyze_reactions.py); [`refine_reporter_tail.py`](../metabolism_analysis/refine_reporter_tail.py); [`check_mc_precision.py`](../metabolism_analysis/check_mc_precision.py)
- **Plotting scripts** · [`render_figure3.py`](../figures/shared/render_sterol_network.py)
- **Reproduction scope** · Expression-based estimates of reaction capacity from processed inputs; archived estimates and network geometry for rendering.
- **Output** · `plates/Figure_S4.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse metabolism
python run.py figure S4
```

## Figure S5

Human-GEM metabolite neighborhoods.

- **Source** · Human-GEM neighborhoods and primary drug comparisons
- **Inputs** · `figures/S5/S16/`; `project/work/20261114_机制深化审查/01_drug_metabolism/`
- **Analysis scripts** · [`analyze_reactions.py`](../metabolism_analysis/analyze_reactions.py); [`refine_reporter_tail.py`](../metabolism_analysis/refine_reporter_tail.py); [`check_mc_precision.py`](../metabolism_analysis/check_mc_precision.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S5/redraw.R)
- **Reproduction scope** · Processed gene effects for reporter tests; archived reporter distributions for drawing.
- **Output** · `plates/Figure_S5.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse metabolism
python run.py figure S5
```

## Figure S6

Cross-study knockout screening and human genetics.

- **Source** · Emmer and Hamilton workbooks; archived pLOF, VEST4 and human LDL association results
- **Inputs** · `figures/S6/S3/`; `functional_clinical/inputs/`; `project/results/analysis_v8/functional/`
- **Analysis scripts** · [`run.py`](../clinical_functional_analysis/run.py); [`build_functional_ledger.py`](../clinical_functional_analysis/build_functional_ledger.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S6/redraw.R)
- **Reproduction scope** · Default rendering uses archived assay and human-genetics tables; functional reanalysis covers the bundled screen workbooks.
- **Output** · `plates/Figure_S6.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse functional
python run.py analyse ledger
python run.py figure S6
```

## Figure S7

Multiscreen LDL uptake heat map.

- **Source** · Published LDL uptake screen summaries and archived matched data
- **Inputs** · `figures/S7/data/`
- **Analysis scripts** · [`run.py`](../clinical_functional_analysis/run.py); [`build_functional_ledger.py`](../clinical_functional_analysis/build_functional_ledger.py)
- **Plotting scripts** · [`draw.R`](../figures/Figure_S7/draw.R); [`drawing_helpers.R`](../figures/shared/drawing_helpers.R)
- **Reproduction scope** · Frozen 200-gene by 20-assay data, clustering inputs and displayed order; analysis commands cover upstream evidence.
- **Output** · `plates/Figure_S7.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse functional
python run.py analyse ledger
python run.py figure S7
```

## Figure S8

Spatial associations for named metabolites.

- **Source** · Tian et al. dualSIMS
- **Inputs** · `figures/S8/data/`; `project/inputs/analysis_v8/spatial/dual_sims/`
- **Analysis scripts** · [`decode_dualsims.py`](../spatial_analysis/decode_dualsims.py); [`analyze_dualsims.py`](../spatial_analysis/analyze_dualsims.py)
- **Plotting scripts** · [`draw.R`](../figures/Figure_S8/draw.R); [`drawing_helpers.R`](../figures/shared/drawing_helpers.R)
- **Reproduction scope** · Recompute association family from processed Zarr; render archived named-metabolite tables.
- **Output** · `plates/Figure_S8.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse dualsims
python run.py figure S8
```

## Figure S9

Spatial associations for unassigned ions.

- **Source** · Tian et al. dualSIMS
- **Inputs** · `figures/S9/S5/`; `figures/S9/S5-S6_shared/`; `project/inputs/analysis_v8/spatial/dual_sims/`
- **Analysis scripts** · [`decode_dualsims.py`](../spatial_analysis/decode_dualsims.py); [`analyze_dualsims.py`](../spatial_analysis/analyze_dualsims.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S9/redraw.R)
- **Reproduction scope** · Recompute association family from processed Zarr; render archived ion tables and m/z keys.
- **Output** · `plates/Figure_S9.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse dualsims
python run.py figure S9
```

## Figure S10

Section-level lipid and macrophage spatial programs.

- **Source** · Guilliams et al.; GSM5764424–GSM5764428
- **Inputs** · `figures/S10/S4/`; `project/inputs/analysis_v8/spatial/visium/`
- **Analysis scripts** · [`analyze_visium.py`](../spatial_analysis/analyze_visium.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S10/redraw.R)
- **Reproduction scope** · Recompute from processed Visium counts/coordinates; render archived section tests and spot summaries.
- **Output** · `plates/Figure_S10.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse visium
python run.py figure S10
```

## Figure S11

Docking calibration and score sensitivity.

- **Source** · RCSB PDB 6C6P and 6C6N; archived redocking and validation poses
- **Inputs** · `figures/S11/S14/`; `drug_md/inputs/screen/`
- **Analysis scripts** · [`recalculate.py`](../structural_analysis/recalculate.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S11/redraw.R)
- **Reproduction scope** · Recompute score summaries from archived inputs; render calibration/control and score-sensitivity tables.
- **Output** · `plates/Figure_S11.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse drug
python run.py figure S11
```

## Figure S12

SQLE pocket trajectory summaries.

- **Source** · Archived human SQLE trajectories, geometry and contacts
- **Inputs** · `figures/S12/S15/`; `drug_md/inputs/trajectories/`
- **Analysis scripts** · [`recalculate.py`](../structural_analysis/recalculate.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S12/redraw.R)
- **Reproduction scope** · Recompute contacts from archived coordinates; draw stored interval and replicate summaries.
- **Output** · `plates/Figure_S12.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse drug
python run.py figure S12
```

## Figure S13

Donor lipid programs 1–31.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/inputs/analysis_v8/immune/`; `project/results/analysis_v8/immune/`; `supp_immune/data/Figure7/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Recompute from processed counts and labels; render archived donor summaries with the shared immune renderer.
- **Output** · `plates/Figure_S13.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S13
```

## Figure S14

Donor lipid programs 32–62.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/inputs/analysis_v8/immune/`; `project/results/analysis_v8/immune/`; `supp_immune/data/Figure7/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Same archived input family as S13; render program block 32–62.
- **Output** · `plates/Figure_S14.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S14
```

## Figure S15

Donor lipid programs 63–92.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/inputs/analysis_v8/immune/`; `project/results/analysis_v8/immune/`; `supp_immune/data/Figure7/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Same archived input family as S13; render program block 63–92.
- **Output** · `plates/Figure_S15.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S15
```

## Figure S16

ALK and lineage contrasts for programs 1–31.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/results/analysis_v8/immune/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Patient-level tests, pseudobulk and within-patient comparisons; render stored display matrices and scores.
- **Output** · `plates/Figure_S16.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S16
```

## Figure S17

ALK and lineage contrasts for programs 32–62.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/results/analysis_v8/immune/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Same archived input family as S16; render program block 32–62.
- **Output** · `plates/Figure_S17.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S17
```

## Figure S18

ALK and lineage contrasts for programs 63–92.

- **Source** · GSE274934, processed counts and donor/cell assignments
- **Inputs** · `project/results/analysis_v8/immune/`; `supp_immune/data/S6/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Same archived input family as S16; render program block 63–92.
- **Output** · `plates/Figure_S18.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S18
```

## Figure S19

Macrophage metabolic states and immune functions.

- **Source** · GSE274934, processed macrophage counts and labels
- **Inputs** · `project/results/analysis_v8/immune/`; `figures/S19/S17/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py); [`analyze_states.py`](../singlecell_analysis/analyze_states.py); [`nonlipid_function_projection.py`](../singlecell_analysis/nonlipid_function_projection.py); [`validate_LoDo_projection.py`](../singlecell_analysis/validate_LoDo_projection.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S19/redraw.R)
- **Reproduction scope** · Recompute NMF and donor sensitivity from processed counts; draw archived state and loading summaries.
- **Output** · `plates/Figure_S19.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py analyse states
python run.py figure S19
```

## Figure S20

CD8 T-cell receptor coverage and clonotypes.

- **Source** · GSE274934, processed count matrices and paired receptor contigs
- **Inputs** · `project/results/analysis_v8/immune/`; `supp_immune/data/S7/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render.R`](../figures/immune_supplement/render.R); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Recompute repertoire summaries; render archived coverage, clone composition and rarefaction tables.
- **Output** · `plates/Figure_S20.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S20
```

## Figure S21

Immune-cell composition and CD8 clonal expansion.

- **Source** · GSE274934, processed counts and paired receptor records, fixed embeddings
- **Inputs** · `supp_immune/data/S21/`; `supp_immune/layout.json`; `project/results/analysis_v8/immune/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py)
- **Plotting scripts** · [`render_S21.R`](../figures/immune_supplement/render_S21.R); [`compose_S21.py`](../figures/immune_supplement/compose_S21.py); [`finish_plates.py`](../figures/immune_supplement/finish_plates.py)
- **Reproduction scope** · Draw archived embeddings and donor summaries and assemble the vector plate.
- **Output** · `plates/Figure_S21.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py figure S21
```

## Figure S22

Ligand–receptor recurrence and cholesterol program priors.

- **Source** · GSE274934, precomputed LIANA scores and archived NicheNet prior
- **Inputs** · `project/work/20261114_机制深化审查/03_cell_communication/`; `figures/S22/S18/`
- **Analysis scripts** · [`score_programs_and_tcr.py`](../singlecell_analysis/score_programs_and_tcr.py); [`analyze_patient_immune.py`](../singlecell_analysis/analyze_patient_immune.py); [`pseudobulk_immune.R`](../singlecell_analysis/pseudobulk_immune.R); [`repertoire_coverage_analysis.py`](../singlecell_analysis/repertoire_coverage_analysis.py); [`within_patient_localization.py`](../singlecell_analysis/within_patient_localization.py); [`integrate_lipid_communication.py`](../singlecell_analysis/integrate_lipid_communication.py)
- **Plotting scripts** · [`redraw.R`](../figures/Figure_S22/redraw.R)
- **Reproduction scope** · Recompute recurrence and activity tests from archived LIANA scores and priors; optional LIANA refit from processed counts.
- **Output** · `plates/Figure_S22.pdf`

```sh
# Upstream computations, run separately where needed.
python run.py analyse immune
python run.py analyse communication
python run.py figure S22
```
