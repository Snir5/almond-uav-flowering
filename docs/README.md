# Method documentation

One page per pipeline stage: what is done, why, the parameter values as they are in the code, the script, inputs and
outputs, and how it was validated. Reviewer questions with answers: [REVIEWER_FAQ.md](REVIEWER_FAQ.md).

1. [Data acquisition, field references and climate](01_data_acquisition_and_climate.md)
2. [Individual-tree segmentation](02_segmentation.md)
3. [Mosaics, registration and persistent tree identity](03_registration_and_tree_identity.md)
4. [Tree-level bloom phenotyping](04_bloom_phenotyping.md)
5. [Integration and statistics](05_statistics.md)
6. [Sensitivity: EBI epsilon, bright-tail cut-off, Moran weights](06_sensitivity.md)

Figures in `figures/` are drawn by `make_doc_figures.py` (from `data/`, plus `OUTPUT_ROOT/stats/` when present) and
by `src/figures/doc_placement_crops.py` (needs the mosaics); the others are reduced copies of the paper figures drawn by
the scripts in `src/figures/`.

## Coverage of every method step

Script: code in this repository that performs or reproduces the step. Visual: a figure on the stage page.
"needs raw" means the script runs only with the data available on request.

| Step (paper section) | Script | Visual | Page | Gap |
|---|---|---|---|---|
| Flights, sensors (2.2, Table 1) | n/a | n/a | 01 | |
| Climate indicators (2.7, Table 4, S7) | `climate_phenology/climate_feature_extractor.py` (needs raw) | climate_seasonal | 01 | |
| Chilling models, t50 (3.5) | `climate_phenology/chill_models_and_t50.py` (needs raw) | paper_fig9 | 01, 05 | |
| Gray World, adaptive gamma, CLAHE (2.4.1) | `segmentation/data.py` | example_preprocessing, preprocessing_diagnostic | 02 | |
| Annotation and split (2.4.2, Table 2) | split list in `data/annotation_splits/` | n/a | 02 | split by image, not by flight |
| Model, loss, training (2.4.3) | `segmentation/model.py`, `train.py`, notebook | figS3_training_curves | 02 | Tables S1, S2 search is not an ablation |
| Probabilistic inference steps (2.4.3) | `segmentation/data.py`, `evaluation/inference_determinism.py` | inference_repeatability | 02 | repeatability numbers not in the paper |
| Watershed separation (2.4.4) | `segmentation/postprocess.py` | figS1_watershed_steps, example_instances | 02 | |
| Test-set evaluation, stratified recall (2.4.5, 3.1) | `evaluation/test_set_evaluation.py` (needs test images) | figS4_recall_strata | 02 | |
| Sensitivity sweeps (3.1, Table 6) | `evaluation/test_set_evaluation.py` | segmentation_sensitivity | 02 | |
| Preprocessing effect (3.1) | `evaluation/preprocessing_diagnostic.py` | preprocessing_diagnostic | 02 | |
| Timing (3.2) | `evaluation/timing_benchmark.py` | timing | 02 | |
| 2021 geolocation (Table 1) | none | n/a | 03 | script that wrote positions to EXIF not retained |
| Three-phase registration (2.5.2) | `registration/step1`, `step2` (ArcGIS Pro) | figS2_workflow | 03 | 15 m tier in code, not in text |
| GCP filters (2.5.3, Table S4) | `registration/step3a_gcp_quality_filter.py`, `registration_qc_tableS8.py` | registration_qc | 03 | no 2021 GCP metadata, no 2023 log, extent criterion not reconstructable |
| Thinning and mosaics (2.5.3) | `registration/step3`, `step4` (ArcGIS Pro) | n/a | 03 | |
| Tree-zone raster (2.5.4) | `tree_zones/tree_separation_grid_arcgis.py` (ArcGIS Pro) | paper_fig6_zones_by_cultivar | 03 | |
| Offset refinement (2.5.4, 3.2) | `tree_zones/estimate_season_offsets.py`, `estimate_2021_frame_shift.py` | placement_crops | 03 | not validated against field positions for 2022 to 2024 |
| RTK accuracy (2.5.5, 3.2) | `analysis/rtk_accuracy.py` (needs raw), `rtk_stats_from_distances.py` | rtk_distances | 03 | 2021 layer only |
| Cultivar assignment (2.6.3) | `tree_zones/assign_cultivar.py` (needs raw) | paper_fig6_zones_by_cultivar | 04 | |
| EBI and NGRDI (2.6.1) | `ebi/apply_fixed_zones_yearly.py` (needs mosaics) | paper_fig7, sensitivity_eps_cutoff_moran | 04, 06 | eps sensitivity not in the paper |
| Radiometric matching, normalization (2.6.2, S5, S6) | `ebi/apply_fixed_zones_yearly.py`, `ebi/tableS5_S6_pixels.py` | radiometric_matching, normalization_sensitivity | 04 | reason (largest tonal spread, Table S6) not yet in the paper text |
| Reference-year stability (4.6) | `analysis/reference_year_stability.py` | reference_year_stability | 04 | |
| 2021 tree survey (2.3.1, Fig. S5) | `figures/figS5_survey_2021.py` (needs raw) | figS5_survey_2021 | 04 | |
| Growers' survey (2.3.2, 3.5) | `climate_phenology/growers_survey_vs_ebi.py` (needs raw) | growers_survey_flight_timing | 04 | |
| One-way ANOVA, split-plot, paired t (2.8.1, 3.3) | `analysis/paper_stats.py` | variance_partition, paper_fig7 | 05 | p-values anti-conservative (stated) |
| Bright tail > 0.65 (2.8.1) | `analysis/paper_stats.py` | sensitivity_eps_cutoff_moran | 05, 06 | cut-off sensitivity not in the paper |
| Spearman persistence (2.8.2) | `analysis/paper_stats.py` | interannual_persistence | 05 | |
| Moran raw and residual (2.8.3, Table 8) | `analysis/paper_stats.py` | moran, paper_fig8, sensitivity_eps_cutoff_moran | 05, 06 | weights sensitivity not in the paper |
| Climate associations (2.8.4, 3.5) | `analysis/paper_stats.py`, `chill_models_and_t50.py` | paper_fig9, climate_seasonal | 05 | n = 4 winters |
| Effect of the offset refinement | table in `data/offset_refinement_effect.csv` | placement_crops | 03 | produced by the earlier analysis pipeline, not by a script here |

Figures 1 and 4 of the paper are schematic drawings without a script. Figs 2, 3, 5 and S1 of the paper were drawn
earlier on other tiles and are kept as published; `figs2_3_5_image_examples.py` and `figS1_watershed_steps.py` draw the
same steps with the final model and settings. The regenerated panels are equivalent to the published ones, not identical.

The cultivar-season t50 table (date of 50% bloom, from the growers' phenology survey) is not distributed, because it
derives from third-party records; it is available on request. Panel (b) of Fig. 9 and every t50 number of the paper
(Section 3.5: r = +0.69 with GDD; the chilling-model correlations) need it.
