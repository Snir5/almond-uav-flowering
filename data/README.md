# Derived data

All files are derived products of the paper's workflow. Coordinates (`x_local`, `y_local`, metres) are in a local metric frame: UTM 36N translated to an undisclosed origin;
distances and directions are preserved, so every spatial statistic (Moran's I, nearest-neighbour joins, RTK distances)
is unchanged. The origin is needed only by the scripts that read the mosaics or field records and is available on request.
EBI values are the Enhanced Bloom Index (epsilon 256); "Norm" values are radiometrically matched to the 2024 season
and normalized to 0 to 1 against the 2024 reference (paper 2.6.2).

| File | Content | Produced by |
|---|---|---|
| `trees_plot_zones.csv` | One row per tree zone inside the Plot A boundary (1,376 zones; rows 39 to 76). `Tree_ID`, `Zone_Value` (id in the 2021 tree-zone raster), `x_local`, `y_local` (zone centroid in the true frame = native + (64.65, 42.10), local frame), `Row`, `cultivar` (UEF, 53, 54), and per season `EBI_Raw`, `EBI_Norm`, `EBI_Z`, `NGRDI_Raw`, `NGRDI_Norm`, `NGRDI_Z`. Empty = no detected canopy in that season (13 zones have none in any season, so 1,363 trees are analysed). | `src/ebi/apply_fixed_zones_yearly.py` (REFERENCE_YEAR=2024), `src/tree_zones/assign_cultivar.py` |
| `reference_year/allzones_EBI_Norm_ref<year>.csv` | `EBI_Norm` of all 1,498 zones of the 2021 reference layer with each season used as the matching and normalization reference (paper 4.6). | `apply_fixed_zones_yearly.py` with REFERENCE_YEAR = 2021 to 2024 |
| `reference_layer_zone_centroids_allzones.csv` | Centroids of all 1,498 zones of the 2021 reference tree-zone raster (true frame); the target of the RTK matching. | `src/tree_zones/zone_centroids_native.py` + (64.65, 42.10) |
| `rtk_match_distances.csv` | Distance (m) of every matched RTK tree to its tree zone, for the 8 m and 3 m search radii (no identifiers or coordinates). | `src/analysis/rtk_accuracy.py` |
| `zone_offsets.json` | Translation of the 2021 tree-zone raster into each season's mosaic: footprint-based (`legacy`) and refined by canopy cross-correlation (`refined`, used in the paper). | `src/tree_zones/estimate_season_offsets.py` |
| `radiometric_matching_tableS6.csv` | Table S6: gain k and band offsets of the radiometric matching to 2024, canopy pixel counts. | `src/ebi/tableS5_S6_pixels.py` |
| `within_season_tree_means.csv` | Within-season normalized EBI per zone (raw and matched pixels), for the within-season columns of Table S5. | `src/ebi/tableS5_S6_pixels.py` |
| `climate_seasonal.csv` | Seasonal station indicators (Table 4, Table S7): 1 November to the flight date (`Chill_Portions` ... `Frost_Hrs`), and the chilling models from 15 October to 28 February (`CP_15Oct_28Feb`, `Chill_Hours_15Oct_28Feb`, `Utah_CU_15Oct_28Feb`). | `src/climate_phenology/climate_feature_extractor.py`, `chill_models_and_t50.py` |
| `segmentation/test_set_evaluation.json` | Section 3.1, Tables 5 and 6, Fig. S4: metrics on the 18 test images (2,466 crowns), bootstrap CIs, IoU sweep, strata. | `src/evaluation/test_set_evaluation.py` |
| `segmentation/preprocessing_diagnostic.json` | Semantic Dice on the test images for each preprocessing step. | `src/evaluation/preprocessing_diagnostic.py` |
| `segmentation/inference_repeatability_summary.json` | Effect of the probabilistic inference steps (80 images x 5 runs). | `src/evaluation/inference_determinism.py` |
| `segmentation/training_history.csv` | Per-epoch loss, Dice and IoU of the final training run (Fig. S3). | training notebook |
| `timing/timing_results.csv`, `timing/timing_summary.json` | Processing-time benchmark (80 images, Apple M3, 24 GB). | `src/evaluation/timing_benchmark.py` |
| `registration_qc_tableS8.json` | Table S8: registration logs, GCP statistics and mosaic membership per season. | `src/registration/registration_qc_tableS8.py` |
| `annotation_splits/dataset_v8_splits.csv` | Image names of the annotated dataset v8 (349 train, 35 validation, 18 test) with annotation counts. | COCO exports |

## Effect of the offset refinement

- `offset_refinement_effect.csv`: every statistic of the paper recomputed with the footprint-based offsets and with the
  refined offsets (same tree zones, same pipeline), with a flag for values that changed.
- `offset_refinement_tree_agreement.csv`: per season, tree-level agreement of normalized EBI (2024 reference) between
  the two placements, over all zones of the reference layer that have canopy in both.

## Sensitivity analyses (docs/06_sensitivity.md, not reported in the paper)

- `sensitivity/eps_tree_ebi.csv`: normalized EBI per tree zone and season for eps = 64, 128, 256, 512, 1024
  (re-extracted from the mosaics with `EBI_EPS=<value>`; eps = 256 equals the tree table).
- `sensitivity/eps_sensitivity.csv`: paper statistics for each eps.
- `sensitivity/cutoff_sensitivity.csv`: share of trees above 0.60, 0.65 and 0.70 by season and cultivar.
- `sensitivity/moran_weights_sensitivity.csv`: raw and residual Moran's I for 7, 10, 15, 20 m bands and k = 4, 8.
