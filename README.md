# An Integrated UAV and Deep Learning Framework for Individual-Tree Segmentation and Multiseason Bloom Phenotyping in Almond Orchards

Code, trained model weights and derived data for the paper of the same title (Tahasa et al., submitted to
*Computers and Electronics in Agriculture*). The framework maps every tree of an almond block from UAV RGB imagery,
keeps a persistent identity for each tree across four flowering seasons (2021 to 2024) and quantifies tree-level bloom
intensity with the Enhanced Bloom Index (EBI).

All statistics of the paper that are computed from the tree table can be reproduced from the files in `data/` alone.
Steps that start from imagery, mosaics or field records need inputs that are not distributed (see
[Data availability](#data-availability)); their scripts are included so the full workflow can be rerun with those inputs.

Repository: https://github.com/Snir5/almond-uav-flowering

## Repository layout

```
config.py                 all paths (DATA_ROOT, RESTRICTED_ROOT, RAW_ROOT, OUTPUT_ROOT, MODEL_PATH), overridable by env vars
data/                     derived tables distributed with the code (see data/README.md)
models/best_model.pth     UNet++ / EfficientNet-B3 weights, epoch 17 (download from the Release, see Model weights)
src/segmentation/         Stage 2: preprocessing, model, training, inference, watershed crown separation
src/registration/         Stage 3: ArcGIS Pro registration and mosaicking, registration QC (Table S8)
src/tree_zones/           Stage 3: persistent tree zones, frame and seasonal offsets, cultivar assignment
src/ebi/                  Stage 4: tree-level EBI and NGRDI, radiometric matching (Tables S5, S6)
src/climate_phenology/    Stages 1 and 6: station indicators, chilling models, phenology surveys
src/analysis/             Stage 6: statistics of Tables 7 and 8, Sections 3.2 to 3.5, Table S5, S7; RTK accuracy
src/evaluation/           segmentation test-set evaluation (Section 3.1), timing benchmark, repeatability
src/figures/              paper and supplementary figures
tests/verify_paper_numbers.py   compares recomputed values with the printed ones
docs/                     one page per stage (parameters, validation, figures) and REVIEWER_FAQ.md
```

Nothing is written inside `data/`; every script writes under `outputs/` (or `OUTPUT_ROOT`).

## Framework stages and scripts

| Stage (paper section) | Scripts |
|---|---|
| 1. Data acquisition (2.3) | `src/climate_phenology/climate_feature_extractor.py` (Table 4 indicators from the station record) |
| 2. Individual-tree segmentation (2.4) | `src/segmentation/data.py` (Gray World, adaptive gamma, CLAHE, transforms), `model.py` (UNet++, EfficientNet-B3, Focal Tversky loss), `train.py`, `main.py` (`--mode train/predict`), `notebooks/train_unetpp_effb3_dataset_v8.ipynb` (training run on dataset v8), `postprocess.py` (adaptive marker-controlled watershed, Table 3), `predict_pipeline.py` (per-image GeoTIFF output), `predict_standalone.py` (single-file inference), `strip_checkpoint.py` |
| 3. Mosaics, registration, persistent tree identity (2.5) | `src/registration/step1_reference_to_rgb.py`, `step2_register_images_arcgis.py` (three-phase Register Raster), `step3a_gcp_quality_filter.py` (Table S4 GCP criteria), `step3_build_mosaics_arcgis.py` (thinning, mosaic datasets), `step4_export_mosaics_arcgis.py`, `registration_qc_tableS8.py`; `src/tree_zones/tree_separation_grid_arcgis.py` (2021 reference tree-zone raster), `zone_centroids_native.py`, `estimate_2021_frame_shift.py`, `estimate_season_offsets.py` (refined offsets by canopy cross-correlation), `src/analysis/rtk_accuracy.py` (2.5.5) |
| 4. Tree-level bloom phenotyping (2.6) | `src/ebi/apply_fixed_zones_yearly.py` (EBI and NGRDI per tree, radiometric matching, normalization to the 2024 reference), `src/ebi/tableS5_S6_pixels.py`, `src/tree_zones/assign_cultivar.py` (2.6.3), `src/figures/figS5_survey_2021.py`, `src/climate_phenology/growers_survey_vs_ebi.py` (2.6.4) |
| 5. Data integration (2.7) | tree table `data/trees_plot_zones.csv` (written by `apply_fixed_zones_yearly.py` and `assign_cultivar.py`) |
| 6. Statistical analysis (2.8) | `src/analysis/paper_stats.py`, `stats_utils.py`, `reference_year_stability.py`, `sensitivity_eps_threshold_moran.py` (eps, cut-off and Moran-weight sensitivity, docs/06), `src/climate_phenology/chill_models_and_t50.py` |

The ArcGIS scripts (registration, mosaicking, tree-zone raster) run inside ArcGIS Pro (arcpy) on Windows; set
`SEASON_WORK_DIR` and `MOSAIC_EXPORT_ROOT` before running them. After step 3, each season's mosaic was inspected
visually against the reference and images that caused visible seams or double crowns were removed before export.

## Environment

```bash
conda env create -f environment.yml
conda activate almond-uav
```

`requirements.txt` lists the same packages for pip.

Coordinates in `data/` are in a local metric frame (UTM 36N translated to an undisclosed origin; distances preserved),
columns `x_local` and `y_local`. All statistics computed from the tables are translation invariant and reproduce
exactly. Scripts that read the mosaics or the field records (RTK, surveys, laboratory crown map) move between that frame
and the projected frame of the mosaics with the origin in `data_restricted/local_origin.json`, available on request. The results were produced with Python 3.11 on an Apple M3 laptop
(24 GB, macOS, PyTorch MPS). Training and inference run on CUDA, MPS or CPU. The ArcGIS steps need ArcGIS Pro 3.x
(arcpy, Spatial Analyst). If rasterio cannot resolve EPSG:32636, set `PROJ_DATA` to the environment's `share/proj`.

## Reproducing the paper

From the repository root. "data only" means the step needs nothing beyond this repository.

| Paper item | Command | Inputs |
|---|---|---|
| Table 7, Table 8 (Moran's I, 999 permutations), Section 3.3 (split-plot ANOVA, paired t, Spearman, bright tail, NGRDI), Section 3.5 (cultivar-mean EBI vs Chill Portions), Table S5 (2024-referenced and within-season columns), r column of Table S7, tree counts (1,363 trees; 909 UEF, 215 cultivar 53, 239 cultivar 54) | `python src/analysis/paper_stats.py` | data only |
| Positional accuracy (Section 3.2: 161 of 162 trees, RMSE 1.26 m, 95% CI 0.90 to 1.63 m; 3 m radius 157 trees, RMSE 0.84 m) | `python src/analysis/rtk_stats_from_distances.py` | data only (`data/rtk_match_distances.csv`); `rtk_accuracy.py` recomputes the distances from the RTK positions (on request) |
| Check against the printed values | `python tests/verify_paper_numbers.py` | outputs of the two lines above |
| Reference-year sensitivity (Section 4.6) | `python src/analysis/reference_year_stability.py` | data only |
| Figs 7, 8, 9 | `python src/figures/figs7_8_9.py` | data only; panel 9b also needs the t50 table (on request) |
| Section 3.1 segmentation metrics, Tables 5 and 6 | values in `data/segmentation/test_set_evaluation.json`; rerun: `python src/evaluation/test_set_evaluation.py` | rerun needs the annotated test set and the weights |
| Fig. S4 | `python src/figures/figS4_recall_strata.py` | data only |
| Fig. S3 | `python src/figures/figS3_training_curves.py` | data only |
| Fig. S1, Fig. S2 | `python src/figures/figS1_watershed_steps.py`, `python src/figures/figS2_workflow.py` | none |
| Processing time (Section 3.2: 1.55 to 2.47 s per image, 26 to 41 min per 1,000 images, peak memory 3.6 to 6.1 GB) | values in `data/timing/`; rerun: `python src/evaluation/timing_benchmark.py` | rerun needs the original survey images and the weights |
| Repeatability of the probabilistic inference steps (Section 2.4.4) | values in `data/segmentation/inference_repeatability_summary.json`; rerun: `python src/evaluation/inference_determinism.py` after the timing benchmark | benchmark images and weights |
| Table S8, registration figures in Section 3.2 | values in `data/registration_qc_tableS8.json`; rerun: `python src/registration/registration_qc_tableS8.py` | registration work folders |
| Tree-level EBI (all tree tables in `data/`) | `REFERENCE_YEAR=2024 python src/ebi/apply_fixed_zones_yearly.py` (repeat with 2021, 2022, 2023 for `data/reference_year/`) | mosaics and the tree-zone raster |
| Table S6, within-season columns of Table S5 | `python src/ebi/tableS5_S6_pixels.py` (values also in `data/radiometric_matching_tableS6.csv`, `data/within_season_tree_means.csv`) | mosaics and the tree-zone raster |
| Fig. 6 | `python src/figures/fig6_zones_by_cultivar.py` | mosaics (with their `.ovr` overviews) and the tree-zone raster |
| Fig. S5, 2021 validation (r = -0.80, n = 20) | `python src/figures/figS5_survey_2021.py` | 2021 tree-level survey (on request) |
| Growers' survey vs EBI (r = +0.10, n = 7) | `python src/climate_phenology/growers_survey_vs_ebi.py` | growers' survey (on request) |
| Section 3.5 t50 associations and chilling models (r = +0.69 with GDD; CP -0.87, Utah -0.81, Chill Hours -0.54) | `python src/climate_phenology/chill_models_and_t50.py` | t50 table (on request); chilling values from `data/climate_seasonal.csv` or the station record |
| Table 4 and Table S7 seasonal values | `data/climate_seasonal.csv`; rerun: `python src/climate_phenology/climate_feature_extractor.py` | station record (on request) |
| Seasonal zone offsets (Section 3.2: 0.60, 1.35, 1.00 m) | `python src/tree_zones/estimate_season_offsets.py` (offsets in `data/zone_offsets.json`) | mosaics and the laboratory crown map |
| Example figures for one test image (preprocessing, prediction, instances) | `python src/figures/figs2_3_5_image_examples.py <test image>` | annotated test set and the weights |

Paper Figs 1 and 4 are schematic drawings and have no script. The published Figs 2, 3 and 5 and Fig. S1 were drawn
earlier for illustration; `figs2_3_5_image_examples.py` and `figS1_watershed_steps.py` draw equivalent panels with the
final model and settings, not byte-identical images. The published Fig. S3 is the training notebook's own plot of the
same per-epoch values that `figS3_training_curves.py` draws.

### Verification

The scripts in this repository were rerun against the files in `data/` and compared with the paper:
`paper_stats.py` and `rtk_stats_from_distances.py` reproduce 127 of the 130 printed values checked by
`tests/verify_paper_numbers.py`; the other three differ only in the last printed digit (Table 7, 2023 orchard SD
0.0535; Table 7, 2024 UEF mean 0.5525; Table S7, r of GDD January to February 0.915). Figs 6, 7, 8, 9 and S4 are
pixel-identical to the published figures. Rerunning `apply_fixed_zones_yearly.py` on the mosaics reproduces the tree
table exactly: all EBI and NGRDI columns and the tree coordinates (local frame, with the origin file).

## Model weights

`models/best_model.pth`: UNet++ with an EfficientNet-B3 encoder (segmentation_models_pytorch 0.5.0), 1024 x 1024 input,
one output channel, epoch 17 (best validation Dice 0.894), weights only.

| File | Size | SHA-256 |
|---|---|---|
| `best_model.pth` | 55,113,619 bytes (55.1 MB) | `be8c0168b95af61aaac115635ec7b53b66b75f162c6a00f2697b40ab9a79a7d6` |

The file is larger than GitHub's 50 MB recommendation, so it is not tracked in git. Download it from the v1.0.0 Release
(https://github.com/Snir5/almond-uav-flowering/releases) and place it at `models/best_model.pth` (or point `MODEL_PATH` to it), then check it:

```bash
mkdir -p models
curl -L -o models/best_model.pth https://github.com/Snir5/almond-uav-flowering/releases/download/v1.0.0/best_model.pth
shasum -a 256 models/best_model.pth   # Linux: sha256sum
```

Only the segmentation steps (training, inference, test-set evaluation, timing) need the weights; every statistic computed
from the tree table runs without them.

## Data availability

Code, trained model weights (Release asset) and the derived tables in `data/` are distributed here. UAV imagery, the
phenology surveys and the climate records belong to the orchard operator and the collaborating laboratory and are
available from the corresponding author on reasonable request. This includes the cultivar-season t50 table (date of 50%
bloom), which is needed for panel (b) of Fig. 9 and for every t50 number in Section 3.5 (r = +0.69 with GDD and the
chilling-model correlations). RTK positions are not distributed; `data/rtk_match_distances.csv` holds the match
distances only, which reproduce all positional-accuracy numbers. The annotated image dataset (dataset v8: 349 training, 35 validation and
18 test images) is listed in `data/annotation_splits/`.

Inputs that are not distributed are expected at these locations (all set in `config.py`):

```
data_restricted/          (RESTRICTED_ROOT)
  local_origin.json                 origin of the local frame of data/ ({"x0": ..., "y0": ...})
  rtk_tree_positions.csv            tree_id, latitude, longitude (WGS 84) of the RTK-surveyed trees
  phenology_survey_2021_20trees.csv 2021 tree-level phenology survey
  growers_phenology/                growers' bud-and-bloom survey
  t50_climate.csv                   cultivar-season date of 50% bloom
  climate_station/<season>.csv      10-min station records
  cultivar_row_labels.csv           planting-row cultivar labels
  lab_crowns_2023.gpkg              laboratory crown map, 2023
raw/                      (RAW_ROOT)
  mosaics/<season>/Final_Orthomosaic_4Band.tif   registered mosaics (R, G, B, canopy mask)
  tree_zones/Tree_Zones_Master.tif               2021 reference tree-zone raster
  annotated_dataset/test/                        COCO export of the test images
  survey_images/<flight date>/                   original survey images
  registration_work/<season>/                    registered images and registration logs
```

## License

Code: MIT License (`LICENSE`). Derived data in `data/`: Creative Commons Attribution 4.0 International (CC BY 4.0,
`data/LICENSE`). The model weights in the Release are distributed under the MIT License with the code.

## Citation

Tahasa, S., Dubinin, M. (V.), Ravid, G., Paz-Kagan, T. An Integrated UAV and Deep Learning Framework for
Individual-Tree Segmentation and Multiseason Bloom Phenotyping in Almond Orchards. Computers and Electronics in
Agriculture (submitted). Code and data: https://github.com/Snir5/almond-uav-flowering. Machine-readable citation: `CITATION.cff`.
