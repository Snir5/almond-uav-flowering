# Stage 3. Mosaics, registration and persistent tree identity (paper 2.5, 3.2, Tables S4, S8, Figs 6, S2)

![workflow](figures/figS2_workflow.png)

## Georeferencing and registration

| Step | Code | Parameters |
|---|---|---|
| Per-image GeoTIFF | `src/segmentation/predict_pipeline.py` | EXIF centre (WGS 84 -> UTM 36N), north-up, nominal 0.02 m pixel (initial placement only) |
| 2021 positions | not in this repository | camera positions from the Metashape alignment of the 2021 images, written to EXIF (the script that wrote them was not retained) |
| Registration reference | `src/registration/step1_reference_to_rgb.py` | same-season reference orthomosaic, bands 3-2-1, 2nd to 98th percentile stretch to 8 bit |
| Registration | `src/registration/step2_register_images_arcgis.py` (ArcGIS Pro) | Register Raster, automatic GCPs, first-order polynomial. Phase A direct at RMS 2, 5, 10 m; Phase B: origin moved by the mean offset of the last 10 successful images, RMS 2, 5, 10 m; Phase C: band-wise histogram matching on a temporary copy, transform attached to the original image. Log: `georef_log_final.json` |
| GCP quality filter | `src/registration/step3a_gcp_quality_filter.py` | >= 10 GCPs, mean GCP shift <= 15 m, max <= 40 m (Table S4); extent <= 1.5 x median declared but not applied |
| Mosaics | `src/registration/step3_build_mosaics_arcgis.py`, `step4_export_mosaics_arcgis.py` | spatial thinning 15 m between image centres, batches of 200, Voronoi seamlines, blend 10 px; 4-band analytical mosaic (LZW) and RGB JPEG mosaic |
| QC summary | `src/registration/registration_qc_tableS8.py` -> `data/registration_qc_tableS8.json` | Table S8 |

Note: `step2_register_images_arcgis.py` also contains a fourth RMS tier of 15 m (`MAX_RMS_LAST`), used as a last
attempt without histogram matching ("relaxed") and in Phase C. No image in the retained logs is labelled "relaxed"
(2024: 1,211 direct, 30 histogram-matched; 2022: 192 direct, 554 recovered from an earlier run), but Phase C images may
have been accepted at 15 m; the paper text lists 2, 5 and 10 m.

![registration QC](figures/registration_qc.png)

Registration records (Table S8, paper 3.2): 2021: 557 of 729 registered, 172 in the mosaic, no GCP metadata retained.
2022: 746 of 750 registered, all 115 mosaic images meet the three GCP criteria (median mean shift 6.8 m). 2023: no log;
only 30 of 386 mosaic images meet the criteria (median mean shift 32.9 m), so the 2023 mosaic was not filtered.
2024: 1,241 of 1,262 registered, all 659 mosaic images meet the criteria (median 6.1 m); 7 mosaic images by Phase C.

## Persistent tree zones

| Step | Code | What it does |
|---|---|---|
| Reference tree-zone raster | `src/tree_zones/tree_separation_grid_arcgis.py` (ArcGIS Pro) | planting grid (angle, spacing, phase) from the 2021 canopy mask; one seed per expected tree position; canopy-constrained Euclidean allocation -> one zone per tree (1,498 zones in the reference layer, 1,376 inside the plot) |
| 2021 frame | `src/tree_zones/zone_centroids_native.py`, `estimate_2021_frame_shift.py` | true frame = native 2021 frame + (64.65, 42.10) m, from a canopy scan of 2,866 laboratory tree points and translation-only ICP |
| Season offsets | `src/tree_zones/estimate_season_offsets.py` | footprint-based offsets refined by cross-correlating the laboratory 2023 crown map (0.10 m) with each season's canopy mask, search +-3 m; result in `data/zone_offsets.json` |
| Transfer | `src/ebi/apply_fixed_zones_yearly.py` | the zone raster is reprojected onto each mosaic with its offset; zones without canopy keep their ID and get missing values |

The refinement moved the zones by 0.60, 1.35 and 1.00 m on the 2022, 2023 and 2024 mosaics (paper 3.2):

| Season | Footprint-based offset (m) | Refined offset (m) |
|---|---|---|
| 2022 | (65.20, 42.65) | (64.657, 42.386) |
| 2023 | (66.15, 43.05) | (64.805, 43.001) |
| 2024 | (65.45, 42.70) | (64.651, 42.105) |

![placement](figures/placement_crops.jpg)

Visual check (`src/figures/doc_placement_crops.py`): the 2021 zone centroids sit on the crowns of every season with the
refined offsets (cyan); the footprint-based placement (red) is shifted by 0.60 to 1.35 m, most in 2023. The
refined placement was not validated against independent field positions for 2022 to 2024 (paper 4.6).

Effect of the refinement on the results (`data/offset_refinement_effect.csv`, `data/offset_refinement_tree_agreement.csv`):
tree-level normalized EBI under the two placements agrees at Pearson r = 1.00, 0.986, 0.934 and 0.939 (2021 to 2024; 2021
is the reference and does not move). The conclusions are unchanged: 2021 eta2 0.659 in both, 2024 eta2 0.008 in both;
2023 eta2 0.246 -> 0.226; residual Moran's I 0.21 to 0.35 -> 0.19 to 0.34; the 2023 to 2024 paired t stays
non-significant (p 0.82 -> 0.62). 64 of 92 reported values changed, mostly in the second or third decimal.

![zones](figures/paper_fig6_zones_by_cultivar.jpg)

Paper Fig. 6 (`src/figures/fig6_zones_by_cultivar.py`). Per season 1,341 to 1,361 of the 1,376 plot zones contain
canopy; 13 zones have no canopy in any season and are excluded, leaving 1,363 trees.

## Positional accuracy against RTK

Script: `src/analysis/rtk_accuracy.py` (needs the RTK positions), `src/analysis/rtk_stats_from_distances.py`
(from `data/rtk_match_distances.csv`). Duplicates removed, WGS 84 -> UTM 36N -> local frame, greedy one-to-one matching in ascending
distance against all 1,498 zones of the 2021 reference layer (part of the surveyed trees lie outside the plot), 8 m and
3 m radii, 2,000 bootstrap resamples (seed 42).

![rtk](figures/rtk_distances.png)

8 m radius: 161 of 162 trees, RMSE 1.26 m (95% CI 0.90 to 1.63), median 0.61 m, maximum 6.84 m; four matches beyond 3 m
(3.7, 6.5, 6.6, 6.8 m) may be neighbouring trees. 3 m radius: 157 trees, RMSE 0.84 m (0.75 to 0.93). This validates the
2021 reference layer only.
