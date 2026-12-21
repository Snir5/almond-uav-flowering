# Questions a reviewer is likely to ask, with the answer and where it is documented

Numbers are those of the submitted manuscript and supplement unless marked otherwise. "Gap" marks a point the paper or
the retained records cannot fully answer.

## Segmentation

**Why UNet++ with EfficientNet-B3, and was this choice tested?**
UNet++ for boundary delineation where crowns touch; EfficientNet-B3 as a balance of capacity and cost (paper 2.4.3).
Candidates (U-Net, attention U-Net, UNet++; ResNet-34, EfficientNet-B3) and losses were compared in an iterative search
(Tables S1, S2). Gap: the search changed several components at once, so it is not a controlled ablation, and other
architecture families were not compared (paper 4.6). See [02_segmentation](02_segmentation.md).

**Where do the dormant-season test images come from, and are they independent of training?**
Eight Sony frames from one flight on 11 January 2021 (1,233 of the 2,466 test crowns); 57 dormant frames were split
37 / 12 / 8 by image (`data/annotation_splits/dataset_v8_splits.csv`). Dormant recall 0.950 (0.925 to 0.969), Dice
0.898. Gap: split by image, not by flight or area, so overlapping frames of the same trees can occur across subsets,
and dormant performance comes from one camera and one flight (paper 4.6).

**Does preprocessing actually help?**
Not measurably on this test set: raw images, each step alone and the full chain give Dice 0.900 to 0.902
(`src/evaluation/preprocessing_diagnostic.py`). The paper states it is kept to stabilize appearance across sensors.
See the figure in [02_segmentation](02_segmentation.md).

**Inference includes random steps (Equalize, CLAHE, Sharpen). Is the output reproducible?**
These steps are disabled in the test-set evaluation, which is deterministic. For production runs, 80 images x 5 runs
gave canopy-mask IoU median 0.953 (p5 0.902) against the deterministic output, crown count change median 0.8%, and
crown EBI change median 0.12% (p95 0.93%); two deterministic runs were bit-identical
(`src/evaluation/inference_determinism.py`, `data/segmentation/inference_repeatability_summary.json`). Gap: the
paper says only that repeated runs can differ slightly; these numbers are not in the paper.

**How sensitive is the instance count to the watershed parameters?**
Marker separation 15 to 35 px: split crowns 159 -> 11, merged 34 -> 112, F1 highest at 25 px (0.933). Probability
threshold 0.3 to 0.7: Dice changes < 0.002. F1 0.93 / 0.81 / 0.60 at IoU 0.5 / 0.7 / 0.8 (Fig. S4, Table 6).

**Which crowns are missed?**
Border-cut crowns (recall 0.753 vs 0.973 inside) and small crowns (0.875 vs 0.977). Across cameras and seasons
recall is 0.878 to 0.950 (Fig. S4).

**How fast is it?**
1.55 to 2.47 s per image on an Apple M3 (24 GB), 26 to 41 min per 1,000 images, peak memory 3.6 to 6.1 GB
(`src/evaluation/timing_benchmark.py`, `data/timing/`).

## Registration and tree identity

**How were the 2021 images geolocated without EXIF GNSS?**
From the camera positions of a photogrammetric (Metashape) alignment of the 2021 images, written to EXIF before
registration (Table 1). Gap: the script that wrote the positions was not retained; it is not in this repository.

**Why a first-order polynomial and RMS tiers of 2, 5 and 10 m?**
The tiers accept the strictest fit first and loosen only when needed, with GNSS-offset and histogram-matched
fallbacks (paper 2.5.2). Gap: the paper does not justify the polynomial order or the tier values; the code also
contains a 15 m last tier (see [03_registration](03_registration_and_tree_identity.md)); the paper lists 2, 5, 10 m.

**Were the GCP quality criteria applied in every season?**
No. 2022 and 2024: all mosaic images meet the three GCP criteria (median mean shift 6.8 and 6.1 m). 2021: GCP metadata
not retained. 2023: no registration log, only 30 of 386 mosaic images meet the criteria (median 32.9 m), so the
criteria were not applied. The extent criterion could not be reconstructed (Table S8,
`src/registration/registration_qc_tableS8.py`, `src/registration/step3a_gcp_quality_filter.py`).

**Why build the tree-zone reference from 2021?**
2021 is the first season of the record, so tree identifiers are defined at the start of the time series and every
later season is mapped forward onto them, in chronological order. The 2021 mosaic also has the finest pixel size of
the four (1.22 cm; 1.47, 1.33 and 2.24 cm in 2022 to 2024, paper 2.4.4), and the 2021 layer is the one validated
against RTK (next question). The current paper text states the choice (2.5.4) but not this reason.

**How accurate are the tree positions?**
2021 layer vs 162 RTK trees: 161 matched within 8 m, RMSE 1.26 m (0.90 to 1.63), median 0.61 m; within 3 m: 157 trees,
RMSE 0.84 m (0.75 to 0.93). Gap: this validates 2021 only.

**Why an 8 m matching radius?**
The paper does not give a reason for 8 m. It notes that 8 m exceeds the 6 m within-row spacing, so a match beyond
3 m may be a neighbouring tree, reports the four such matches (3.7, 6.5, 6.6, 6.8 m), and adds the 3 m result
(157 trees, RMSE 0.84 m) as the conservative bound (paper 2.5.5, 3.2). Matching is one-to-one in ascending distance.

**How were the 2022 to 2024 mosaics aligned to the 2021 zones, and what did the correction change?**
Footprint-shape matching, then cross-correlation of the laboratory 2023 crown map with each canopy mask within +-3 m,
restricted because the planting grid repeats every row. The zones moved 0.60, 1.35 and 1.00 m. Tree-level EBI under the
two placements correlates at r = 0.986, 0.934, 0.939 (2022 to 2024); 2021 and 2024 eta2 are unchanged (0.659, 0.008),
residual Moran's I 0.21 to 0.35 -> 0.19 to 0.34 (`data/offset_refinement_effect.csv`). Gap: the refined placement was
not validated against independent field positions for 2022 to 2024 (paper 4.6). Visual check in
[03_registration](03_registration_and_tree_identity.md).

**How were cultivars assigned?**
From the documented planting-row records; undocumented zones take the nearest documented row's cultivar if within
2.0 m of its centre line; no extrapolation of the six-row pattern (`src/tree_zones/assign_cultivar.py`).

## Bloom index and radiometry

**Why EBI, and why epsilon = 256?**
EBI is an RGB bloom index (Chen et al., 2019); eps = 256 keeps B + eps and R - B + eps positive for 8-bit data. With
median canopy R - B of 10 to 21 DN the denominator varies little, so the index works as a relative RGB bloom indicator,
and the paper interprets it that way (2.6.1). Sensitivity (not in the paper, [06_sensitivity](06_sensitivity.md)): with
eps = 64 to 1024 tree EBI correlates with the eps = 256 values at r 0.89 to 1.00 (0.97 to 1.00 for 128 to 512); the 2021
cultivar share of variance (0.54 to 0.72) still falls to 0.07 or less in 2024, all split-plot effects stay significant
and residual Moran's I stays 0.19 to 0.47 (p = 0.001). The absolute normalized level rises with eps, and the 2023-2024
paired t becomes significant at eps 64 (p = 0.036).

**Four different cameras: are the seasons comparable?**
Only relatively. Pixels are matched to 2024 with one contrast factor for all bands (k 1.05 to 2.02) and clipped at
P1/P99, which aligns distributions but does not establish radiometric equivalence (paper 4.6). Within-season
normalization gives the same eta2 and residual Moran (Table S5); only the between-season mean comparison depends on
the scale. See [04_bloom_phenotyping](04_bloom_phenotyping.md).

**Why 2024 as the radiometric reference, and how stable are results to that choice?**
The 2024 canopy pixels have the largest tonal spread and the largest red-blue separation of the four seasons: the
contrast factor k that maps each season onto 2024 is above 1 for every season (1.302, 2.017, 1.052), and the median
canopy R - B is 21 DN in 2024 against 14, 15 and 10 in 2021 to 2023 (Table S6). Matching to 2024 therefore stretches
the other seasons instead of compressing them, so no season loses contrast in the matching. The current paper text
does not state this reason. Stability: with each of the four seasons as reference, tree-level EBI
correlates with the 2024-referenced values at r >= 0.95 (computed minimum 0.946), 2021 eta2 0.62 to 0.65, 2024 eta2
0.006 to 0.027, residual Moran 0.20 to 0.36, leaf-stage r -0.80 to -0.82. The absolute level (up to 0.08 lower) and the
split-plot season F (9.1 to 29.7) depend on the reference (paper 4.6, `src/analysis/reference_year_stability.py`).

**Is EBI actually related to bloom?**
2021 tree survey: r = -0.80 with the leaf-stage share (n = 20), not with the open-flower share. Growers' survey: no
association between cultivar-mean EBI and estimated open-flower coverage (r = +0.10, p = 0.83, n = 7). The paper
therefore treats EBI as a relative reproductive-canopy indicator at the flight date, not a flower count.

**Each season has one flight. Does EBI measure bloom intensity or bloom timing?**
Both are mixed in. Flights were at DOY 60 to 66, after t50 of every surveyed cultivar except cultivar 53 in 2023, so
each cultivar was observed at a different point of its bloom curve (Fig. "growers" in
[04_bloom_phenotyping](04_bloom_phenotyping.md)). The paper states this confound (2.3.1, 4.6).

**Why the 0.65 cut-off?**
It is a descriptive point on the normalized scale used to describe the upper tail (93% of cultivar 54 and 24% of
cultivar 53 above it in 2021, < 2% in every cultivar in 2024), not a biological threshold (paper 2.8.1). At 0.60 and 0.70
the tails of cultivars 54 (97% and 70% in 2021) and 53 (62% and 2%) also fall to 4% or less in 2024, but at 0.60, 15% of
UEF trees exceed it in 2024, so "< 2% in every cultivar" holds at 0.65 and 0.70 only
([06_sensitivity](06_sensitivity.md)).

## Statistics

**Trees are spatially autocorrelated. Are the p-values valid?**
They are anti-conservative; the paper says so and reads them together with effect sizes (eta2, rho)
(2.8.1). Residual Moran's I 0.19 to 0.34 after removing cultivar-by-season means. Gap: no spatial mixed model or
effective-sample-size correction.

**How was Moran's I computed, and is the 10 m band justified?**
Binary weights for pairs within 10 m (on a 6 m x 7 m grid this takes the within-row, between-row and diagonal
neighbours at 6, 7 and 9.2 m, and nothing at 12 m or more), 999 permutations, seed 42, minimum attainable p = 0.001 (`src/analysis/paper_stats.py`).
Sensitivity (not in the paper): with 7, 15 and 20 m bands and k = 4 and 8 nearest neighbours, residual Moran's I
stays positive with p = 0.001 in every season (0.14 to 0.49); raw Moran's I is significant in 23 of 24 cases, the
exception being 2021 at 20 m (0.009, p = 0.11) ([06_sensitivity](06_sensitivity.md)).

**Only four winters: what can the climate analysis support?**
Only exploratory statements. Orchard-season correlations (n = 4) are descriptive and untested; the cultivar-season
t50 analysis (n = 10) comes from four winters, so its p-values (GDD r = +0.69, p = 0.027) overstate the evidence
(paper 3.5, 4.4). Climate is also confounded with sensor and flight date, and the station is about 9 km away.

**Why two chilling windows?**
1 November to flight day for the seasonal indicator (Table 4), and a common 15 October to 28 February window for the
comparison of the three chilling models (3.5). See [01_data](01_data_acquisition_and_climate.md).

**Why the split-plot ANOVA on 1,331 trees but other tests on more?**
The repeated-measures design needs all four seasons; one-way ANOVAs and paired t-tests use all trees available in the
seasons compared (2.8.1).

## Reproducibility

**Can the numbers be reproduced?**
`tests/verify_paper_numbers.py` recomputes 130 printed values from `data/`; 127 are identical and 3 differ in the last
rounded digit. Rerunning the EBI extraction on the mosaics reproduces the tree table exactly. Raw imagery, mosaics,
RTK positions, surveys and station data are available on request (main README).
