# Stage 4. Tree-level bloom phenotyping (paper 2.6, 3.5, Tables S5, S6, Figs 7, S5)

Script: `src/ebi/apply_fixed_zones_yearly.py` (one run per reference season, `REFERENCE_YEAR=2024` for the paper).
Output: the tree table `data/trees_plot_zones.csv`. Rerunning it on the mosaics reproduces the table exactly.

## Indices

Computed on mosaic RGB (not the Stage 2 preprocessed images), only on canopy pixels (band 4 != 0) inside each zone.

- EBI = (R + G + B) / ((G / (B + eps)) x (R - B + eps)), eps = 256 for 8-bit DN (Chen et al., 2019 form).
- NGRDI = (G - R) / (G + R).
- Per tree: mean over the zone's canopy pixels.

Why eps = 256: it keeps both B + eps and R - B + eps positive for any 8-bit value. Because the median canopy R - B is
only 10 to 21 DN (Table S6), the denominator varies little and the index acts mainly as a brightness-weighted
green-blue contrast; the paper therefore treats it as a relative RGB bloom indicator, not as the reflectance EBI.

## Radiometric matching and normalization

1. Each season's canopy pixels are matched to 2024: X' = k(X - mean_X) + mean_X,2024, one contrast factor k for all
   three bands (ratio of mean band SDs), so the relative contrast between pixels is preserved; values below 0 set to 0.
2. Pixel EBI is clipped at the season's 1st and 99th percentiles.
3. Normalized EBI: each pixel scaled 0 to 1 against the 2024 P1 and P99, clipped to 0 to 1, then averaged per tree.
   Standardized EBI: against the 2024 mean and SD. Raw: matched pixel mean.

![matching](figures/radiometric_matching.png)

Table S6 (`data/radiometric_matching_tableS6.csv`, `src/ebi/tableS5_S6_pixels.py`): k = 1.302, 2.017, 1.052, 1
(2021 to 2024); bR - bB = 0.2, -9.5, 10.4, 0 DN.

Why 2024 as the reference: its canopy pixels have the largest tonal spread and red-blue separation of the four
seasons (k > 1 for every other season; median R - B 21 DN vs 10 to 15), so matching stretches the other seasons
instead of compressing them.
Sensitivity to that choice (all four seasons as reference, `src/analysis/reference_year_stability.py`):

![reference year](figures/reference_year_stability.png)

Tree-level EBI correlates with the 2024-referenced values at r 0.946 or higher in every season and reference (the
paper rounds this to r >= 0.95); cultivar eta2 in 2021 0.62 to 0.65 and in 2024 0.006 to 0.027; residual Moran's I
0.20 to 0.36; Fig. S5 r -0.80 to -0.82. The orchard-mean level (up to 0.08 lower) and the split-plot season F
(9.1 to 29.7) depend on the reference (paper 4.6). These runs use all 1,498 zones, so their numbers differ slightly
from the 1,363-tree tables.

Within-season normalization instead of the 2024 reference (Table S5):

![normalization](figures/normalization_sensitivity.png)

eta2 and residual Moran's I are unchanged to two or three decimals; only the between-season comparison of means
changes (2022: 0.541 vs 0.379).

## Cultivar assignment (paper 2.6.3)

Script: `src/tree_zones/assign_cultivar.py` (needs the planting-row records). Cultivar is a property of the planting
row (six-row pattern 54-UEF-UEF-53-UEF-UEF). Zones in documented rows take the row's cultivar; an undocumented zone
takes the cultivar of the nearest documented row centre line in the row-normal coordinate b = Y + 0.2332 X if it is
within 2.0 m. Rows outside the documented range are not extrapolated. Result: 909 UEF, 215 cultivar 53, 239 cultivar 54.

## Field validation

![survey 2021](figures/figS5_survey_2021.png)

2021 tree survey (`src/figures/figS5_survey_2021.py`): nearest-zone join of the 20 surveyed trees; EBI vs leaf-stage
share r = -0.80 (p < 0.001, n = 20); vs open-flower share not significant.

![growers](figures/growers_survey_flight_timing.png)

Growers' survey (`src/climate_phenology/growers_survey_vs_ebi.py`): scores converted to open-flower coverage (stage 6 =
10%, 7 = 50%, 8 = 80%) and interpolated to the flight day; cultivar-mean EBI vs coverage r = +0.10 (p = 0.83, n = 7).
t50 order across seasons: 54 DOY 52.5, UEF 57.5, 53 59.1. All flights were after t50 except cultivar 53 in 2023 (t50
DOY 60.8, flight DOY 60), so the UAV observed different points of each cultivar's bloom curve (paper 2.3.1).

![EBI by cultivar](figures/paper_fig7.png)
