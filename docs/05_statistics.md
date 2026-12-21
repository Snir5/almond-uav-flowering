# Stages 5 and 6. Integration and statistics (paper 2.7, 2.8, 3.3 to 3.5, Tables 7, 8, S7, Figs 7 to 9)

All numbers on this page are recomputed by `src/analysis/paper_stats.py` from `data/trees_plot_zones.csv` and checked
against the printed values by `tests/verify_paper_numbers.py` (127 of 130 identical; three differ in the last digit,
see the main README). Statistical functions: `src/analysis/stats_utils.py` (numpy only; F and t p-values through the
regularized incomplete beta function).

## Cultivar and season effects (2.8.1, 3.3, Table 7)

- One-way ANOVA per season with eta2; Bonferroni pairwise t-tests. eta2 = 0.659, 0.365, 0.226, 0.008 (2021 to 2024);
  F = 1,312.6, 388.7, 195.9, 5.3.
- Mixed split-plot ANOVA (cultivar between, season within) on the 1,331 trees with all four seasons: cultivar
  F = 573.7, season F = 16.2, cultivar x season F = 613.4 (eta2 0.246), all p < 0.001.
- Paired t between consecutive seasons: 5.86, -3.30, -0.49 (p = 0.62 for 2023 to 2024).
- Variance partition (Table 7): orchard SD falls from 0.106 to 0.047, almost entirely through the cultivar means
  (between-cultivar SD 0.086 in 2021 to 0.004 in 2024), while the within-cultivar SD stays between 0.046 and 0.066.

![variance](figures/variance_partition.png)

- Bright tail: share of trees with normalized EBI > 0.65 (a descriptive cut-off, not a biological threshold): 93% of
  cultivar 54 and 24% of cultivar 53 in 2021.
- NGRDI: cultivar share of variance 7.0% (2021) rising to 35.2% (2024), the opposite of EBI (65.9% to 0.8%), so the
  convergence is specific to the bloom signal.

## Interannual persistence (2.8.2)

![persistence](figures/interannual_persistence.png)

Spearman rho between consecutive seasons: 0.78, 0.15, 0.16. Ranks are not stable after 2022, although spatial
patches persist (next section).

## Spatial autocorrelation (2.8.3, 3.4, Table 8)

Global Moran's I, binary 10 m distance band on the tree coordinates (local metric frame), 999 permutations (seed 42); residual Moran's
I on the values minus the cultivar-by-season means.

![moran](figures/moran.png)

Raw 0.118, 0.144, 0.348, 0.195; residual 0.33, 0.27, 0.34, 0.19; p = 0.001 (the smallest attainable with 999
permutations) in all seasons. Maps (Fig. 8):

![maps](figures/paper_fig8.png)

Because neighbouring trees are autocorrelated, the tree-level p-values of the ANOVAs and t-tests are anti-conservative
and are read together with effect sizes (paper 2.8.1).

## Climate (2.8.4, 3.5, Table S7, Fig. 9)

![fig9](figures/paper_fig9.png)

- Orchard-season level (n = 4): r of orchard-mean EBI with each indicator in Table S7, descriptive only. Cultivar-mean
  EBI vs Chill Portions: r = +0.19 (54), -0.43 (UEF), +0.22 (53); orchard means vary by 0.011.
- Cultivar-season level (n = 10, four winters): t50 vs GDD January to February r = +0.69 (p = 0.027), vs Chill
  Portions r = -0.57 (p = 0.087); `src/climate_phenology/chill_models_and_t50.py`.
- Chilling models (15 Oct to 28 Feb) vs season t50 of cultivars 53 and UEF (n = 4): Chill Portions r = -0.87,
  Utah -0.81, Chill Hours -0.54; none significant.
- The t50 values above and panel (b) of Fig. 9 need the cultivar-season t50 table, which is not distributed (third-party
  phenology records) and is available on request.

All climate associations are exploratory: four independent winters, one station about 9 km away, and climate is
confounded with sensor and flight date.
