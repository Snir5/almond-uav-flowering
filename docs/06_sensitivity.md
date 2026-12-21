# Sensitivity of three fixed analysis choices: EBI epsilon, bright-tail cut-off, Moran weights

Script: `src/analysis/sensitivity_eps_threshold_moran.py`. Results: `data/sensitivity/` (`eps_sensitivity.csv`,
`eps_tree_ebi.csv`, `cutoff_sensitivity.csv`, `moran_weights_sensitivity.csv`). Configuration as in the paper: refined
zone offsets, the 1,376 plot zones with a cultivar (1,363 trees), 2024 radiometric reference, 999 permutations, seed
42. These analyses are not reported in the paper.

![sensitivity](figures/sensitivity_eps_cutoff_moran.png)

## (a) EBI epsilon

EBI was re-extracted from the mosaics with eps = 64, 128, 256, 512 and 1024 (`EBI_EPS=<value>
python src/ebi/apply_fixed_zones_yearly.py`), with the same matching, P1/P99 clipping and 2024-referenced normalization.
The eps = 256 run reproduces the tree table exactly (maximum difference 0).

| eps | 64 | 128 | 256 (paper) | 512 | 1024 |
|---|---|---|---|---|---|
| tree r with eps 256, lowest season | 0.957 | 0.986 | 1 | 0.972 | 0.888 |
| eta2 2021 / 2024 | 0.723 / 0.043 | 0.696 / 0.028 | 0.659 / 0.008 | 0.606 / 0.012 | 0.538 / 0.068 |
| residual Moran's I, range over seasons (all p = 0.001) | 0.20 to 0.34 | 0.19 to 0.34 | 0.19 to 0.34 | 0.21 to 0.40 | 0.24 to 0.47 |
| orchard mean, range over seasons | 0.44 to 0.46 | 0.49 to 0.50 | 0.54 to 0.55 | 0.62 to 0.63 | 0.67 to 0.68 |
| split-plot F cultivar / season / interaction | 643 / 36.5 / 926 | 601 / 23.3 / 775 | 574 / 16.2 / 613 | 564 / 9.6 / 436 | 562 / 4.4 / 284 |
| paired t 2021-22, 2022-23, 2023-24 | 8.14, -3.36, 2.09 (p 0.036) | 7.01, -3.45, 0.21 | 5.85, -3.30, -0.49 | 4.62, -3.22, 0.60 | 2.84, -2.72, 1.63 |
| Spearman rho 2021-22, 2022-23, 2023-24 | 0.79, 0.08, 0.20 | 0.78, 0.10, 0.18 | 0.78, 0.15, 0.16 | 0.78, 0.23, 0.14 | 0.79, 0.31, 0.16 |

What holds at every eps: the cultivar share of variance falls from 0.54 to 0.72 in 2021 to 0.07 or less in 2024; the
cultivar x season interaction and the cultivar and season effects stay significant (p < 0.005); residual clustering
stays positive and significant in every season; ranks are stable between 2021 and 2022 and weak afterwards.
What depends on eps: the absolute level of normalized EBI (it rises with eps), and therefore any fixed cut-off on it;
the size of the 2024 cultivar share (below 1% only at eps 256, 1.2% at 512, 2.8 to 6.8% otherwise); and the
2023-2024 paired t, which is significant at eps 64 (p = 0.036) and not at the other values.

## (b) Bright-tail cut-off

| Cultivar | 2021: > 0.60 / 0.65 / 0.70 (%) | 2024: > 0.60 / 0.65 / 0.70 (%) |
|---|---|---|
| 54 | 97.1 / 92.9 / 69.9 | 4.3 / 1.3 / 0 |
| 53 | 61.9 / 23.7 / 1.9 | 3.3 / 0 / 0 |
| UEF | 3.2 / 0.3 / 0.1 | 15.1 / 1.5 / 0.4 |

All seasons: `data/sensitivity/cutoff_sensitivity.csv`. The collapse of the upper tail of cultivars 54 and 53 holds
at all three cut-offs. The statement "< 2% in every cultivar in 2024" holds at 0.65 and 0.70 but not at 0.60, where 15%
of UEF trees exceed the cut-off in 2024 (UEF rose from 3% in 2021). The cut-off is on the 2024-referenced scale, whose
level depends on eps (part a).

## (c) Moran's I spatial weights

Binary distance bands of 7, 10 (paper), 15 and 20 m (mean 1.9, 7.2, 15 and 26 neighbours per tree) and binary
k-nearest-neighbour weights with k = 4 and 8.

| Weights | Raw I, 2021 to 2024 | Residual I, 2021 to 2024 |
|---|---|---|
| band 7 m | 0.74, 0.56, 0.60, 0.34 | 0.49, 0.36, 0.47, 0.34 |
| band 10 m (paper) | 0.12, 0.14, 0.35, 0.20 | 0.33, 0.27, 0.34, 0.19 |
| band 15 m | 0.06, 0.09, 0.30, 0.17 | 0.26, 0.20, 0.29, 0.17 |
| band 20 m | 0.01 (p 0.11), 0.05, 0.23, 0.14 | 0.21, 0.17, 0.24, 0.14 |
| kNN 4 | 0.32, 0.28, 0.44, 0.26 | 0.42, 0.31, 0.40, 0.26 |
| kNN 8 | 0.12, 0.14, 0.35, 0.20 | 0.33, 0.25, 0.33, 0.20 |

Residual Moran's I is positive with p = 0.001 for all 24 combinations (0.14 to 0.49); it is largest with the
narrowest neighbourhoods (7 m, k = 4) and decreases as the neighbourhood widens. Raw Moran's I is positive with p = 0.001 in 23 of 24; the exception is 2021 at 20 m (I = 0.009,
p = 0.11), probably because a 20 m band reaches rows of other cultivars, whose different 2021 means offset the
similarity within rows (the residual, with cultivar means removed, stays significant).
The 10 m band and k = 8 give almost the same values.
