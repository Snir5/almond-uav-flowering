"""Every bloom statistic of the paper that is computed from the tree table: Table 7, Table 8, Section 3.3 (split-plot
ANOVA, paired t-tests, Spearman rho, bright tail, NGRDI variance share), Section 3.5 (cultivar-mean EBI vs Chill
Portions, orchard-mean range), Supplementary Table S5 (normalization sensitivity) and the r column of Table S7.

Inputs (all in DATA_ROOT):
  trees_plot_zones.csv           1,376 tree zones of the analysis plot, cultivar, fixed X/Y, EBI/NGRDI per season
  within_season_tree_means.csv   tree means of the within-season normalizations (Table S5)
  climate_seasonal.csv           one value per season and agro-climatic variable (Table S7)
Optional (RESTRICTED_ROOT, available on request): the 2021 tree survey (Fig. S5 r) and the growers' survey (r = +0.10)
are computed by figS5_survey_2021.py and growers_survey_vs_ebi.py.

Output: OUTPUT_ROOT/stats/paper_stats.json
Definitions: the three cultivars UEF, 53 and 54; Moran's I with a binary 10 m distance band, 999 permutations, seed 42;
residual Moran's I after subtracting cultivar means of the season; split-plot ANOVA on complete cases only.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats, sparse
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); sys.path.insert(0, str(Path(__file__).resolve().parent))
import config
from stats_utils import split_plot_anova

Y = config.SEASONS; C3 = list(config.CULTIVARS)


def moran(v, X, Yc, band=10.0, nperm=999, seed=42):
    z = v - v.mean(); n = len(z)
    pr = cKDTree(np.c_[X, Yc]).query_pairs(band, output_type="ndarray")
    W = sparse.coo_matrix((np.ones(2 * len(pr)), (np.r_[pr[:, 0], pr[:, 1]], np.r_[pr[:, 1], pr[:, 0]])), shape=(n, n)).tocsr()
    S0 = W.sum(); den = z @ z; I = n / S0 * (z @ (W @ z)) / den
    rng = np.random.default_rng(seed); c = 0
    for _ in range(nperm):
        zp = rng.permutation(z); c += (n / S0 * (zp @ (W @ zp)) / den) >= I
    return float(I), (c + 1) / (nperm + 1)


def oneway(v, g):
    gm = v.mean(); ssb = sum(len(v[g == k]) * (v[g == k].mean() - gm) ** 2 for k in np.unique(g)); sst = ((v - gm) ** 2).sum()
    k = len(np.unique(g)); n = len(v); F = (ssb / (k - 1)) / ((sst - ssb) / (n - k))
    return ssb, sst, F, stats.f.sf(F, k - 1, n - k)


def main():
    M = pd.read_csv(config.DATA_ROOT / "trees_plot_zones.csv", dtype={"cultivar": str})
    M = M[M.cultivar.isin(C3)]
    R = {"n_zones": int(len(M)), "n_trees_any_season": int(M[[f"EBI_Norm_{y}" for y in Y]].notna().any(axis=1).sum()),
         "n_zones_no_canopy_any_season": int((~M[[f"EBI_Norm_{y}" for y in Y]].notna().any(axis=1)).sum())}
    trees = M[M[[f"EBI_Norm_{y}" for y in Y]].notna().any(axis=1)]
    for c in C3: R[f"n_trees_{c}"] = int((trees.cultivar == c).sum())
    for y in Y:
        d = M[M[f"EBI_Norm_{y}"].notna()]; v = d[f"EBI_Norm_{y}"].values; g = d.cultivar.values
        ssb, sst, F, p = oneway(v, g); n = len(v)
        R[f"T7_n_{y}"] = n; R[f"T7_orchard_mean_{y}"] = round(v.mean(), 6); R[f"T7_orchard_SD_{y}"] = round(v.std(ddof=1), 6)
        R[f"T7_between_SD_{y}"] = round(np.sqrt(ssb / n), 6); R[f"T7_within_SD_{y}"] = round(np.sqrt((sst - ssb) / n), 6)
        R[f"T7_eta2_{y}"] = round(ssb / sst, 6); R[f"T7_F_{y}"] = round(F, 2); R[f"T7_F_p_{y}"] = float(p)
        for c in C3:
            a = v[g == c]; R[f"T7_mean_{c}_{y}"] = round(a.mean(), 6); R[f"T7_SD_{c}_{y}"] = round(a.std(ddof=1), 6)
            R[f"bright065_{c}_{y}"] = round(100 * (a > 0.65).mean(), 2)
        w = d[f"NGRDI_Norm_{y}"].values; ok = ~np.isnan(w); s2 = oneway(w[ok], g[ok]); R[f"NGRDI_eta2_{y}"] = round(s2[0] / s2[1], 6)
        I, pI = moran(v, d.x_local.values, d.y_local.values)
        res = v - pd.Series(v).groupby(g).transform("mean").values; Ir, pr_ = moran(res, d.x_local.values, d.y_local.values)
        R[f"T8_moran_raw_{y}"] = round(I, 6); R[f"T8_moran_raw_p_{y}"] = pI; R[f"T8_moran_resid_{y}"] = round(Ir, 6); R[f"T8_moran_resid_p_{y}"] = pr_
    means = [R[f"T7_orchard_mean_{y}"] for y in Y]; R["orchard_mean_range"] = round(max(means) - min(means), 6)
    for a_, b_ in ((2021, 2022), (2022, 2023), (2023, 2024)):
        d = M[[f"EBI_Norm_{a_}", f"EBI_Norm_{b_}"]].dropna()
        t, p = stats.ttest_rel(d.iloc[:, 0], d.iloc[:, 1]); R[f"paired_t_{a_}_{b_}"] = round(float(t), 3); R[f"paired_t_p_{a_}_{b_}"] = float(p); R[f"paired_n_{a_}_{b_}"] = len(d)
        R[f"spearman_{a_}_{b_}"] = round(float(stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])[0]), 3)
    # split-plot ANOVA, complete cases (paper 2.8.1, 3.3)
    cc = M.dropna(subset=[f"EBI_Norm_{y}" for y in Y]).copy(); cc["sid"] = np.arange(len(cc))
    L = cc.melt(id_vars=["sid", "cultivar"], value_vars=[f"EBI_Norm_{y}" for y in Y], var_name="yr", value_name="ebi")
    sp = split_plot_anova(L, "sid", "cultivar", "yr", "ebi"); R["splitplot_n_complete"] = len(cc)
    for k_ in ("between", "within", "interaction"):
        R[f"splitplot_{k_}_F"] = round(float(sp[k_]["F"]), 2); R[f"splitplot_{k_}_p"] = float(sp[k_]["p"]); R[f"splitplot_{k_}_eta2"] = round(float(sp[k_]["eta2"]), 6)
    # Table S7: r of orchard-mean normalized EBI with each seasonal variable (n = 4, descriptive)
    C = pd.read_csv(config.DATA_ROOT / "climate_seasonal.csv").set_index("season").loc[list(Y)]
    S7 = {"CP_1Nov_acq": "Chill_Portions", "CP_15Oct_28Feb": "CP_15Oct_28Feb", "Late_chill_JanFeb": "Late_Chill", "GDD_Feb": "GDD_Feb",
          "GDD_JanFeb": "GDD_Jan_Feb", "Chill_Hours_15Oct_28Feb": "Chill_Hours_15Oct_28Feb", "Utah_CU_15Oct_28Feb": "Utah_CU_15Oct_28Feb",
          "DTR_Feb": "Avg_DTR_Feb", "Heat_Feb": "Heat_Stress_Feb", "Rain_Feb": "Rain_Feb", "MaxDry_Feb": "Max_Dry_Hrs", "HighWind_Feb": "High_Wind_Hrs"}
    um = [float(M[f"EBI_Norm_{y}"].mean()) for y in Y]
    for k_, col in S7.items(): R[f"S7_r_{k_}"] = round(float(np.corrcoef(um, C[col].values)[0, 1]), 2)
    for c in C3:
        R[f"r_cultivar_mean_vs_CP_{c}"] = round(float(np.corrcoef([M.loc[M.cultivar == c, f"EBI_Norm_{y}"].mean() for y in Y], C.Chill_Portions.values)[0, 1]), 3)
    # Table S5: within-season normalizations (tree means of season-own P1/P99 scaling, raw and radiometrically matched pixels)
    W = pd.read_csv(config.DATA_ROOT / "within_season_tree_means.csv").set_index("Zone_Value")
    for var in ("raw", "matched"):
        for y in Y:
            d = M[["Zone_Value", "cultivar", "x_local", "y_local"]].join(W[f"{var}_{y}"], on="Zone_Value").dropna()
            v = d[f"{var}_{y}"].values; g = d.cultivar.values; ssb, sst, _, _ = oneway(v, g)
            res = v - pd.Series(v).groupby(g).transform("mean").values; Ir, _ = moran(res, d.x_local.values, d.y_local.values)
            R[f"S5_within_{var}_mean_{y}"] = round(v.mean(), 6); R[f"S5_within_{var}_eta2_{y}"] = round(ssb / sst, 6); R[f"S5_within_{var}_moran_resid_{y}"] = round(Ir, 6)
    out = config.out_dir("stats") / "paper_stats.json"
    json.dump(R, open(out, "w"), indent=1); print(f"{len(R)} values -> {out}")


if __name__ == "__main__":
    main()
