"""Stability of the bloom statistics to the radiometric reference year (paper 4.6). The extraction was repeated with
each season as the matching and normalization reference, on all tree zones of the 2021 reference layer
(data/reference_year/allzones_EBI_Norm_ref<year>.csv, produced by src/ebi/apply_fixed_zones_yearly.py with
REFERENCE_YEAR set accordingly). Reported per reference: tree-level Pearson r with the 2024-referenced EBI per season,
cultivar eta-squared 2021 and 2024, residual Moran's I per season, orchard means, paired t 2022 vs 2023, the split-plot
season F (all zones, unbalanced: every tree-season with a value) and, if the 2021 survey is available, the Fig. S5 r.
Writes OUTPUT_ROOT/stats/reference_year_stability.json and .csv."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); sys.path.insert(0, str(Path(__file__).resolve().parent))
import config
from stats_utils import split_plot_anova
from paper_stats import moran, oneway

Y = config.SEASONS
D = {ref: pd.read_csv(config.DATA_ROOT / "reference_year" / f"allzones_EBI_Norm_ref{ref}.csv", dtype={"cultivar": str}) for ref in Y}
base = D[2024]
sv = None
if config.SURVEY_2021_CSV.exists():
    sv = pd.read_csv(config.SURVEY_2021_CSV); xy = sv.polygon_location.str.replace(",", "").str.replace(" m", "").str.split()
    sv["x"], sv["y"] = config.to_local(xy.str[0].astype(float), xy.str[1].astype(float)); sv = sv[sv.Date == "07/03/2021"]
out = {}
for ref in (2024, 2023, 2022, 2021):
    A = D[ref]; A = A[A.cultivar.isin(config.CULTIVARS)]; R = {}
    for y in Y:
        j = base[["Zone_Value", f"EBI_Norm_{y}"]].merge(A[["Zone_Value", f"EBI_Norm_{y}"]], on="Zone_Value", suffixes=("_2024ref", "")).dropna()
        R[f"tree_r_vs_ref2024_{y}"] = round(float(np.corrcoef(j.iloc[:, 1], j.iloc[:, 2])[0, 1]), 4)
        d = A[A[f"EBI_Norm_{y}"].notna()]; v = d[f"EBI_Norm_{y}"].values; g = d.cultivar.values
        ssb, sst, _, _ = oneway(v, g); R[f"eta2_{y}"] = round(ssb / sst, 4); R[f"orchard_mean_{y}"] = round(float(v.mean()), 4)
        res = v - pd.Series(v).groupby(g).transform("mean").values
        R[f"resid_moran_{y}"], R[f"resid_moran_p_{y}"] = [round(float(x), 4) for x in moran(res, d.x_local.values, d.y_local.values)]
    d = A[["EBI_Norm_2022", "EBI_Norm_2023"]].dropna(); t, p = stats.ttest_rel(d.iloc[:, 0], d.iloc[:, 1])
    R["paired_t_2022_2023"], R["paired_t_p_2022_2023"] = round(float(t), 3), float(p)
    L = A.reset_index().melt(id_vars=["index", "cultivar"], value_vars=[f"EBI_Norm_{y}" for y in Y], var_name="yr", value_name="ebi").dropna()
    sp = split_plot_anova(L, "index", "cultivar", "yr", "ebi"); R["splitplot_season_F_unbalanced"] = round(float(sp["within"]["F"]), 2)
    if sv is not None:
        t2 = A[A.EBI_Norm_2021.notna()].reset_index(drop=True); _, idx = cKDTree(np.c_[t2.x_local, t2.y_local]).query(np.c_[sv.x, sv.y])
        R["figS5_leaf_r"] = round(float(stats.pearsonr(sv.Leaves, t2.EBI_Norm_2021.values[idx])[0]), 3)
    out[f"ref{ref}"] = R
od = config.out_dir("stats"); json.dump(out, open(od / "reference_year_stability.json", "w"), indent=1)
pd.DataFrame(out).to_csv(od / "reference_year_stability.csv"); print(pd.DataFrame(out).to_string())
