"""Sensitivity of three analysis choices that the paper fixes (docs/06_sensitivity.md):
(a) the EBI stabilization constant eps (paper: 256), recomputed with 64, 128, 512 and 1024 with the same radiometric
    matching, P1/P99 clipping and 2024-referenced P1/P99 normalization;
(b) the descriptive bright-tail cut-off of normalized EBI (paper: 0.65), against 0.60 and 0.70;
(c) the spatial weights of Moran's I (paper: binary 10 m band), against 7, 15 and 20 m bands and k = 4 and 8 nearest
    neighbours.

Tree set: the 1,376 zones of the analysis plot with a cultivar (data/trees_plot_zones.csv), as in paper_stats.py.

(a) needs the tree tables of apply_fixed_zones_yearly.py run with EBI_EPS = 64, 128, 256, 512, 1024
    (OUTPUT_ROOT/ebi/ref2024[_eps<value>]/). If they exist, the per-tree values are collected into
    OUTPUT_ROOT/sensitivity/eps_tree_ebi.csv; otherwise that table is read from DATA_ROOT/sensitivity/.
Outputs: OUTPUT_ROOT/sensitivity/{eps_sensitivity.csv, cutoff_sensitivity.csv, moran_weights_sensitivity.csv}
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats, sparse
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2])); sys.path.insert(0, str(Path(__file__).resolve().parent))
import config  # noqa: E402
from stats_utils import split_plot_anova  # noqa: E402
from paper_stats import oneway  # noqa: E402

Y = list(config.SEASONS); C3 = list(config.CULTIVARS)
EPS = [64, 128, 256, 512, 1024]
OUT = config.out_dir("sensitivity")


def band_weights(X, Yc, band):
    n = len(X); pr = cKDTree(np.c_[X, Yc]).query_pairs(band, output_type="ndarray")
    return sparse.coo_matrix((np.ones(2 * len(pr)), (np.r_[pr[:, 0], pr[:, 1]], np.r_[pr[:, 1], pr[:, 0]])),
                             shape=(n, n)).tocsr()


def knn_weights(X, Yc, k):
    n = len(X); _, idx = cKDTree(np.c_[X, Yc]).query(np.c_[X, Yc], k=k + 1)
    return sparse.coo_matrix((np.ones(n * k), (np.repeat(np.arange(n), k), idx[:, 1:].ravel())), shape=(n, n)).tocsr()


def moran_w(v, W, nperm=999, seed=42):
    z = v - v.mean(); n = len(z); S0 = W.sum(); den = z @ z
    I = n / S0 * (z @ (W @ z)) / den
    rng = np.random.default_rng(seed); c = 0
    for _ in range(nperm):
        zp = rng.permutation(z); c += (n / S0 * (zp @ (W @ zp)) / den) >= I
    return float(I), (c + 1) / (nperm + 1)


def residual(v, g):
    return v - pd.Series(v).groupby(g).transform("mean").values


def load_plot():
    M = pd.read_csv(config.DATA_ROOT / "trees_plot_zones.csv", dtype={"cultivar": str})
    return M[M.cultivar.isin(C3)].reset_index(drop=True)


def eps_tree_table(M):
    rows = []
    for e in EPS:
        tag = "" if e == 256 else f"_eps{e}"
        p = config.OUTPUT_ROOT / "ebi" / f"ref2024{tag}" / f"Master_Trees_Time_Series_Plot1_ref2024.xlsx"
        if not p.exists():
            return None
        d = pd.read_excel(p)[["Zone_Value"] + [f"EBI_Norm_{y}" for y in Y]]
        d = d[d.Zone_Value.isin(M.Zone_Value)]; d.insert(0, "eps", e); rows.append(d)
    T = pd.concat(rows)
    T.to_csv(OUT / "eps_tree_ebi.csv", index=False)
    return T


def stats_for(M, col):
    """Paper statistics for the normalized-EBI columns named col(y)."""
    R = {}
    for y in Y:
        d = M[M[col(y)].notna()]; v = d[col(y)].values; g = d.cultivar.values
        ssb, sst, F, _ = oneway(v, g)
        R[f"orchard_mean_{y}"] = v.mean(); R[f"eta2_{y}"] = ssb / sst; R[f"F_{y}"] = F
        W = band_weights(d.x_local.values, d.y_local.values, 10.0)
        R[f"resid_moran_{y}"], R[f"resid_moran_p_{y}"] = moran_w(residual(v, g), W)
        for c in C3:
            R[f"mean_{c}_{y}"] = v[g == c].mean(); R[f"bright065_{c}_{y}"] = 100 * (v[g == c] > 0.65).mean()
    for a, b in ((2021, 2022), (2022, 2023), (2023, 2024)):
        d = M[[col(a), col(b)]].dropna(); t, p = stats.ttest_rel(d.iloc[:, 0], d.iloc[:, 1])
        R[f"paired_t_{a}_{b}"] = t; R[f"paired_p_{a}_{b}"] = p
        R[f"spearman_{a}_{b}"] = stats.spearmanr(d.iloc[:, 0], d.iloc[:, 1])[0]
    cc = M.dropna(subset=[col(y) for y in Y]).copy(); cc["sid"] = np.arange(len(cc))
    L = cc.melt(id_vars=["sid", "cultivar"], value_vars=[col(y) for y in Y], var_name="yr", value_name="ebi")
    sp = split_plot_anova(L, "sid", "cultivar", "yr", "ebi"); R["splitplot_n"] = len(cc)
    for k in ("between", "within", "interaction"):
        R[f"splitplot_{k}_F"] = float(sp[k]["F"]); R[f"splitplot_{k}_p"] = float(sp[k]["p"])
    return R


def part_a(M):
    T = eps_tree_table(M)
    if T is None:
        T = pd.read_csv(config.DATA_ROOT / "sensitivity" / "eps_tree_ebi.csv")
    base = M[["Zone_Value", "cultivar", "x_local", "y_local"]]
    ref = T[T.eps == 256].set_index("Zone_Value")
    chk = M.set_index("Zone_Value")[[f"EBI_Norm_{y}" for y in Y]]
    diff = (ref[[f"EBI_Norm_{y}" for y in Y]] - chk.loc[ref.index]).abs().max().max()
    print(f"(a) eps = 256 run vs tree table: max |difference| = {diff}")
    rows = []
    for e in EPS:
        D = base.merge(T[T.eps == e].drop(columns="eps"), on="Zone_Value", how="left")
        R = {"eps": e, **stats_for(D, lambda y: f"EBI_Norm_{y}")}
        for y in Y:
            a = D[f"EBI_Norm_{y}"]; b = base[["Zone_Value"]].merge(ref[[f"EBI_Norm_{y}"]], left_on="Zone_Value",
                                                                     right_index=True, how="left")[f"EBI_Norm_{y}"]
            ok = a.notna() & b.notna()
            R[f"pearson_vs256_{y}"] = np.corrcoef(a[ok], b[ok])[0, 1]; R[f"spearman_vs256_{y}"] = stats.spearmanr(a[ok], b[ok])[0]
        rows.append(R)
    out = pd.DataFrame(rows).round(6); out.to_csv(OUT / "eps_sensitivity.csv", index=False); return out


def part_b(M):
    rows = []
    for y in Y:
        d = M[M[f"EBI_Norm_{y}"].notna()]
        for c in C3:
            v = d.loc[d.cultivar == c, f"EBI_Norm_{y}"].values
            rows.append({"season": y, "cultivar": c, "n": len(v),
                         **{f"pct_above_{t:.2f}": round(100 * (v > t).mean(), 2) for t in (0.60, 0.65, 0.70)}})
    out = pd.DataFrame(rows); out.to_csv(OUT / "cutoff_sensitivity.csv", index=False); return out


def part_c(M):
    rows = []
    specs = [("band", 7.0), ("band", 10.0), ("band", 15.0), ("band", 20.0), ("knn", 4), ("knn", 8)]
    for y in Y:
        d = M[M[f"EBI_Norm_{y}"].notna()]; v = d[f"EBI_Norm_{y}"].values; g = d.cultivar.values
        X, Yc = d.x_local.values, d.y_local.values
        for kind, par in specs:
            W = band_weights(X, Yc, par) if kind == "band" else knn_weights(X, Yc, par)
            I, p = moran_w(v, W); Ir, pr = moran_w(residual(v, g), W)
            rows.append({"season": y, "weights": f"{kind}_{par:g}", "mean_neighbours": round(W.sum() / len(v), 2),
                         "moran_raw": round(I, 4), "p_raw": p, "moran_resid": round(Ir, 4), "p_resid": pr})
    out = pd.DataFrame(rows); out.to_csv(OUT / "moran_weights_sensitivity.csv", index=False); return out


def main():
    M = load_plot()
    a = part_a(M); b = part_b(M); c = part_c(M)
    pd.set_option("display.width", 200, "display.max_columns", 40)
    print(a.T.to_string()); print(b.to_string(index=False)); print(c.to_string(index=False))
    print("written to", OUT)


if __name__ == "__main__":
    main()
