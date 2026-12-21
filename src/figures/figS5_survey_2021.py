"""Supplementary Fig. S5 and the 2021 tree-level validation (paper 2.6.4 and 3.5): leaf-stage share of scored tips on
7 March 2021 (UAV flight) against normalized EBI 2021 for the 20 surveyed trees (r = -0.80, p < 0.001).

Join: each surveyed tree is matched to the nearest tree zone (all zones of the 2021 reference layer) that has a 2021
EBI value, in the local frame (nearest-coordinate join; the survey positions are moved into it with
RESTRICTED_ROOT/local_origin.json).
Needs RESTRICTED_ROOT/phenology_survey_2021_20trees.csv (tree-level survey, available on request) and
DATA_ROOT/reference_year/allzones_EBI_Norm_ref2024.csv.
Writes OUTPUT_ROOT/figures/Fig_S5.png and OUTPUT_ROOT/stats/figS5_survey_2021.json."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

sv = pd.read_csv(config.SURVEY_2021_CSV)
xy = sv.polygon_location.str.replace(",", "").str.replace(" m", "").str.split()
sv["x"], sv["y"] = config.to_local(xy.str[0].astype(float), xy.str[1].astype(float))  # survey positions are projected
A = pd.read_csv(config.DATA_ROOT / "reference_year" / "allzones_EBI_Norm_ref2024.csv")
t2 = A[A.EBI_Norm_2021.notna()].reset_index(drop=True)
g = sv[sv.Date == "07/03/2021"].copy()
_, idx = cKDTree(np.c_[t2.x_local, t2.y_local]).query(np.c_[g.x, g.y]); g["ebi"] = t2.EBI_Norm_2021.values[idx]
r, p = stats.pearsonr(g.Leaves, g.ebi)
rf, pf = stats.pearsonr(g.Flowers, g.ebi)
res = {"r": round(float(r), 3), "p": float(p), "n": int(len(g)), "r_open_flowers": round(float(rf), 3), "p_open_flowers": float(pf)}
json.dump(res, open(config.out_dir("stats") / "figS5_survey_2021.json", "w"), indent=1); print(res)

plt.rcParams["font.family"] = "DejaVu Sans"
fig, (a, b) = plt.subplots(1, 2, figsize=(7.4, 2.77), dpi=600, gridspec_kw=dict(width_ratios=[1, 1.15]))
dates = ["03/02/2021", "15/02/2021", "07/03/2021"]; labs = ["3 Feb", "15 Feb", "7 Mar\n(UAV flight)"]
cols = [("Green tips", "#8fc06a"), ("Pink tip", "#e39ac0"), ("Leaves", "#2e8b57"), ("Flowers", "#d9a441")]
m = sv.groupby("Date")[[c for c, _ in cols]].mean().loc[dates]
bot = np.zeros(3)
for c, cc in cols:
    a.bar(range(3), m[c].values, 0.55, bottom=bot, color=cc, edgecolor="white", lw=0.8, label=c); bot += m[c].values
a.bar(range(3), 100 - bot, 0.55, bottom=bot, color="#e1e5ea", edgecolor="white", lw=0.8, label="Dormant or unscored")
a.set_xticks(range(3)); a.set_xticklabels(labs, fontsize=7); a.set_ylim(0, 100); a.set_ylabel("Mean share of scored tips (%)", fontsize=7)
a.tick_params(labelsize=7); [a.spines[s].set_visible(False) for s in ["top", "right"]]
a.text(-0.02, 1.04, "(a)", transform=a.transAxes, fontsize=8)
h, l = a.get_legend_handles_labels()
a.legend(h[:5], l[:5], ncol=3, fontsize=5.5, frameon=False, loc="upper left", bbox_to_anchor=(-0.15, -0.25))
for c, cc, lab in [("UEF", "#2f6fba", "UEF"), ("53", "#c0392b", "Cultivar 53")]:
    s = g.Cultivar.astype(str).str.replace("var_", "") == c
    b.scatter(g.Leaves[s], g.ebi[s], s=14, color=cc, edgecolor="white", lw=0.4, label=lab, zorder=3)
k, c0 = np.polyfit(g.Leaves, g.ebi, 1); xx = np.array([0, g.Leaves.max()])
b.plot(xx, c0 + k * xx, "--", color="#444", lw=0.9)
b.text(0.98, 0.95, f"r = \u2212{abs(r):.2f}, p < 0.001\nn = {len(g)}", transform=b.transAxes, ha="right", va="top", fontsize=6.5)
b.set_xlabel("Leaf-stage share of scored tips on 7 Mar (%)", fontsize=7); b.set_ylabel("Normalized EBI, 2021", fontsize=7)
b.tick_params(labelsize=7); b.grid(alpha=0.3, lw=0.5); [b.spines[s].set_visible(False) for s in ["top", "right"]]
b.legend(fontsize=6.5, frameon=False, loc="lower left"); b.text(-0.02, 1.04, "(b)", transform=b.transAxes, fontsize=8)
fig.tight_layout(); fig.savefig(config.out_dir("figures") / "Fig_S5.png", dpi=600)
