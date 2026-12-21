"""Draw the explanatory figures of docs/ from the files in data/ only. Writes docs/figures/*.png (small, 110 dpi).
Usage: python docs/make_doc_figures.py"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import config  # noqa: E402

D = config.DATA_ROOT
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
Y = ["2021", "2022", "2023", "2024"]
CC = {"54": "#2E8B57", "UEF": "#3A6FB7", "53": "#C0392B"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 110, "savefig.bbox": "tight"})


def save(fig, name):
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)
    print("wrote", name)


def jload(p):
    return json.load(open(p))


# ---------------- Stage 1: climate ----------------
cs = pd.read_csv(D / "climate_seasonal.csv")
f, ax = plt.subplots(1, 4, figsize=(9.5, 2.3))
for a, (col, lab) in zip(ax, [("Chill_Portions", "Chill Portions\n(1 Nov to flight)"),
                              ("CP_15Oct_28Feb", "Chill Portions\n(15 Oct to 28 Feb)"),
                              ("Chill_Hours_15Oct_28Feb", "Chill Hours\n(15 Oct to 28 Feb)"),
                              ("GDD_Jan_Feb", "GDD, base 4.5 C\n(1 Jan to 28 Feb)")]):
    a.bar(cs.season.astype(str), cs[col], color="#7f8c8d")
    for x, v in zip(cs.season.astype(str), cs[col]):
        a.text(x, v, f"{v:g}", ha="center", va="bottom", fontsize=7)
    a.set_title(lab, fontsize=8)
f.suptitle("Seasonal chilling and heat accumulation at the station (data/climate_seasonal.csv)", fontsize=9, y=1.08)
save(f, "climate_seasonal")

# ---------------- Stage 2: segmentation ----------------
ev = jload(D / "segmentation" / "test_set_evaluation.json")
f, ax = plt.subplots(1, 3, figsize=(10, 2.6))
th = sorted(ev["by_iou_threshold"], key=float)
for k, c in [("precision", "#3A6FB7"), ("recall", "#E07B00"), ("f1", "#333")]:
    ax[0].plot([float(t) for t in th], [ev["by_iou_threshold"][t][k] for t in th], "-o", ms=3, color=c, label=k)
ax[0].set_xlabel("IoU matching threshold"); ax[0].set_ylabel("score"); ax[0].legend(frameon=False)
ax[0].set_title("(a) Instance scores vs matching IoU")
ws = ev["watershed_sensitivity"]; md = sorted(ws, key=int)
ax[1].plot([int(m) for m in md], [ws[m]["splits"] for m in md], "-o", ms=3, label="split reference crowns")
ax[1].plot([int(m) for m in md], [ws[m]["merges"] for m in md], "-o", ms=3, label="merged predictions")
a2 = ax[1].twinx(); a2.plot([int(m) for m in md], [ws[m]["f1"] for m in md], "--s", ms=3, color="#333", label="F1")
a2.set_ylabel("F1"); a2.spines["top"].set_visible(False)
ax[1].axvline(25, color="#999", ls=":"); ax[1].set_xlabel("minimum marker separation (px, 1024 output)")
ax[1].set_ylabel("count (18 images)"); ax[1].legend(frameon=False, fontsize=7, loc="center right"); a2.legend(frameon=False, fontsize=7, loc="lower right")
ax[1].set_title("(b) Watershed marker separation")
ts = ev["threshold_sweep"]; tt = sorted(ts, key=float)
ax[2].plot([float(t) for t in tt], [ts[t]["dice"] for t in tt], "-o", ms=3, label="semantic Dice")
ax[2].plot([float(t) for t in tt], [ts[t]["f1"] for t in tt], "-o", ms=3, label="instance F1")
ax[2].set_ylim(0.88, 0.95); ax[2].set_xlabel("canopy probability threshold"); ax[2].legend(frameon=False)
ax[2].set_title("(c) Probability threshold")
f.tight_layout(); save(f, "segmentation_sensitivity")

pdg = jload(D / "segmentation" / "preprocessing_diagnostic.json")["summary"]
variants = ["raw", "white_balance", "gamma", "clahe", "full_pipeline", "production_stochastic"]
cams = [("DSC", "Sony (2021, dormant), n=8"), ("DJI", "DJI (2023-2024), n=7"), ("IMG", "Canon (2022), n=3")]
f, a = plt.subplots(figsize=(7.5, 2.6)); w = 0.25
for i, (c, lab) in enumerate(cams):
    a.bar(np.arange(len(variants)) + (i - 1) * w, [pdg[v][c]["mean_dice"] for v in variants], w, label=lab)
a.set_xticks(range(len(variants)), ["raw", "Gray World\nonly", "adaptive\ngamma only", "CLAHE\nonly", "full chain", "production\n(probabilistic)"])
a.set_ylim(0.88, 0.92); a.set_ylabel("mean semantic Dice"); a.legend(frameon=False, fontsize=7, ncol=3, loc="upper center")
a.set_title("Preprocessing steps vs Dice on the 18 test images, by camera")
save(f, "preprocessing_diagnostic")

rep = jload(D / "segmentation" / "inference_repeatability_summary.json")["per_season"]
ss = list(rep)
f, ax = plt.subplots(1, 3, figsize=(9, 2.3))
ax[0].bar(ss, [rep[s]["mask_IoU_median"] for s in ss], color="#3A6FB7"); ax[0].set_ylim(0.9, 1)
ax[0].set_title("canopy-mask IoU vs deterministic\n(median of 100 runs)")
ax[1].bar(ss, [rep[s]["rel_abs_count_diff_pct_median"] for s in ss], color="#E07B00"); ax[1].set_title("crown count change, median %")
ax[2].bar(ss, [100 * rep[s]["rel_abs_dEBI_p95"] for s in ss], color="#2E8B57"); ax[2].set_title("crown EBI relative change, p95 %")
for a in ax: a.tick_params(axis="x", labelsize=7)
f.suptitle("Probabilistic inference steps: 80 benchmark images x 5 runs", y=1.08, fontsize=9)
save(f, "inference_repeatability")

tr = pd.read_csv(D / "timing" / "timing_results.csv")
st = ["read_s", "preprocess_s", "inference_s", "watershed_filter_s", "geotiff_s"]
m = tr.groupby("season")[st].mean()
f, a = plt.subplots(figsize=(6, 2.6)); bot = np.zeros(len(m))
for s in st:
    a.bar(m.index, m[s], bottom=bot, label=s.replace("_s", "")); bot += m[s].values
for x, v in zip(m.index, bot): a.text(x, v + 0.03, f"{v:.2f} s", ha="center", fontsize=7)
a.set_ylabel("mean seconds per image"); a.legend(frameon=False, fontsize=7, ncol=3, loc="upper right")
a.set_title("Stage 2 processing time per image (Apple M3, 20 images per season)")
save(f, "timing")

# ---------------- Stage 3: registration and positions ----------------
rq = jload(D / "registration_qc_tableS8.json")["seasons"]
rows = []
for y in Y:
    e = rq[y]; g = e["georef_log"]
    sub = g["success"] + g["failed"] if isinstance(g, dict) else np.nan
    reg = g["success"] if isinstance(g, dict) else np.nan
    rows.append((y, sub, reg, e["in_mosaic"]["n_images"], e["in_mosaic"].get("pass_all_three", np.nan)))
r = pd.DataFrame(rows, columns=["season", "submitted", "registered", "in mosaic", "mosaic images meeting all GCP criteria"])
f, a = plt.subplots(figsize=(7, 2.6)); w = 0.2
for i, c in enumerate(r.columns[1:]):
    a.bar(np.arange(4) + (i - 1.5) * w, r[c].fillna(0), w, label=c)
    for x, v in zip(np.arange(4) + (i - 1.5) * w, r[c]):
        a.text(x, (0 if np.isnan(v) else v) + 15, "n/r" if np.isnan(v) else f"{int(v)}", ha="center", fontsize=6, rotation=90)
a.set_xticks(range(4), Y); a.set_ylabel("images"); a.set_ylim(0, 1500); a.legend(frameon=False, fontsize=7, loc="upper left")
a.set_title("Registration and mosaic QC (Table S8; n/r = not recorded)")
save(f, "registration_qc")

rd = pd.read_csv(D / "rtk_match_distances.csv")
f, ax = plt.subplots(1, 2, figsize=(8, 2.5))
for a, rad in zip(ax, [8, 3]):
    d = rd[rd.search_radius_m == rad].distance_m
    a.hist(d, bins=np.arange(0, rad + 0.25, 0.25), color="#3A6FB7")
    rmse = np.sqrt((d ** 2).mean())
    a.set_title(f"{rad} m search radius: n = {len(d)}, RMSE = {rmse:.2f} m, median = {d.median():.2f} m", fontsize=8)
    a.set_xlabel("distance RTK tree to tree-zone centroid (m)")
    if rad == 8: a.axvline(3, color="#999", ls=":")
ax[0].set_ylabel("trees")
save(f, "rtk_distances")

# ---------------- Stage 4: radiometry and normalization ----------------
s6 = pd.read_csv(D / "radiometric_matching_tableS6.csv")
f, ax = plt.subplots(1, 3, figsize=(9, 2.3))
ax[0].bar(s6.season.astype(str), s6.k, color="#7f8c8d"); ax[0].set_title("shared contrast factor k")
ax[1].bar(s6.season.astype(str), s6.bR_minus_bB, color="#C0392B"); ax[1].axhline(0, color="k", lw=0.6); ax[1].set_title("offset bR - bB (DN)")
ax[2].bar(s6.season.astype(str), s6.median_pixel_R_minus_B, color="#3A6FB7"); ax[2].set_title("median canopy R - B before matching (DN)\n(compare epsilon = 256)")
f.suptitle("Radiometric matching to the 2024 reference (Table S6)", y=1.1, fontsize=9)
save(f, "radiometric_matching")

ps_path = config.OUTPUT_ROOT / "stats" / "paper_stats.json"
ps = jload(ps_path) if ps_path.exists() else None
t = pd.read_csv(D / "trees_plot_zones.csv", dtype={"cultivar": str})
wm = pd.read_csv(D / "within_season_tree_means.csv")

# ---------------- Stage 6: statistics ----------------
f, ax = plt.subplots(1, 2, figsize=(8, 2.6))
bsd, wsd, eta = [], [], []
for y in Y:
    v = t.dropna(subset=["EBI_Norm_" + y]); x = v["EBI_Norm_" + y]
    sst = ((x - x.mean()) ** 2).sum(); ssb = sum(len(g) * (g.mean() - x.mean()) ** 2 for _, g in v.groupby("cultivar")["EBI_Norm_" + y])
    eta.append(ssb / sst); bsd.append(np.sqrt(ssb / len(x))); wsd.append(np.sqrt((sst - ssb) / len(x)))
ax[0].plot(Y, bsd, "-o", label="between-cultivar SD"); ax[0].plot(Y, wsd, "-o", label="within-cultivar SD")
ax[0].legend(frameon=False); ax[0].set_title("(a) Variance partition of normalized EBI")
for c in ["54", "UEF", "53"]:
    ax[1].plot(Y, [t.loc[t.cultivar == c, "EBI_Norm_" + y].mean() for y in Y], "-o", color=CC[c], label=c)
ax[1].legend(frameon=False); ax[1].set_title("(b) Cultivar means converge (eta2 " + ", ".join(f"{e:.3f}" for e in eta) + ")", fontsize=8)
save(f, "variance_partition")

f, ax = plt.subplots(1, 3, figsize=(9, 2.8))
for a, (y1, y2) in zip(ax, [("2021", "2022"), ("2022", "2023"), ("2023", "2024")]):
    v = t.dropna(subset=["EBI_Norm_" + y1, "EBI_Norm_" + y2])
    rho = stats.spearmanr(v["EBI_Norm_" + y1], v["EBI_Norm_" + y2]).correlation
    for c in ["54", "UEF", "53"]:
        s = v[v.cultivar == c]; a.scatter(s["EBI_Norm_" + y1], s["EBI_Norm_" + y2], s=2, color=CC[c], alpha=0.5, label=c)
    a.set_xlabel(f"normalized EBI {y1}"); a.set_ylabel(f"normalized EBI {y2}")
    a.set_title(f"{y1} vs {y2}: Spearman rho = {rho:.2f}, n = {len(v)}", fontsize=8)
ax[0].legend(frameon=False, markerscale=4)
f.tight_layout(); save(f, "interannual_persistence")

if ps:
    f, a = plt.subplots(figsize=(5, 2.5)); w = 0.35
    a.bar(np.arange(4) - w / 2, [ps[f"T8_moran_raw_{y}"] for y in Y], w, label="raw normalized EBI")
    a.bar(np.arange(4) + w / 2, [ps[f"T8_moran_resid_{y}"] for y in Y], w, label="residual after cultivar means")
    a.set_xticks(range(4), Y); a.set_ylabel("global Moran's I (10 m band)"); a.legend(frameon=False, fontsize=7)
    a.set_title("Spatial autocorrelation (Table 8; p = 0.001 all, 999 permutations)", fontsize=8)
    save(f, "moran")

    f, ax = plt.subplots(1, 3, figsize=(9, 2.4))
    for a, (k1, k2, lab) in zip(ax, [("T7_orchard_mean_{}", "S5_within_matched_mean_{}", "orchard mean"),
                                     ("T7_eta2_{}", "S5_within_matched_eta2_{}", "eta2 (cultivar)"),
                                     ("T8_moran_resid_{}", "S5_within_matched_moran_resid_{}", "residual Moran's I")]):
        a.plot(Y, [ps.get(k1.format(y), np.nan) for y in Y], "-o", label="2024-referenced")
        a.plot(Y, [ps.get(k2.format(y), np.nan) for y in Y], "--s", label="within-season 0 to 1")
        a.set_title(lab)
    ax[0].legend(frameon=False, fontsize=7)
    f.suptitle("Normalization sensitivity (Table S5)", y=1.06, fontsize=9)
    save(f, "normalization_sensitivity")
else:
    print("run src/analysis/paper_stats.py first for moran.png and normalization_sensitivity.png")

rs = config.OUTPUT_ROOT / "stats" / "reference_year_stability.csv"
if rs.exists():
    r = pd.read_csv(rs, index_col=0)
    refs = ["ref2021", "ref2022", "ref2023", "ref2024"]
    f, ax = plt.subplots(1, 4, figsize=(11, 2.4))
    for a, (key, lab) in zip(ax, [("tree_r_vs_ref2024_{}", "tree-level r with 2024-referenced"),
                                  ("eta2_{}", "eta2 (cultivar)"), ("resid_moran_{}", "residual Moran's I"),
                                  ("orchard_mean_{}", "orchard-mean EBI")]):
        for ref in refs:
            a.plot(Y, [r.loc[key.format(y), ref] for y in Y], "-o", ms=3, label=ref.replace("ref", "reference "))
        a.set_title(lab, fontsize=8)
    ax[0].legend(frameon=False, fontsize=6)
    f.suptitle("Stability to the radiometric reference season (all 1,498 zones; Section 4.6)", y=1.08, fontsize=9)
    save(f, "reference_year_stability")
else:
    print("run src/analysis/reference_year_stability.py first for reference_year_stability.png")

sd = D / "sensitivity"
if (sd / "eps_sensitivity.csv").exists():
    e = pd.read_csv(sd / "eps_sensitivity.csv"); cut = pd.read_csv(sd / "cutoff_sensitivity.csv")
    mw = pd.read_csv(sd / "moran_weights_sensitivity.csv")
    f, ax = plt.subplots(1, 4, figsize=(14, 2.9))
    for y in Y:
        ax[0].plot(e.eps, e[f"eta2_{y}"], "-o", ms=3, label=str(y))
        ax[1].plot(e.eps, e[f"resid_moran_{y}"], "-o", ms=3, label=str(y))
    for a, t in zip(ax[:2], ["(a) cultivar eta2 vs eps", "(a) residual Moran's I vs eps"]):
        a.set_xscale("log", base=2); a.set_xticks(e.eps); a.set_xticklabels(e.eps); a.axvline(256, c="grey", lw=0.6, ls=":")
        a.set_title(t, fontsize=8)
    ax[0].legend(frameon=False, fontsize=6)
    for c, mk, col in zip(["UEF", "53", "54"], "osd", ["tab:blue", "tab:orange", "tab:green"]):
        for t, ls in zip(("0.60", "0.65", "0.70"), (":", "-", "--")):
            v = cut[cut.cultivar.astype(str) == c].set_index("season")[f"pct_above_{t}"]
            ax[2].plot(v.index, v.values, ls=ls, marker=mk, ms=3, color=col, label=c if t == "0.65" else None)
    ax[2].set_title("(b) % above 0.60 (dot), 0.65, 0.70 (dash)", fontsize=8); ax[2].legend(frameon=False, fontsize=6)
    for wname in mw.weights.unique():
        v = mw[mw.weights == wname]; ax[3].plot(v.season, v.moran_resid, "-o", ms=3, label=wname.replace("_", " "))
    ax[3].set_title("(c) residual Moran's I by weights", fontsize=8); ax[3].legend(frameon=False, fontsize=6, ncol=2)
    ax[3].set_ylim(0, None)
    for a in ax[2:]:
        a.set_xticks([2021, 2022, 2023, 2024])
    save(f, "sensitivity_eps_cutoff_moran")
