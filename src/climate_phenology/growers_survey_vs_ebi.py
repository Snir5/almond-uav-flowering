"""Growers' phenology survey vs UAV EBI (paper 2.6.4 and 3.5): open-flower coverage interpolated to the UAV flight date
for each cultivar-season (cultivars UEF and 53; 2022 to 2024 from the growers' bud-and-bloom survey, 2021 from the
tree-level survey), correlated with cultivar-mean normalized EBI (r = +0.10, p = 0.83, n = 7).

Needs (RESTRICTED_ROOT, available on request):
  growers_phenology/Kadma_Phenology_by_CultivarDate_2022_2024.csv   (Year, Date, Cultivar, Mean_Percent_Open)
  phenology_survey_2021_20trees.csv
Writes OUTPUT_ROOT/stats/growers_survey_vs_ebi.json and OUTPUT_ROOT/figures/Phenology_Flight_Timing.png."""
import csv, json, sys
from datetime import datetime
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

CCOL = {"53": "#2E75B6", "UEF": "#C0392B"}
FLIGHT = {2021: 66, 2022: 61, 2023: 60, 2024: 60}   # 7 Mar 2021, 2 Mar 2022, 1 Mar 2023, 29 Feb 2024
FLIGHT_LBL = {2021: "Mar 7", 2022: "Mar 2", 2023: "Mar 1", 2024: "Feb 29"}
M = pd.read_csv(config.DATA_ROOT / "trees_plot_zones.csv", dtype={"cultivar": str})
ebimean = {y: {c: float(M.loc[M.cultivar == c, f"EBI_Norm_{y}"].mean()) for c in ["53", "UEF"]} for y in config.SEASONS}

def doy(s): return datetime.strptime(s, "%d/%m/%Y").timetuple().tm_yday
def norm_c(c): return "UEF" if ("UEF" in c or "Um" in c) else c
curve = {}
for r in csv.DictReader(open(config.GROWERS_SURVEY_DIR / "Kadma_Phenology_by_CultivarDate_2022_2024.csv", encoding="utf-8-sig")):
    c = norm_c(r["Cultivar"])
    if c in ("53", "UEF"): curve.setdefault((int(r["Year"]), c), []).append((doy(r["Date"]), float(r["Mean_Percent_Open"])))
p21 = {}
for r in csv.DictReader(open(config.SURVEY_2021_CSV, encoding="utf-8-sig")):
    c = "53" if "53" in r["Cultivar"] else "UEF"; p21.setdefault((c, doy(r["Date"])), []).append(float(r["Flowers"]))
for (c, d), v in p21.items(): curve.setdefault((2021, c), []).append((d, float(np.mean(v))))

rows = []
fig, axes = plt.subplots(2, 2, figsize=(14, 9))
for ax, y in zip(axes.ravel(), config.SEASONS):
    for c in ["53", "UEF"]:
        if (y, c) not in curve: continue
        pts = sorted(curve[(y, c)]); xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        ax.plot(xs, ys, "o-", color=CCOL[c], lw=2, ms=5, label=c)
        po = float(np.interp(FLIGHT[y], xs, ys)); rows.append((y, c, round(po, 1), round(ebimean[y][c], 3)))
        ax.plot(FLIGHT[y], po, "s", color=CCOL[c], ms=11, mec="k")
    ax.axvline(FLIGHT[y], color="k", ls="--", lw=1.5); ax.text(FLIGHT[y] + 0.5, 5, f"UAV flight\n{FLIGHT_LBL[y]}", fontsize=8.5)
    ax.set_title(f"{y} (flight DOY {FLIGHT[y]})", fontweight="bold"); ax.set_xlabel("day of year"); ax.set_ylabel("% bloom open (field)")
    ax.set_ylim(-3, 105); ax.grid(alpha=.3); ax.legend(title="cultivar", fontsize=8)
fig.tight_layout(); fig.savefig(config.out_dir("figures") / "Phenology_Flight_Timing.png", dpi=140, bbox_inches="tight")
po = np.array([r[2] for r in rows]); eb = np.array([r[3] for r in rows])
r_, p_ = stats.pearsonr(po, eb)
out = {"flight_doy": FLIGHT, "rows": [{"year": r[0], "cultivar": r[1], "pct_open_at_flight": r[2], "mean_EBI": r[3]} for r in rows],
       "r": round(float(r_), 3), "p": float(p_), "n": len(rows)}
json.dump(out, open(config.out_dir("stats") / "growers_survey_vs_ebi.json", "w"), indent=1); print({k: out[k] for k in ("r", "p", "n")})
