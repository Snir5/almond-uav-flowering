"""RTK positional-accuracy statistics (paper 3.2) from the distances-only file data/rtk_match_distances.csv
(written by rtk_accuracy.py). RMSE, 2,000-resample bootstrap 95% CI (seed 42), median, maximum and matches > 3 m."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

def summarize(dist, n_boot=2000, seed=42):
    dist = np.asarray(dist, float); rng = np.random.default_rng(seed)
    bs = [np.sqrt((rng.choice(dist, len(dist)) ** 2).mean()) for _ in range(n_boot)]
    return {"n_matched": int(len(dist)), "rmse_m": round(float(np.sqrt((dist ** 2).mean())), 3),
            "rmse_ci95_m": [round(float(np.percentile(bs, 2.5)), 2), round(float(np.percentile(bs, 97.5)), 2)],
            "median_m": round(float(np.median(dist)), 3), "mean_m": round(float(dist.mean()), 3),
            "max_m": round(float(dist.max()), 3), "n_over_3m": int((dist > 3).sum()),
            "distances_over_3m": [round(float(x), 1) for x in sorted(dist[dist > 3])]}

def main():
    D = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else config.DATA_ROOT / "rtk_match_distances.csv")
    # bootstrap draws depend on the order of the distances: keep the file order (ascending distance)
    res = {f"match_{int(r)}m": summarize(g.distance_m.values) for r, g in D.groupby("search_radius_m", sort=False)}
    json.dump(res, open(config.out_dir("rtk") / "rtk_stats_from_distances.json", "w"), indent=1)
    print(json.dumps(res, indent=1))

if __name__ == "__main__":
    main()
