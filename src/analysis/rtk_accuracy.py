"""Positional accuracy of the 2021 reference tree layer against RTK-GNSS tree positions (paper 2.5.5 and 3.2).

Method: one record per surveyed tree (duplicates removed), WGS 84 -> projected -> local frame, greedy one-to-one matching in ascending
order of distance within an 8 m radius (and, as a sensitivity check, within 3 m), against the centroids of ALL tree
zones of the 2021 reference layer (data/reference_layer_zone_centroids_allzones.csv; rows adjacent to the analysis plot
are included because part of the surveyed trees lie outside the plot). RMSE with a 2,000-resample bootstrap 95% CI
(seed 42).

Needs the RTK survey (RESTRICTED_ROOT/rtk_tree_positions.csv: tree_id, latitude, longitude) and the local-frame origin
(RESTRICTED_ROOT/local_origin.json), available on request.
Writes OUTPUT_ROOT/rtk/rtk_match_distances.csv (distances only) and rtk_accuracy.json.
Without the survey file, run rtk_stats_from_distances.py on data/rtk_match_distances.csv instead.
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from pyproj import Transformer
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config
from rtk_stats_from_distances import summarize

def greedy(xe, yn, me, mn, radius):
    d = np.hypot(xe[:, None] - me[None, :], yn[:, None] - mn[None, :])
    I, J = np.where(d <= radius); used_t, used_m, out = set(), set(), {}
    for k in np.argsort(d[I, J]):
        i, j = I[k], J[k]
        if i in used_t or j in used_m: continue
        used_t.add(i); used_m.add(j); out[i] = (j, d[i, j])
    return out

def main():
    rtk = pd.read_csv(config.RTK_POSITIONS_CSV, encoding="utf-8-sig").drop_duplicates("tree_id").reset_index(drop=True)
    xe, yn = Transformer.from_crs("EPSG:4326", f"EPSG:{config.CRS_EPSG}", always_xy=True).transform(rtk.longitude.values, rtk.latitude.values)
    xe, yn = config.to_local(np.asarray(xe), np.asarray(yn))   # into the local frame of the distributed tables
    Z = pd.read_csv(config.DATA_ROOT / "reference_layer_zone_centroids_allzones.csv")
    rows, res = [], {"n_surveyed": int(len(rtk))}
    for radius in (8.0, 3.0):
        m = greedy(np.asarray(xe), np.asarray(yn), Z.x_local.values, Z.y_local.values, radius)
        d = np.array(sorted(v[1] for v in m.values()))
        rows += [{"search_radius_m": radius, "distance_m": round(float(x), 6)} for x in d]
        res[f"match_{int(radius)}m"] = summarize(d)
    od = config.out_dir("rtk")
    pd.DataFrame(rows).to_csv(od / "rtk_match_distances.csv", index=False)
    json.dump(res, open(od / "rtk_accuracy.json", "w"), indent=1)
    print(json.dumps(res, indent=1))

if __name__ == "__main__":
    main()
