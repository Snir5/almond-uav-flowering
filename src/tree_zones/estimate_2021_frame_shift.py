"""Shift of the 2021 mosaic from its native georeferencing to the true frame (true = native + (dx, dy); adopted
(64.65, 42.10)), estimated two independent ways.
(1) Canopy scan: the 2,866 laboratory tree points (true frame) are moved into the 2021 native frame
    (native = true - shift) and scored by the mean canopy fraction of the 2021 mosaic (band 4, read at 0.10 m,
    1.0 m box filter); points off the mosaic are ignored. Grid +-3 m around (64.65, 42.5) and (66.15, 43.05) at 0.05 m.
    Reports the maximum and the centre of the plateau (shifts scoring >= 99.5% of the maximum).
(2) Iterative centroid matching (ICP-style, translation only): shifted zone centroids (zone_centroids_native.py, zones >= 2 m2) are paired
    with their nearest lab point when the pair is mutual and closer than 2.5 m; the shift is updated by the mean
    residual until it moves < 1 mm. Started from both seeds and from an earlier frame estimate (66.752, -2.297).
    Same with the 162 RTK trees as the target.
That earlier estimate is also scored by (1) for reference."""
import os, json, sqlite3
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config
import numpy as np, pandas as pd, rasterio
from rasterio.enums import Resampling
from rasterio.windows import from_bounds
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from pyproj import Transformer
OUT = str(config.out_dir("tree_zones"))
G = str(config.LAB_CROWNS_2023)   # laboratory 2023 crown/tree layer (GeoPackage), on request
P = str(config.MOSAICS[2021])
Y = str(config.RTK_POSITIONS_CSV)   # RTK-surveyed tree positions, on request
con = sqlite3.connect(f"file:{G}?mode=ro", uri=True)
lab = np.array([((a + b) / 2, (c + d) / 2) for a, b, c, d in con.execute('select minx,maxx,miny,maxy from "rtree_Yield_with_clustering_2023_geom"')])
con.close()
y = pd.read_csv(Y, encoding="utf-8-sig").drop_duplicates("tree_id")
tr = Transformer.from_crs("EPSG:4326", "EPSG:32636", always_xy=True)
rtk = np.c_[tr.transform(y.longitude.values, y.latitude.values)]
C = pd.read_csv(os.path.join(OUT, "zone_centroids_native.csv")); C = C[C.area_m2 >= 2]
Z = C[["x_native", "y_native"]].values
out = {}
# ---------- (1) canopy scan
RES = 0.10
with rasterio.open(P) as s:
    L, B, R_, T = s.bounds.left, s.bounds.bottom, s.bounds.right, s.bounds.top
    W = int(round((R_ - L) / RES)); H = int(round((T - B) / RES))
    a = s.read(4, out_shape=(H, W), resampling=Resampling.average).astype(np.float32)
    foot = s.read(1, out_shape=(H, W), resampling=Resampling.nearest)
a = a / a.max(); a = ndi.uniform_filter(a, size=int(round(1.0 / RES))); a[foot == 0] = np.nan
def canopy(dx, dy):
    x = lab[:, 0] - dx; yy = lab[:, 1] - dy
    c = np.floor((x - L) / RES).astype(int); r = np.floor((T - yy) / RES).astype(int)
    ok = (c >= 0) & (c < W) & (r >= 0) & (r < H)
    v = np.full(len(x), np.nan); v[ok] = a[r[ok], c[ok]]
    on = ~np.isnan(v)
    return float(np.nanmean(v)), int(on.sum()), float((v[on] < 0.05).mean())
xs = np.round(np.arange(61.5, 69.3001, 0.05), 2); ys = np.round(np.arange(39.5, 46.1001, 0.05), 2)
S = np.array([[canopy(dx, dy)[0] for dx in xs] for dy in ys])
np.save(os.path.join(OUT, "frame_shift_canopy_grid.npy"), S)
i, j = np.unravel_index(np.nanargmax(S), S.shape)
pl = S >= 0.995 * S[i, j]; YY, XX = np.meshgrid(ys, xs, indexing="ij")
out["canopy"] = {"max": {"dx": float(xs[j]), "dy": float(ys[i]), "score": float(S[i, j])},
                 "plateau_995_centre": {"dx": float(XX[pl].mean()), "dy": float(YY[pl].mean()), "n_cells": int(pl.sum()),
                                        "dx_range": [float(XX[pl].min()), float(XX[pl].max())], "dy_range": [float(YY[pl].min()), float(YY[pl].max())]}}
for nm, sh in {"seed_64.65_42.5": (64.65, 42.5), "seed_66.15_43.05": (66.15, 43.05), "earlier_66.752_-2.297": (66.752, -2.297)}.items():
    sc, n, nc = canopy(*sh); out["canopy"][nm] = {"score": sc, "n_on_mosaic": n, "share_no_canopy": nc}
print(json.dumps(out, indent=1), flush=True)
# ---------- (2) ICP
def icp(target, start, maxd=2.5):
    KT = cKDTree(target); sh = np.array(start, float)
    for it in range(100):
        Zs = Z + sh; d, k = KT.query(Zs); back = cKDTree(Zs).query(target[k])[1]
        m = (d <= maxd) & (back == np.arange(len(Zs)))
        res = target[k[m]] - Zs[m]; step = res.mean(0); sh = sh + step
        if np.hypot(*step) < 1e-3: break
    Zs = Z + sh; d, k = KT.query(Zs); back = cKDTree(Zs).query(target[k])[1]
    m = (d <= maxd) & (back == np.arange(len(Zs))); res = target[k[m]] - Zs[m]
    return {"start": list(start), "dx": round(float(sh[0]), 3), "dy": round(float(sh[1]), 3), "iterations": it + 1, "n_pairs": int(m.sum()),
            "rmse_m": float(np.sqrt((d[m] ** 2).mean())), "median_m": float(np.median(d[m])),
            "se_dx": float(res[:, 0].std(ddof=1) / np.sqrt(m.sum())), "se_dy": float(res[:, 1].std(ddof=1) / np.sqrt(m.sum()))}
out["icp_lab"] = [icp(lab, s) for s in [(64.65, 42.5), (66.15, 43.05), (66.752, -2.297)]]
out["icp_rtk"] = [icp(rtk, s) for s in [(64.65, 42.5), (66.15, 43.05), (66.752, -2.297)]]
print(json.dumps({k: out[k] for k in ["icp_lab", "icp_rtk"]}, indent=1))
json.dump(out, open(os.path.join(OUT, "frame_shift_2021.json"), "w"), indent=2)
