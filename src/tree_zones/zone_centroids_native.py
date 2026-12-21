"""Centroids of every zone of the 2021 tree-zone raster (config.TREE_ZONES_RASTER) in its native frame, read at 4x
decimation (0.049 m, nearest). Input of estimate_2021_frame_shift.py. Tree-table X/Y = native centroid + (64.65, 42.10).
Writes OUTPUT_ROOT/tree_zones/zone_centroids_native.csv."""
import os, json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config
import numpy as np, pandas as pd, rasterio
from rasterio.enums import Resampling
OUT = str(config.out_dir("tree_zones"))
Z = str(config.TREE_ZONES_RASTER)
F = 4
with rasterio.open(Z) as s:
    H, W = s.height // F, s.width // F
    a = s.read(1, out_shape=(H, W), resampling=Resampling.nearest)
    t = s.transform * s.transform.scale(s.width / W, s.height / H)
    nod = s.nodata
v = a.ravel().astype(np.int64)
ok = (v > 0) & (v != (nod if nod is not None else -1))
rr, cc = np.divmod(np.nonzero(ok)[0], W)
lab = v[ok]
n = np.bincount(lab); sx = np.bincount(lab, weights=cc + 0.5); sy = np.bincount(lab, weights=rr + 0.5)
ids = np.nonzero(n)[0]
col = sx[ids] / n[ids]; row = sy[ids] / n[ids]
x = t.c + col * t.a; y = t.f + row * t.e
C = pd.DataFrame({"Zone_Value": ids, "x_native": x, "y_native": y, "area_m2": n[ids] * t.a * t.a})
C.to_csv(os.path.join(OUT, "zone_centroids_native.csv"), index=False)
print(len(C), "zones ->", os.path.join(OUT, "zone_centroids_native.csv"))
