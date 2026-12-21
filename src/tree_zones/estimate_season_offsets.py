"""Per-season placement of the tree-zone raster (paper 2.5.4 and 3.2): refined ZONES_OFFSET_M by cross-correlating the
laboratory 2023 crown-polygon map with each season's canopy mask (search +-3 m around the footprint-based value).
New ZONES_OFFSET_M[s] = placement_adopted[s] + (64.65, 42.10) (data/zone_offsets.json, "refined"); 2021 is fixed at (0, 0).
Seeds (true frame, EPSG:32636):
  LAB : centroids of the lab 2023 crown polygons (Yield_with_clustering_2023.gpkg) whose centroid lies inside the Plot 1
        polygon (PLOT1_COORDS of the extraction scripts, true frame).
  HYB : LAB + the centroids of the fixed-frame 2021-layer zones (root_xyfix_allzones Master_Trees_Extended X/Y) with
        cultivar 54 (the lab layer has no 54 rows) that have no LAB seed within 2.5 m.
Band 4 is read with nearest resampling at 0.05 m (average resampling honours the 2021 nodata = 0 and turns the 2021 mask into all-ones), then averaged to 0.10 m.
Placement: offset c_s such that mosaic_s coordinate = true + c_s. Legacy (implied by ZONES_OFFSET_M and the adopted
  2021 shift true = 2021 native + (64.65, 42.10)): c_s = ZONES_OFFSET_M[s] - (64.65, 42.10).
  Re-estimated per season on the season's own band 4 (canopy mask) read at 0.10 m, two ways:
  (1) point score as in estimate_2021_frame_shift.py: mean 1 m box canopy fraction at the LAB seeds, grid +-3 m around the legacy value, 0.05 m
      step; maximum and centre of the >= 99.5% plateau;
  (2) crown-polygon cross-correlation: LAB crown polygons rasterised at 0.10 m (true frame) correlated with the
      season canopy (FFT, zero-mean), peak within +-3 m of legacy, refined by a 2-D parabola. Sharper than (1).
Writes OUTPUT_ROOT/tree_zones/B1_seeds_*.csv, season_offsets_placement.json and the cross-correlation surfaces."""
import os, json, sqlite3, struct
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config
import numpy as np, pandas as pd, rasterio
from rasterio.enums import Resampling
from rasterio.features import rasterize
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.signal import fftconvolve
from shapely import wkb
from shapely.geometry import Polygon, Point
OUT = str(config.out_dir("tree_zones"))
G = str(config.LAB_CROWNS_2023)   # laboratory 2023 crown polygons (GeoPackage), on request
MOS = {str(y): str(p) for y, p in config.MOSAICS.items()}
PLOT1 = Polygon(config.plot_a_polygon_projected())   # Plot A, local frame -> projected (needs local_origin.json)
ZO = {"2021": (0.0, 0.0), "2022": (65.20, 42.65), "2023": (66.15, 43.05), "2024": (65.45, 42.70)}
SH21 = (64.65, 42.10)
LEG = {s: (round(ZO[s][0] - SH21[0], 3), round(ZO[s][1] - SH21[1], 3)) for s in ZO}


def gpkg_geom(blob):
    flags = blob[3]; env = (flags >> 1) & 7; n = {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[env]
    return wkb.loads(bytes(blob[8 + n:]))


con = sqlite3.connect(f"file:{G}?mode=ro", uri=True)
rows = con.execute('select fid, Row, Plot, cultivar, geom from "Yield_with_clustering_2023"').fetchall(); con.close()
L = []
for fid, row, plot, cult, g in rows:
    geo = gpkg_geom(g); c = geo.centroid
    L.append({"lab_fid": fid, "lab_Row": row, "lab_Plot": plot, "lab_cultivar": cult, "x": c.x, "y": c.y,
              "area_m2": geo.area, "geom": geo, "in_plot1": PLOT1.contains(c)})
L = pd.DataFrame(L)
lab = L[L.in_plot1].reset_index(drop=True)
rep = {"lab_crowns_total": len(L), "lab_in_plot1": len(lab), "lab_in_plot1_by_Plot": lab.lab_Plot.value_counts().to_dict(),
       "lab_in_plot1_by_cultivar": lab.lab_cultivar.astype(str).value_counts().to_dict(),
       "legacy_offsets_true_to_mosaic": LEG}
M = pd.read_csv(config.DATA_ROOT / "reference_year" / "allzones_EBI_Norm_ref2024.csv", dtype={"cultivar": str})
m54 = M[M.cultivar.astype(str) == "54"].copy()
m54["X_UTM"], m54["Y_UTM"] = config.to_projected(m54.x_local, m54.y_local)   # lab crowns are in the projected frame
d54, _ = cKDTree(lab[["x", "y"]].values).query(m54[["X_UTM", "Y_UTM"]].values)
add = m54[d54 > 2.5]
rep["zones54_total"] = len(m54); rep["zones54_added_to_HYB"] = len(add); rep["zones54_with_lab_seed_within_2p5m"] = int((d54 <= 2.5).sum())
S_lab = lab[["lab_fid", "lab_Row", "lab_Plot", "lab_cultivar", "x", "y", "area_m2"]].copy(); S_lab["source"] = "lab"
S_add = pd.DataFrame({"lab_fid": np.nan, "lab_Row": np.nan, "lab_Plot": None, "lab_cultivar": None, "x": add.X_UTM.values,
                      "y": add.Y_UTM.values, "area_m2": np.nan, "source": "layer2021_54", "zone2021": add.Zone_Value.values})
S_lab.to_csv(f"{OUT}/B1_seeds_LAB.csv", index=False)
pd.concat([S_lab, S_add], ignore_index=True).to_csv(f"{OUT}/B1_seeds_HYB.csv", index=False)
print(json.dumps(rep, indent=1), flush=True)

RES = 0.10
pts = lab[["x", "y"]].values
xmin, ymin, xmax, ymax = PLOT1.buffer(8).bounds
Wt, Ht = int((xmax - xmin) / RES), int((ymax - ymin) / RES)
tt = rasterio.transform.from_origin(xmin, ymax, RES, RES)
crowns = rasterize([(g, 1) for g in lab.geom], out_shape=(Ht, Wt), transform=tt, dtype="uint8").astype(np.float32)
rep["placement"] = {}
for s, path in MOS.items():
    lx, ly = LEG[s]
    with rasterio.open(path) as src:
        # season canopy on a 0.10 m grid aligned to the true-frame crown grid shifted by the legacy offset (+-4 m margin)
        win_t = rasterio.transform.from_origin(xmin + lx - 4, ymax + ly + 4, RES, RES)
        Hs, Ws = Ht + 80, Wt + 80
        a = np.zeros((Hs, Ws), np.float32); f1 = np.zeros((Hs, Ws), np.uint8)
        from rasterio.warp import reproject
        from rasterio.windows import from_bounds
        bl, bb, br, bt = xmin + lx - 6, ymin + ly - 6, xmax + lx + 6, ymax + ly + 6
        w = from_bounds(bl, bb, br, bt, src.transform).round_offsets().round_lengths()
        oh, ow = int(w.height * src.res[1] / 0.05), int(w.width * src.res[0] / 0.05)
        b4 = src.read(4, window=w, out_shape=(oh, ow), resampling=Resampling.nearest, boundless=True, fill_value=0).astype(np.float32)
        b1 = src.read(1, window=w, out_shape=(oh, ow), resampling=Resampling.nearest, boundless=True, fill_value=0)
        wt = src.window_transform(w) * rasterio.Affine.scale(w.width / ow, w.height / oh)
        reproject(b4, a, src_transform=wt, src_crs=src.crs, dst_transform=win_t, dst_crs=src.crs, resampling=Resampling.average)
        reproject(b1, f1, src_transform=wt, src_crs=src.crs, dst_transform=win_t, dst_crs=src.crs, resampling=Resampling.nearest)
    a = a / max(float(a.max()), 1e-9)
    foot = f1 > 0
    # (1) point score
    ab = ndi.uniform_filter(a, size=10); ab[~foot] = np.nan
    def score(cx, cy):
        X = pts[:, 0] + cx; Y = pts[:, 1] + cy
        c = np.floor((X - (xmin + lx - 4)) / RES).astype(int); r = np.floor(((ymax + ly + 4) - Y) / RES).astype(int)
        ok = (c >= 0) & (c < Ws) & (r >= 0) & (r < Hs); v = np.full(len(X), np.nan); v[ok] = ab[r[ok], c[ok]]
        return np.nanmean(v), int(np.isfinite(v).sum())
    gx = np.round(np.arange(lx - 3, lx + 3.0001, 0.05), 3); gy = np.round(np.arange(ly - 3, ly + 3.0001, 0.05), 3)
    Sg = np.array([[score(cx, cy)[0] for cx in gx] for cy in gy])
    i, j = np.unravel_index(np.nanargmax(Sg), Sg.shape); pl = Sg >= 0.995 * Sg[i, j]; YY, XX = np.meshgrid(gy, gx, indexing="ij")
    # (2) crown-polygon cross-correlation; canopy array origin is the crown origin + legacy - 4 m
    A = a.copy(); A[~foot] = np.nan; mu = np.nanmean(A); A = np.where(foot, A - mu, 0).astype(np.float32)
    C = crowns - crowns.mean()
    xc = fftconvolve(A, C[::-1, ::-1], mode="valid")  # shape (81, 81): lag k -> crowns at canopy offset k
    ki, kj = np.unravel_index(np.argmax(xc), xc.shape)
    def para(m, i0, j0):
        di = dj = 0.0
        if 0 < i0 < m.shape[0] - 1:
            d = m[i0 - 1, j0] - 2 * m[i0, j0] + m[i0 + 1, j0]; di = 0.5 * (m[i0 - 1, j0] - m[i0 + 1, j0]) / d if d != 0 else 0
        if 0 < j0 < m.shape[1] - 1:
            d = m[i0, j0 - 1] - 2 * m[i0, j0] + m[i0, j0 + 1]; dj = 0.5 * (m[i0, j0 - 1] - m[i0, j0 + 1]) / d if d != 0 else 0
        return di, dj
    di, dj = para(xc, ki, kj)
    # lag (ki, kj): crowns pixel (r, c) aligns with canopy pixel (r + ki, c + kj); canopy x = crown x + lx - 4 + kj*RES
    cx_x = lx - 4 + (kj + dj) * RES; cy_x = ly + 4 - (ki + di) * RES
    # canopy fraction of the season inside the shifted crowns at the xcorr optimum, and at legacy
    def crown_frac(cx, cy):
        return score(cx, cy)
    rep["placement"][s] = {"legacy": [lx, ly], "legacy_point_score": score(lx, ly)[0],
                           "point_max": [float(gx[j]), float(gy[i])], "point_max_score": float(Sg[i, j]),
                           "point_plateau_centre": [float(XX[pl].mean()), float(YY[pl].mean())],
                           "point_plateau_range_x": [float(XX[pl].min()), float(XX[pl].max())],
                           "point_plateau_range_y": [float(YY[pl].min()), float(YY[pl].max())],
                           "xcorr_peak": [round(float(cx_x), 3), round(float(cy_x), 3)], "xcorr_point_score": score(cx_x, cy_x)[0],
                           "n_seeds_on_mosaic": score(lx, ly)[1],
                           "xcorr_minus_legacy_m": [round(float(cx_x - lx), 3), round(float(cy_x - ly), 3)]}
    np.save(f"{OUT}/B1_xcorr_{s}.npy", xc)
    print(s, json.dumps(rep["placement"][s]), flush=True)
json.dump(rep, open(f"{OUT}/season_offsets_placement.json", "w"), indent=2, default=float)
