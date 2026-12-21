"""Supplementary Table S6 (radiometric matching parameters) and the within-season columns of Table S5, computed from the
mosaic pixels for the footprint-based ("legacy") and the refined zone offsets ("refined", used in the paper). The canopy-pixel
selection is the extraction code's own (clip_raster, POLYGON_OFFSET, zones reprojected with ZONES_OFFSET_M, band4 != 0,
zone > 0): src/ebi/apply_fixed_zones_yearly.py is exec'd up to compute_year_raw_metrics, so nothing is re-implemented there.
Within-season variant: pixel EBI (eps 256) of the season's matched pixels, scaled 0 to 1 against the season's own P1/P99
(clipped), averaged per zone. Both a raw (unmatched) and a matched pixel variant are computed; the one that reproduces
Table S5 under the legacy offsets is reported.
Writes OUTPUT_ROOT/ebi/tableS5_S6.json and OUTPUT_ROOT/ebi/within_season_tree_means_<offsets>.csv
(the "refined" file is distributed as data/within_season_tree_means.csv). Needs the mosaics and the zone raster."""
import os, sys, json, gc
import numpy as np, pandas as pd
from pathlib import Path
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, str(Path(H).parents[1])); import config
os.environ.setdefault("REFERENCE_YEAR", "2024")
src = open(f"{H}/apply_fixed_zones_yearly.py").read()
src = src[:src.index("def compute_year_raw_metrics")]
src = src.replace('os.makedirs(output_folder', 'pass  # os.makedirs(output_folder') if 'os.makedirs(output_folder' in src else src
g = {"__file__": f"{H}/apply_fixed_zones_yearly.py"}; exec(src, g)
from rasterio.warp import reproject, Resampling
from rasterio.transform import Affine
OF = json.load(open(config.DATA_ROOT / "zone_offsets.json"))
SETS = {"legacy": OF["legacy"], "refined": OF["refined"]}
OUT = config.out_dir("ebi")
EPS = g["EBI_EPS"]

def pixels(year, off):
    img, T, crs, nd = g["clip_raster"](g["mosaics"][year], polygon_offset=g["POLYGON_OFFSET"].get(year, (0.0, 0.0)))
    m = img[3]; z = np.zeros(m.shape, np.int32)
    reproject(source=g["zones_master_arr"], destination=z, src_transform=Affine.translation(*off) * g["zm_transform"],
              src_crs=g["zm_crs"], dst_transform=T, dst_crs=crs, src_nodata=g["zm_nodata"], dst_nodata=0, resampling=Resampling.nearest)
    c = (m != 0) & (z > 0)
    if len(nd) > 3 and nd[3] is not None: c &= (m != nd[3])
    out = (z[c], img[0][c].astype(np.float32), img[1][c].astype(np.float32), img[2][c].astype(np.float32))
    del img, m, z, c; gc.collect(); return out

def ebi(R, G, B):  # same formula as the extraction (lines 330-332), no winsorizing (P1/P99 scaling clips anyway)
    num = R + G + B; den = (G / (B + EPS)) * (R - B + EPS)
    return np.divide(num, den, out=np.zeros_like(num), where=den != 0)

res = {}
for name, offs in SETS.items():
    S = {}; px = {}
    for y in ("2024", "2021", "2022", "2023"):
        z, R, G, B = pixels(y, tuple(offs[y])); px[y] = (z, R, G, B)
        S[y] = dict(mR=float(R.mean()), sR=float(R.std()), mG=float(G.mean()), sG=float(G.std()), mB=float(B.mean()), sB=float(B.std()),
                    medRB=float(np.median(R - B)), n=int(len(z)))
        print(name, y, S[y], flush=True)
    r = S["2024"]; rs = (r["sR"] + r["sG"] + r["sB"]) / 3
    T6 = {}
    for y in ("2021", "2022", "2023", "2024"):
        s = S[y]; k = rs / ((s["sR"] + s["sG"] + s["sB"]) / 3)
        b = {c: r[f"m{c}"] - k * s[f"m{c}"] for c in "RGB"}
        T6[y] = {"k": round(k, 3), "bR": round(b["R"], 1), "bG": round(b["G"], 1), "bB": round(b["B"], 1), "bR_minus_bB": round(b["R"] - b["B"], 1),
                 "median_pixel_R_minus_B": round(s["medRB"], 1), "n_canopy_pixels": s["n"]}
    # within-season variants
    tm = {}
    for y in ("2021", "2022", "2023", "2024"):
        z, R, G, B = px[y]; s = S[y]; k = T6[y]["k"]
        for var in ("raw", "matched"):
            if var == "matched":
                Rm = np.clip((R - s["mR"]) * k + r["mR"], 0, None); Gm = np.clip((G - s["mG"]) * k + r["mG"], 0, None); Bm = np.clip((B - s["mB"]) * k + r["mB"], 0, None)
            else:
                Rm, Gm, Bm = R, G, B
            e = ebi(Rm, Gm, Bm)
            p1, p99 = g["sample_percentile"](e, 1), g["sample_percentile"](e, 99); v = np.clip((e - p1) / (p99 - p1), 0, 1)
            tm[f"{var}_{y}"] = pd.Series(v).groupby(z).mean()
    T = pd.DataFrame(tm); T.index.name = "Zone_Value"; T.to_csv(OUT / f"within_season_tree_means_{name}.csv")
    res[name] = {"tableS6": T6}
    del px; gc.collect()
json.dump(res, open(OUT / "tableS5_S6.json", "w"), indent=2); print(json.dumps(res, indent=1))
