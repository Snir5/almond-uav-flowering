"""Paper Fig. 6: per-tree canopy segments coloured by cultivar in the four seasons.
The 2021 tree-zone raster is shifted into each season's mosaic with the paper's zone offsets (data/zone_offsets.json,
'refined'), clipped to the Plot A polygon and intersected with the canopy mask (band 4) of the mosaic.
Inputs: data/trees_plot_zones.csv (zone -> cultivar), config.TREE_ZONES_RASTER, config.MOSAICS and
RESTRICTED_ROOT/local_origin.json (not distributed).
Output: outputs/figures/Fig6_canopy_by_cultivar.png and fig6_log.json. Requires shapely.
The mosaics are read at 0.15 m, so GDAL uses the external overviews (Final_Orthomosaic_4Band.tif.ovr) when they sit
next to the mosaic. The paper figure was drawn with them (trees drawn: 1,363 / 1,354 / 1,346 / 1,342); without the .ovr
files up to 3 trees per season differ."""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
OUT = str(config.out_dir("figures"))
A = pd.read_csv(config.DATA_ROOT / "trees_plot_zones.csv", dtype={"cultivar": str})
YEARS = [2021, 2022, 2023, 2024]; plt.rcParams.update({"font.family": "DejaVu Sans"}); log = {}
NEWOFF = json.load(open(config.DATA_ROOT / "zone_offsets.json"))["refined"]
if True:
    import rasterio
    from rasterio.windows import from_bounds
    from rasterio.warp import reproject, Resampling
    from rasterio.features import geometry_mask
    from rasterio.transform import Affine
    from shapely.geometry import Polygon
    PC = config.plot_a_polygon_projected()   # Plot A corners, local frame -> projected (needs local_origin.json)
    POFF = {2021: (-66.15, -43.05), 2022: (0, 0), 2023: (0, 0), 2024: (0, 0)}       # Plot A polygon shift into the native 2021 mosaic frame
    ZOFF = {int(k): tuple(v) for k, v in NEWOFF.items()}
    RES = 0.15
    lut = np.zeros(70000, np.uint8)
    for z, c in zip(A.Zone_Value.astype(int), A.cultivar): lut[z] = {"UEF": 1, "53": 2, "54": 3}[c]
    def grid(path, poly):
        with rasterio.open(path) as s:
            bx = poly.bounds; win = from_bounds(*bx, transform=s.transform)
            h = int(round((bx[3] - bx[1]) / RES)); w = int(round((bx[2] - bx[0]) / RES))
            arr = s.read(4 if s.count >= 4 else 1, window=win, out_shape=(h, w), resampling=Resampling.nearest, boundless=True, fill_value=0)
            tr = s.window_transform(win) * Affine.scale(win.width / w, win.height / h)
            return arr, tr, s.crs
    zpoly = Polygon([(x + POFF[2021][0], y + POFF[2021][1]) for x, y in PC])
    with rasterio.open(config.TREE_ZONES_RASTER) as s:
        bx = zpoly.buffer(5).bounds; win = from_bounds(*bx, transform=s.transform)
        h = int(round((bx[3] - bx[1]) / 0.05)); w = int(round((bx[2] - bx[0]) / 0.05))
        Z = s.read(1, window=win, out_shape=(h, w), resampling=Resampling.nearest).astype(np.int32)
        Z[Z == 65535] = 0; TZ = s.window_transform(win) * Affine.scale(win.width / w, win.height / h); crs = s.crs
    fig, ax = plt.subplots(1, 4, figsize=(20, 8.2))
    for a, y in zip(ax, YEARS):
        poly = Polygon([(x + POFF[y][0], yy + POFF[y][1]) for x, yy in PC])
        band, tr, _ = grid(config.MOSAICS[y], poly)
        zd = np.zeros(band.shape, np.int32)
        reproject(Z, zd, src_transform=Affine.translation(*ZOFF[y]) * TZ, src_crs=crs, dst_transform=tr, dst_crs=crs,
                  src_nodata=0, dst_nodata=0, resampling=Resampling.nearest)
        inside = geometry_mask([poly], out_shape=band.shape, transform=tr, invert=True)
        code = np.where((band != 0) & (zd > 0) & inside, lut[np.clip(zd, 0, 69999)], 0)
        img = np.full(band.shape + (3,), 200, np.uint8); img[inside] = 255
        for k, col in [(1, (37, 99, 170)), (2, (214, 48, 39)), (3, (26, 150, 65))]: img[code == k] = col
        a.imshow(img); a.set_xticks([]); a.set_yticks([]); a.set_title(str(y), fontweight="bold")
        log[f"fig6_trees_{y}"] = int(len(np.unique(zd[(code > 0)])))
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=np.array(c) / 255, label=l) for c, l in [((37, 99, 170), "Um el Fahem (UEF)"), ((214, 48, 39), "Cultivar 53"), ((26, 150, 65), "Cultivar 54")]],
               loc="upper center", ncol=3, bbox_to_anchor=(0.5, 0.92), fontsize=13)
    fig.suptitle("Per-tree canopy segments colored by cultivar, Plot A (2021 to 2024)", fontsize=17, fontweight="bold", y=0.99)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.83, bottom=0.01, wspace=0.03)
    fig.savefig(os.path.join(OUT, "Fig6_canopy_by_cultivar.png"), dpi=150); plt.close()
json.dump(log, open(os.path.join(OUT, "fig6_log.json"), "w"), indent=1)
print(log)
