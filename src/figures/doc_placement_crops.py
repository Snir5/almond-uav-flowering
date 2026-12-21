"""Placement check of the persistent tree zones on each season's mosaic (docs/03, Section 2.5.4).
Zone centroids of the 2021 reference layer are drawn on 30 m crops of each mosaic with the refined offsets (cyan) and,
for 2022 to 2024, with the footprint-based offsets (red x). Axes are local metres from the crop centre.
Inputs: data/reference_layer_zone_centroids_allzones.csv, data/zone_offsets.json, config.MOSAICS and RESTRICTED_ROOT/local_origin.json (not distributed).
Output: docs/figures/placement_crops.jpg"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.windows import from_bounds
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import config  # noqa: E402

OF = json.load(open(config.DATA_ROOT / "zone_offsets.json"))
OLD, NEW, SH = OF["legacy"], OF["refined"], OF["native_to_true_frame_2021"]
C = pd.read_csv(config.DATA_ROOT / "reference_layer_zone_centroids_allzones.csv")
CX, CY = config.to_projected(C.x_local, C.y_local)     # projected frame of the mosaics (needs local_origin.json)
xn, yn = CX - SH[0], CY - SH[1]                        # native frame of the 2021 zone raster
CROPS = [config.to_projected(180, 300), config.to_projected(260, 200)]   # crop centres (local frame -> true frame)
h = 15
fig, ax = plt.subplots(len(CROPS), 4, figsize=(13, 6.8))
for j, s in enumerate(["2021", "2022", "2023", "2024"]):
    with rasterio.open(config.MOSAICS[int(s)]) as src:
        for i, (tx, ty) in enumerate(CROPS):
            nx, ny = tx - SH[0], ty - SH[1]
            ox, oy = NEW[s]; cx, cy = nx + ox, ny + oy
            w = from_bounds(cx - h, cy - h, cx + h, cy + h, src.transform)
            img = src.read([1, 2, 3], window=w, out_shape=(3, 400, 400), resampling=Resampling.bilinear,
                           boundless=True, fill_value=255)
            a = ax[i, j]; a.imshow(np.moveaxis(img, 0, -1), extent=(-h, h, -h, h))
            sel = (np.abs(xn - nx) < h + 3) & (np.abs(yn - ny) < h + 3)
            a.scatter(xn[sel] - nx, yn[sel] - ny, s=18, c="cyan", edgecolor="k", lw=0.5, label="refined offsets")
            if s != "2021":
                dx, dy = OLD[s][0] - ox, OLD[s][1] - oy
                a.scatter(xn[sel] - nx + dx, yn[sel] - ny + dy, s=10, c="red", marker="x", label="footprint-based")
            a.set_xlim(-h, h); a.set_ylim(-h, h); a.set_xticks([]); a.set_yticks([])
            a.set_title(f"{s}, crop {i + 1}", fontsize=8)
            if i == 0 and j == 1:
                a.legend(loc="lower left", fontsize=7)
fig.suptitle("2021 tree-zone centroids on each season's mosaic (30 m crops)", fontsize=10)
fig.tight_layout()
out = ROOT / "docs" / "figures" / "placement_crops.jpg"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=90, pil_kwargs={"quality": 85})
print("wrote", out)
