"""Stage 3, quality filtering of registered images by their GCP metadata (paper 2.5.3, Supplementary Table S4).

Reads the ArcGIS .aux.xml of every registered image GeoTIFF (Register Raster writes the source and target GCPs there)
and keeps an image when it has at least 10 GCPs, a mean GCP shift of at most 15 m and a maximum GCP shift of at most
40 m. Writes the accepted and rejected image lists. The image-extent criterion of Table S4 (<= 1.5 x median) is
declared (MAX_SIZE_FACTOR) but, as in the original filter, not applied here; Table S8 reports that it could not be
reconstructed. Plain Python, no arcpy needed.

Usage: python src/registration/step3a_gcp_quality_filter.py <folder with registered .tif and .tif.aux.xml>
Output: OUTPUT_ROOT/registration/gcp_filter_<folder name>.json
"""
import json
import os
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config  # noqa: E402

MIN_GCPS = 10          # minimum number of GCPs
MAX_MEAN_SHIFT = 15.0  # maximum mean GCP shift (m)
MAX_MAX_SHIFT = 40.0   # maximum single GCP shift (m)
MAX_SIZE_FACTOR = 1.5  # image extent relative to the median (declared, not applied)


def analyze_aux(aux_path):
    """Number of GCPs, mean and maximum source-to-target shift (m) from an ArcGIS .aux.xml."""
    try:
        root = ET.parse(aux_path).getroot()
        s = root.findall(".//SourceGCPs/Double"); t = root.findall(".//TargetGCPs/Double")
        if not s or not t:
            return 0, 999.0, 999.0
        src = [(float(s[j].text), float(s[j + 1].text)) for j in range(0, len(s), 2)]
        tgt = [(float(t[j].text), float(t[j + 1].text)) for j in range(0, len(t), 2)]
        sh = [np.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(src, tgt)]
        return len(sh), float(np.mean(sh)), float(np.max(sh))
    except (ET.ParseError, OSError, ValueError):
        return 0, 999.0, 999.0


def main(folder):
    files = sorted(f for f in os.listdir(folder) if f.endswith(".tif"))
    good, bad = [], {}
    for name in files:
        aux = os.path.join(folder, name + ".aux.xml")
        if not os.path.exists(aux):
            bad[name] = "no metadata"; continue
        n, mean_s, max_s = analyze_aux(aux)
        if n < MIN_GCPS:
            bad[name] = f"{n} GCPs"
        elif mean_s > MAX_MEAN_SHIFT or max_s > MAX_MAX_SHIFT:
            bad[name] = f"shift mean {mean_s:.1f} m, max {max_s:.1f} m"
        else:
            good.append(name)
    out = config.out_dir("registration") / f"gcp_filter_{Path(folder).name}.json"
    json.dump({"criteria": {"min_gcps": MIN_GCPS, "max_mean_shift_m": MAX_MEAN_SHIFT, "max_max_shift_m": MAX_MAX_SHIFT},
               "n_images": len(files), "n_accepted": len(good), "accepted": good, "rejected": bad},
              open(out, "w"), indent=1)
    print(f"{len(good)} of {len(files)} images accepted; written {out}")


if __name__ == "__main__":
    main(sys.argv[1])
