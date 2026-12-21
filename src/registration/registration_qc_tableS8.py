"""Registration and mosaic QC per season (Table S8).

For each season: the registered images (<season>/Output_Work_Final/*.tif with ArcGIS .aux.xml GCP metadata), the
images that entered the mosaic (parsed from the mosaic-dataset lineage in Final_Orthomosaic_4Band.tif.xml) and the
registration log (georef_log_final.json, success/failed lists and, where recorded, the registration method).
GCP criteria: at least 10 GCPs, mean GCP shift <= 15 m, maximum GCP shift <= 40 m.
Input layout (not distributed): config.RAW_ROOT/registration_work/<season>/{Output_Work_Final/, georef_log_final.json,
Final_Orthomosaic_4Band.tif.xml}. Output: OUTPUT_ROOT/registration/registration_qc_tableS8.json
(the distributed result is data/registration_qc_tableS8.json).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
import json, os, re, glob, html, numpy as np, xml.etree.ElementTree as ET
from collections import Counter
T = str(config.RAW_ROOT / "registration_work")
# season -> (work folder, registration log, mosaic metadata), relative to T. The 2023 registration log was not retained.
seasons = {y: (y, None if y == "2023" else f"{y}/georef_log_final.json", f"{y}/Final_Orthomosaic_4Band.tif.xml")
           for y in ("2021", "2022", "2023", "2024")}
N_MIN, MEAN_MAX, MAX_MAX = 10, 15.0, 40.0

def gcp(aux):
    try:
        r = ET.parse(aux).getroot(); s = r.findall(".//SourceGCPs/Double"); t = r.findall(".//TargetGCPs/Double")
        if not s or not t: return None
        sp = [(float(s[j].text), float(s[j + 1].text)) for j in range(0, len(s), 2)]; tp = [(float(t[j].text), float(t[j + 1].text)) for j in range(0, len(t), 2)]
        sh = [np.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(sp, tp)]
        return len(sh), float(np.mean(sh)), float(np.max(sh))
    except Exception:
        return None

def summarise(names, stats):
    ok = [stats[k] for k in names if stats.get(k)]
    e = {"n_images": len(names), "with_gcp_aux": len(ok), "without_gcp_aux_or_not_in_Output_Work_Final": len(names) - len(ok)}
    if not ok: return e
    n = np.array([v[0] for v in ok]); mn = np.array([v[1] for v in ok]); mx = np.array([v[2] for v in ok])
    a, b, c = n >= N_MIN, mn <= MEAN_MAX, mx <= MAX_MAX
    e.update({f"pass_n_gcp>={N_MIN}": int(a.sum()), f"pass_mean_shift<={MEAN_MAX:g}m": int(b.sum()), f"pass_max_shift<={MAX_MAX:g}m": int(c.sum()),
              "pass_all_three": int((a & b & c).sum()),
              "n_gcp_median": float(np.median(n)), "n_gcp_p90": float(np.percentile(n, 90)),
              "mean_shift_median_m": float(np.median(mn)), "mean_shift_p90_m": float(np.percentile(mn, 90)),
              "max_shift_median_m": float(np.median(mx)), "max_shift_p90_m": float(np.percentile(mx, 90))})
    return e

out = {"criteria": {"n_gcp_min": N_MIN, "mean_shift_max_m": MEAN_MAX, "max_shift_max_m": MAX_MAX}, "seasons": {}}
for yr, (folder, logp, mosxml) in seasons.items():
    e = {}
    d = html.unescape(open(f"{T}/{mosxml}", errors="ignore").read()); s = set()
    for _, lst in re.findall(r'AddRastersToMosaicDataset (\S+) "Raster Dataset" (\S+)', d): s.update(os.path.basename(p.replace("\\", "/")) for p in lst.split(";") if p)
    owf = f"{T}/{folder}/Output_Work_Final"
    tifs = sorted(glob.glob(f"{owf}/*.tif"))
    stats = {os.path.basename(p): gcp(p + ".aux.xml") for p in tifs}
    e["in_mosaic"] = summarise(sorted(s), stats)
    e["in_mosaic"]["in_mosaic_and_in_Output_Work_Final"] = len([k for k in s if k in stats])
    e["all_Output_Work_Final"] = summarise(sorted(stats), stats)
    if logp and os.path.exists(f"{T}/{logp}"):
        L = json.load(open(f"{T}/{logp}")); lg = {"log": logp, "keys": list(L.keys()), "success": len(L["success"]), "failed": len(L["failed"])}
        if "methods" in L:
            lg["methods_all"] = dict(Counter(L["methods"].values())); lg["methods_in_mosaic"] = dict(Counter(L["methods"].get(k, "not_in_log") for k in s))
        else:
            lg["methods"] = "not recorded in this log"
        lg["in_mosaic_in_success"] = len(s & set(L["success"])); lg["in_mosaic_in_failed"] = len(s & set(L["failed"]))
        e["georef_log"] = lg
    else:
        e["georef_log"] = "no georef_log_final.json for this season"
    out["seasons"][yr] = e

json.dump(out, open(config.out_dir("registration") / "registration_qc_tableS8.json", "w"), indent=1)
print(json.dumps(out, indent=1))
