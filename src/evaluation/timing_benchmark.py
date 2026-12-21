"""
Stage 2 processing-time benchmark (paper 2.4.6 and 3.2): 20 original images per season, one warm-up image, timed from
image reading to GeoTIFF export on an Apple M3 laptop (24 GB). The production code in src/segmentation is imported.

Reproduces predict_pipeline.predict_folder() / predict_on_image() step by step, with a timer around each step:
  read        cv2.imread + BGR->RGB                              (as in predict_on_image)
  preprocess  get_val_test_transform(): Gray World, adaptive gamma, adaptive CLAHE (full resolution),
              then Resize 1024, Equalize/CLAHE/Sharpen (p=0.5/0.5/0.4), ImageNet normalise, to tensor, .to(device)
  inference   UNet++ (EfficientNet-B3), epoch-17 checkpoint, sigmoid, .cpu() (forces MPS sync), threshold 0.5
  watershed   adaptive_instance_split() on the 1024 mask + nearest-neighbour resize of labels to full size
  overlay     overlay_instances_on_image() + cv2.imwrite of the JPG + shutil.copystat  (production does this too)
  geotiff     EXIF GPS -> UTM, 4-band stack, save_geotiff_optimized() (LZW)
Device selection copies main.py: cuda if available, else mps, else cpu. Threshold 0.5 (main.py default).
"""
import os, sys, time, json, shutil, resource, threading, platform, subprocess, statistics, csv
os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"   # same as main.py

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
CODE_DIR = str(Path(__file__).resolve().parents[1] / "segmentation")
sys.path.insert(0, CODE_DIR)

import numpy as np
import cv2
import torch
import psutil

from data import get_val_test_transform
from postprocess import adaptive_instance_split, overlay_instances_on_image
from predict_pipeline import (load_trained_model, extract_exif_dict, gps_exif_to_latlonalt,
                              latlon_to_utm, save_geotiff_optimized)

OUT = str(config.out_dir("timing"))
MODEL_PATH = str(config.MODEL_PATH)
# folders of original survey images per flight date (not distributed). 20 frames per season are taken evenly
# from the name-sorted folder; the frames used in the paper are listed in data/timing/timing_results.csv
SRC = str(config.SURVEY_IMAGES_DIR)
SEASONS = {
    "2021-03-07": f"{SRC}/2021-03-07",
    "2022-03-02": f"{SRC}/2022-03-02",
    "2023-03-01": f"{SRC}/2023-03-01",
    "2024-02-29": f"{SRC}/2024-02-29",
}
N_PER_SEASON = 20
THRESH = 0.5


class RSSSampler:
    """Samples process RSS every 10 ms to get the per-image peak."""
    def __init__(self):
        self.p = psutil.Process(); self.peak = 0; self._run = False
    def _loop(self):
        while self._run:
            self.peak = max(self.peak, self.p.memory_info().rss); time.sleep(0.01)
    def start(self):
        self.peak = self.p.memory_info().rss; self._run = True
        self.t = threading.Thread(target=self._loop, daemon=True); self.t.start()
    def stop(self):
        self._run = False; self.t.join(); self.peak = max(self.peak, self.p.memory_info().rss)
        return self.peak


def sync(device):
    if device.type == "mps": torch.mps.synchronize()


def process_one(img_path, model, device, transform, photos_dir, rasters_dir):
    t = {}
    sync(device); t0 = time.perf_counter()

    a = time.perf_counter()
    image = cv2.imread(img_path)
    img_rgb = cv2.cvtColor(image, cv2.COLOR_BGR2RGB)
    t["read_s"] = time.perf_counter() - a

    a = time.perf_counter()
    aug = transform(image=img_rgb)
    image_t = aug["image"].unsqueeze(0).to(device)
    sync(device)
    t["preprocess_s"] = time.perf_counter() - a

    a = time.perf_counter()
    with torch.no_grad():
        logits = model(image_t)
        prob = torch.sigmoid(logits)[0, 0].cpu().numpy()
        pred_mask = (prob > THRESH).astype("uint8")
    t["inference_s"] = time.perf_counter() - a
    mps_alloc = torch.mps.driver_allocated_memory() if device.type == "mps" else None

    a = time.perf_counter()
    labels = adaptive_instance_split(pred_mask)
    if labels.shape != img_rgb.shape[:2]:
        labels = cv2.resize(labels.astype(np.float32), (img_rgb.shape[1], img_rgb.shape[0]),
                            interpolation=cv2.INTER_NEAREST).astype(np.uint32)
    t["watershed_filter_s"] = time.perf_counter() - a
    n_trees = int(len(np.unique(labels)) - 1)

    fname = os.path.basename(img_path)
    a = time.perf_counter()
    overlay = overlay_instances_on_image(img_rgb, labels)
    cv2.imwrite(os.path.join(photos_dir, fname), cv2.cvtColor(overlay, cv2.COLOR_RGB2BGR))
    shutil.copystat(img_path, os.path.join(photos_dir, fname))
    t["overlay_jpg_s"] = time.perf_counter() - a

    a = time.perf_counter()
    binary_mask = (labels > 0).astype(np.uint8)
    layers = np.dstack([img_rgb, binary_mask])
    exif = extract_exif_dict(img_path)
    utm_e, utm_n = 0.0, 0.0
    if exif:
        lat, lon, alt = gps_exif_to_latlonalt(exif)
        if lat and lon:
            utm_e, utm_n = latlon_to_utm(lat, lon)
    tif = os.path.join(rasters_dir, os.path.splitext(fname)[0] + ".tif")
    save_geotiff_optimized(layers, tif, utm_e, utm_n)
    t["geotiff_s"] = time.perf_counter() - a

    t["total_s"] = time.perf_counter() - t0
    t["total_excl_overlay_s"] = t["total_s"] - t["overlay_jpg_s"]
    return t, n_trees, img_rgb.shape, mps_alloc, os.path.getsize(tif), (utm_e != 0.0)


def summarise(vals):
    return {"n": len(vals), "mean_s": statistics.mean(vals), "median_s": statistics.median(vals),
            "sd_s": statistics.stdev(vals) if len(vals) > 1 else 0.0,
            "min_s": min(vals), "max_s": max(vals),
            "minutes_per_1000_images_mean": statistics.mean(vals) * 1000 / 60}


def main():
    device_str = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
    device = torch.device(device_str)
    inputs_dir = os.path.join(OUT, "input_images")
    photos_dir = os.path.join(OUT, "outputs", "photos"); rasters_dir = os.path.join(OUT, "outputs", "rasters")
    for d in (inputs_dir, photos_dir, rasters_dir): os.makedirs(d, exist_ok=True)

    # Select 20 per season, evenly spread (every Nth file, sorted by name = capture order), copy to internal SSD
    selection = []
    warmup = None
    for season, folder in SEASONS.items():
        files = sorted(f for f in os.listdir(folder) if f.lower().endswith((".jpg", ".jpeg")) and not f.startswith("._"))
        step = len(files) / N_PER_SEASON
        idx = [int(step * i + step / 2) for i in range(N_PER_SEASON)]
        dst_dir = os.path.join(inputs_dir, season); os.makedirs(dst_dir, exist_ok=True)
        for i in idx:
            dst = os.path.join(dst_dir, files[i])
            if not os.path.exists(dst): shutil.copy2(os.path.join(folder, files[i]), dst)
            selection.append((season, files[i], i, len(files), dst))
        if warmup is None:
            warmup = os.path.join(dst_dir, "_warmup_" + files[0])
            if not os.path.exists(warmup): shutil.copy2(os.path.join(folder, files[0]), warmup)

    t_load = time.perf_counter()
    model = load_trained_model(MODEL_PATH, device)
    t_load = time.perf_counter() - t_load
    transform = get_val_test_transform()

    wu_dir = os.path.join(OUT, "outputs", "warmup"); os.makedirs(wu_dir, exist_ok=True)
    wt, *_ = process_one(warmup, model, device, transform, wu_dir, wu_dir)
    print(f"warm-up {os.path.basename(warmup)}: {wt['total_s']:.2f} s (excluded)", flush=True)

    sampler = RSSSampler()
    rows = []
    t_all = time.perf_counter()
    for season, fname, src_idx, n_src, path in selection:
        sampler.start()
        t, n_trees, shape, mps_alloc, tif_bytes, has_gps = process_one(path, model, device, transform,
                                                                        photos_dir, rasters_dir)
        peak = sampler.stop()
        import PIL.Image
        cam = (PIL.Image.open(path).getexif().get(272) or "").strip()
        row = {"season": season, "file": fname, "source_index": src_idx, "source_n": n_src, "camera": cam,
               "width_px": shape[1], "height_px": shape[0], "megapixels": shape[0] * shape[1] / 1e6,
               **{k: round(v, 4) for k, v in t.items()},
               "n_instances": n_trees, "gps_found": has_gps, "geotiff_MB": round(tif_bytes / 1e6, 1),
               "rss_peak_GB": round(peak / 1e9, 3),
               "mps_driver_alloc_GB": round(mps_alloc / 1e9, 3) if mps_alloc is not None else None}
        rows.append(row)
        print(f"{season} {fname} {shape[1]}x{shape[0]} total {t['total_s']:.2f} s", flush=True)
    t_all = time.perf_counter() - t_all

    with open(os.path.join(OUT, "timing_results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    stages = ["read_s", "preprocess_s", "inference_s", "watershed_filter_s", "overlay_jpg_s", "geotiff_s",
              "total_s", "total_excl_overlay_s"]
    def block(rs):
        return {s: summarise([r[s] for r in rs]) for s in stages}
    per_season = {}
    for season in SEASONS:
        rs = [r for r in rows if r["season"] == season]
        per_season[season] = {"camera": rs[0]["camera"],
                              "dimensions_px": sorted({f'{r["width_px"]}x{r["height_px"]}' for r in rs}),
                              "stages": block(rs),
                              "rss_peak_GB_max": max(r["rss_peak_GB"] for r in rs),
                              "mean_instances_per_image": statistics.mean(r["n_instances"] for r in rs)}

    def sh(cmd): return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()
    summary = {
        "what": "Stage 2 per-image processing time, production code (src/segmentation/predict_pipeline.py, data.py, postprocess.py), "
                "images processed one at a time, batch size 1, wall clock (time.perf_counter, MPS synchronised).",
        "checkpoint": {"file": os.path.basename(MODEL_PATH), "epoch": 17},
        "hardware": {"chip": sh("sysctl -n machdep.cpu.brand_string"),
                     "ram_GB": int(sh("sysctl -n hw.memsize")) / 2**30,
                     "macOS": platform.mac_ver()[0]},
        "software": {"python": platform.python_version(), "torch": torch.__version__, "device": device_str},
        "model_load_s_excluded": round(t_load, 2),
        "warmup_excluded": {"file": os.path.basename(warmup), "total_s": round(wt["total_s"], 2)},
        "n_images_timed": len(rows),
        "wall_clock_all_timed_images_s": round(t_all, 1),
        "overall": block(rows),
        "per_season": per_season,
        "peak_memory": {
            "ru_maxrss_GB_process_lifetime": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9, 3),
            "psutil_rss_peak_GB_max_over_images": max(r["rss_peak_GB"] for r in rows),
            "mps_driver_allocated_GB_max": max((r["mps_driver_alloc_GB"] or 0) for r in rows),
            "note": "macOS ru_maxrss is in bytes. RSS sampled every 10 ms. On Apple Silicon, GPU (MPS) memory is unified memory "
                    "and is reported separately by torch.mps.driver_allocated_memory().",
        },
        "image_dimensions_per_camera": {per_season[s]["camera"]: per_season[s]["dimensions_px"] for s in SEASONS},
        "notes": [
            "Inputs were copied from an external drive to the internal SSD before timing, so read time is local-disk read + JPEG decode.",
            "'total_s' includes the overlay JPG that production also writes; 'total_excl_overlay_s' is the stage list in the paper "
            "(read, preprocessing, inference, watershed and filtering, GeoTIFF export).",
            "get_val_test_transform() includes random Equalize (p=0.5), CLAHE (p=0.5) and Sharpen (p=0.4) at inference, as in production.",
        ],
    }
    with open(os.path.join(OUT, "timing_summary.json"), "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print(json.dumps(summary["overall"]["total_s"], indent=2))


if __name__ == "__main__":
    main()
