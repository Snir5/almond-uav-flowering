"""
Inference repeatability check (paper 2.4.4: the probabilistic Equalize, CLAHE and Sharpen steps at inference).
The production code in src/segmentation is imported, not modified.

For each of the 80 benchmark images (the timing benchmark inputs, 20 per season):
  - deterministic transform: production get_val_test_transform() minus its three random steps
    (Equalize p0.5, CLAHE 3.0 p0.5, Sharpen p0.4) = adaptive colour, Resize 1024, Normalize, ToTensor
    (same as TRANSFORM in src/evaluation/test_set_evaluation.py); run twice (second run = device noise floor);
  - production transform get_val_test_transform(), 5 runs per image. The Compose is seeded ONCE (seed 20261219) and the
    stream then advances run to run. Re-seeding before every run was rejected: in albumentations 2.0.8 set_random_seed()
    gives every transform the same first draw, so Equalize, CLAHE and Sharpen fire all together or not at all.
Each run: epoch-17 checkpoint, sigmoid, threshold 0.5, adaptive_instance_split() (production watershed + filters) on the
1024 mask, labels resized to full size with INTER_NEAREST (as predict_on_image).
Crown EBI from ORIGINAL full-resolution RGB: EBI = (R+G+B) / ((G/(B+256)) * (R-B+256)), DN 0-255, raw, per-pixel then
crown mean (src/ebi/apply_fixed_zones_yearly.py formula, no radiometric matching, no winsorizing).
Crown matching at 1024: each deterministic crown -> stochastic crown with largest overlap, matched if IoU >= 0.5.
"""
import os, sys, json, csv, glob, statistics
os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2])); import config
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "segmentation"))
import numpy as np, cv2, torch
import albumentations as A
from data import get_val_test_transform
from postprocess import adaptive_instance_split
from predict_pipeline import load_trained_model

OUT = str(config.out_dir("segmentation", "inference_repeatability"))
# written by src/evaluation/timing_benchmark.py (copies of the 80 benchmark images)
IMG_ROOT = os.path.join(str(config.out_dir("timing")), "input_images")
MODEL_PATH = str(config.MODEL_PATH)
SEEDS = [1, 2, 3, 4, 5]   # run index within image
BASE_SEED = 20261219
THRESH = 0.5
EPS = 256.0
RANDOM_TYPES = (A.Equalize, A.CLAHE, A.Sharpen)


def build_transforms():
    prod = get_val_test_transform()
    names = [type(t).__name__ for t in prod.transforms]
    det = A.Compose([t for t in prod.transforms if not isinstance(t, RANDOM_TYPES)])
    stoch = A.Compose(list(prod.transforms), save_applied_params=True)
    return prod, det, stoch, names


def run(img_rgb, model, device, tf):
    aug = tf(image=img_rgb)
    x = aug["image"].unsqueeze(0).to(device)
    with torch.no_grad():
        prob = torch.sigmoid(model(x))[0, 0].cpu().numpy()
    raw = (prob > THRESH).astype("uint8")
    lab = adaptive_instance_split(raw).astype(np.int32)
    applied = [k for k in aug.get("applied_transforms", [])] if isinstance(aug, dict) else []
    return raw, lab, prob, aug


def iou(a, b):
    u = np.logical_or(a, b).sum()
    return float(np.logical_and(a, b).sum() / u) if u else 1.0


def crown_ebi(lab_full, ebi_full, n):
    idx = lab_full.ravel()
    cnt = np.bincount(idx, minlength=n + 1).astype(np.float64)
    s = np.bincount(idx, weights=ebi_full.ravel(), minlength=n + 1)
    m = np.full(n + 1, np.nan); ok = cnt > 0; m[ok] = s[ok] / cnt[ok]
    return m


def match(det_lab, st_lab):
    """deterministic crown id -> (stochastic id or 0, IoU)"""
    nd, ns = int(det_lab.max()), int(st_lab.max())
    a = det_lab.ravel().astype(np.int64); b = st_lab.ravel().astype(np.int64)
    inter = np.bincount(a * (ns + 1) + b, minlength=(nd + 1) * (ns + 1)).reshape(nd + 1, ns + 1)
    area_d = inter.sum(1); area_s = inter.sum(0)
    out = {}
    for i in range(1, nd + 1):
        if area_d[i] == 0: continue
        row = inter[i, 1:]
        if row.max() == 0: out[i] = (0, 0.0); continue
        j = int(row.argmax()) + 1
        u = area_d[i] + area_s[j] - inter[i, j]
        out[i] = (j, float(inter[i, j] / u))
    return out


def main():
    device = torch.device("cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu"))
    model = load_trained_model(MODEL_PATH, device)
    prod, det_tf, st_tf, names = build_transforms()
    st_tf.set_random_seed(BASE_SEED)
    print("production transforms:", names, flush=True)
    print("deterministic transforms:", [type(t).__name__ for t in det_tf.transforms], flush=True)

    images = []
    for season in sorted(os.listdir(IMG_ROOT)):
        d = os.path.join(IMG_ROOT, season)
        if not os.path.isdir(d): continue
        for f in sorted(os.listdir(d)):
            if f.lower().endswith((".jpg", ".jpeg")) and not f.startswith(("_warmup_", "._")):
                images.append((season, os.path.join(d, f)))
    print(len(images), "images", flush=True)

    run_rows, crown_rows, img_rows = [], [], []
    for k, (season, path) in enumerate(images):
        bgr = cv2.imread(path); rgb = cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB); H, W = rgb.shape[:2]
        f = rgb.astype(np.float32); R, G, B = f[..., 0], f[..., 1], f[..., 2]
        den = (G / (B + EPS)) * (R - B + EPS)
        ebi = np.divide(R + G + B, den, out=np.zeros_like(den), where=den != 0)
        del f, R, G, B, den

        d_raw, d_lab, d_prob, _ = run(rgb, model, device, det_tf)
        d2_raw, d2_lab, d2_prob, _ = run(rgb, model, device, det_tf)
        nd = int(d_lab.max())
        d_full = cv2.resize(d_lab.astype(np.float32), (W, H), interpolation=cv2.INTER_NEAREST).astype(np.int32)
        d_ebi = crown_ebi(d_full, ebi, nd)
        d_mask = d_lab > 0
        noise = {"det_repeat_rawmask_IoU": iou(d_raw > 0, d2_raw > 0), "det_repeat_maxabs_prob": float(np.abs(d_prob - d2_prob).max()),
                 "det_repeat_labels_identical": bool(np.array_equal(d_lab, d2_lab))}

        per_run = []
        for s in SEEDS:
            s_raw, s_lab, s_prob, aug = run(rgb, model, device, st_tf)
            applied = [t[0] if isinstance(t, (list, tuple)) else str(t) for t in aug.get("applied_transforms", [])]
            fired = [n for n in ("Equalize", "CLAHE", "Sharpen") if any(n == a for a in applied)]
            ns = int(s_lab.max())
            s_mask = s_lab > 0
            m = match(d_lab, s_lab)
            s_full = cv2.resize(s_lab.astype(np.float32), (W, H), interpolation=cv2.INTER_NEAREST).astype(np.int32)
            s_ebi = crown_ebi(s_full, ebi, ns)
            n_match, dabs, drel = 0, [], []
            for i, (j, ci) in m.items():
                ok = ci >= 0.5 and j > 0
                row = {"season": season, "file": os.path.basename(path), "seed": s, "det_crown": i,
                       "det_area_px1024": int((d_lab == i).sum()), "stoch_crown": j if ok else 0, "crown_IoU": round(ci, 4),
                       "matched": ok, "det_EBI": d_ebi[i]}
                if ok:
                    n_match += 1
                    da = float(s_ebi[j] - d_ebi[i]); dabs.append(abs(da)); drel.append(abs(da) / abs(d_ebi[i]))
                    row.update({"stoch_EBI": s_ebi[j], "dEBI": da, "rel_abs_dEBI": abs(da) / abs(d_ebi[i])})
                crown_rows.append(row)
            nm = len(m)
            r = {"season": season, "file": os.path.basename(path), "seed": s, "random_ops_fired": "+".join(fired) or "none",
                 "raw_mask_IoU": iou(d_raw > 0, s_raw > 0),
                 "mask_IoU": iou(d_mask, s_mask),
                 "pixel_disagreement_pct": float((d_mask != s_mask).mean() * 100),
                 "maxabs_prob_diff": float(np.abs(d_prob - s_prob).max()),
                 "n_det": nd, "n_stoch": ns, "count_diff": ns - nd,
                 "n_det_crowns_evaluated": nm, "frac_unmatched": (nm - n_match) / nm if nm else np.nan,
                 "median_abs_dEBI": float(np.median(dabs)) if dabs else np.nan,
                 "p95_abs_dEBI": float(np.percentile(dabs, 95)) if dabs else np.nan,
                 "median_rel_abs_dEBI": float(np.median(drel)) if drel else np.nan,
                 "p95_rel_abs_dEBI": float(np.percentile(drel, 95)) if drel else np.nan}
            per_run.append(r); run_rows.append(r)
        img_rows.append({"season": season, "file": os.path.basename(path), "n_det": nd, **noise,
                         "min_mask_IoU_5runs": min(r["mask_IoU"] for r in per_run),
                         "max_pixel_disagreement_pct_5runs": max(r["pixel_disagreement_pct"] for r in per_run),
                         "max_abs_count_diff_5runs": max(abs(r["count_diff"]) for r in per_run),
                         "max_frac_unmatched_5runs": max(r["frac_unmatched"] for r in per_run),
                         "mean_det_crown_EBI": float(np.nanmean(d_ebi[1:])) if nd else np.nan})
        print(f"[{k+1}/{len(images)}] {season} {os.path.basename(path)} n_det={nd} "
              f"IoU={[round(r['mask_IoU'],3) for r in per_run]} cnt={[r['count_diff'] for r in per_run]} "
              f"fired={[r['random_ops_fired'] for r in per_run]}", flush=True)
        del ebi, d_full

    def wcsv(name, rows):
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(OUT, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    wcsv("runs.csv", run_rows)
    wcsv("images.csv", img_rows)
    wcsv("crowns.csv", crown_rows)

    def q(v, p): v = [x for x in v if x == x]; return float(np.percentile(v, p)) if v else None
    def block(runs, crowns):
        m = [c for c in crowns if c["matched"]]
        da = [abs(c["dEBI"]) for c in m]; dr = [c["rel_abs_dEBI"] for c in m]
        cd = [abs(r["count_diff"]) for r in runs]
        return {"n_runs": len(runs), "n_crown_comparisons": len(crowns),
                "mask_IoU_median": q([r["mask_IoU"] for r in runs], 50), "mask_IoU_p5": q([r["mask_IoU"] for r in runs], 5),
                "mask_IoU_min": min(r["mask_IoU"] for r in runs),
                "pixel_disagreement_pct_median": q([r["pixel_disagreement_pct"] for r in runs], 50),
                "pixel_disagreement_pct_p95": q([r["pixel_disagreement_pct"] for r in runs], 95),
                "pixel_disagreement_pct_max": max(r["pixel_disagreement_pct"] for r in runs),
                "abs_count_diff_median": q(cd, 50), "abs_count_diff_p95": q(cd, 95), "abs_count_diff_max": max(cd),
                "rel_abs_count_diff_pct_median": q([100 * abs(r["count_diff"]) / r["n_det"] for r in runs if r["n_det"]], 50),
                "rel_abs_count_diff_pct_p95": q([100 * abs(r["count_diff"]) / r["n_det"] for r in runs if r["n_det"]], 95),
                "frac_det_crowns_unmatched": (len(crowns) - len(m)) / len(crowns) if crowns else None,
                "abs_dEBI_median": q(da, 50), "abs_dEBI_p95": q(da, 95), "abs_dEBI_max": max(da) if da else None,
                "rel_abs_dEBI_median": q(dr, 50), "rel_abs_dEBI_p95": q(dr, 95),
                "det_crown_EBI_median": q([c["det_EBI"] for c in crowns], 50),
                "runs_with_no_random_op_fired": sum(r["random_ops_fired"] == "none" for r in runs)}
    seasons = sorted({r["season"] for r in run_rows})
    summ = {"device": str(device), "runs_per_image": len(SEEDS), "base_seed_set_once": BASE_SEED, "threshold": THRESH,
            "production_transforms": names,
            "deterministic_transforms": [type(t).__name__ for t in det_tf.transforms],
            "device_noise_floor": {"det_repeat_rawmask_IoU_min": min(r["det_repeat_rawmask_IoU"] for r in img_rows),
                                   "det_repeat_maxabs_prob_max": max(r["det_repeat_maxabs_prob"] for r in img_rows),
                                   "det_repeat_labels_identical_all": all(r["det_repeat_labels_identical"] for r in img_rows)},
            "overall": block(run_rows, crown_rows),
            "per_season": {s: block([r for r in run_rows if r["season"] == s], [c for c in crown_rows if c["season"] == s]) for s in seasons}}
    # by which random ops fired
    combos = sorted({r["random_ops_fired"] for r in run_rows})
    summ["by_random_ops_fired"] = {c: {"n_runs": sum(r["random_ops_fired"] == c for r in run_rows),
                                       "mask_IoU_median": q([r["mask_IoU"] for r in run_rows if r["random_ops_fired"] == c], 50),
                                       "mask_IoU_min": min(r["mask_IoU"] for r in run_rows if r["random_ops_fired"] == c),
                                       "abs_count_diff_median": q([abs(r["count_diff"]) for r in run_rows if r["random_ops_fired"] == c], 50)}
                                   for c in combos}
    json.dump(summ, open(os.path.join(OUT, "summary.json"), "w"), indent=2, default=float)
    print(json.dumps(summ, indent=2, default=float))


if __name__ == "__main__":
    main()
