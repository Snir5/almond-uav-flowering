# ============================================================
# apply_fixed_zones_yearly.py - Stage 4 (paper 2.6): tree-level EBI and NGRDI per season from the fixed tree-zone raster,
# in the configuration used for the paper: 2021 clip offset (-66.15, -43.05), per-season zone offsets ZONES_OFFSET_M
# refined by canopy cross-correlation (data/zone_offsets.json, "refined"), radiometric matching and normalization
# to the reference season (REFERENCE_YEAR, default 2024).
# Inputs: config.TREE_ZONES_RASTER, config.MOSAICS and RESTRICTED_ROOT/local_origin.json (not distributed).
# Output: OUTPUT_ROOT/ebi/ref<year>/ (tree coordinates in the local frame of data/, columns x_local, y_local).
# Usage: REFERENCE_YEAR=2024 python src/ebi/apply_fixed_zones_yearly.py   (EBI_EPS=<value> for the epsilon sensitivity run;
#        output then goes to OUTPUT_ROOT/ebi/ref<year>_eps<value>/)
#
# Purpose: apply the fixed tree partition (Tree_Zones_Master.tif, created from the 2021 mosaic by
# tree_separation_grid.py) to the 4-band mosaics of the other seasons (2022, 2023, 2024, ...) and compute for every
# tree (fixed TreeID) the colour indices EBI and NGRDI (raw, normalized 0-1, and Z-score) in every season.
#
# Main change from the original script (Master_Trees_Time_Series):
#  - no scipy.ndimage.label() per season any more (the number of trees/IDs changed from season to season)
#  - no spatial matching with cKDTree between seasons any more
#  - every canopy pixel takes its TreeID directly from Tree_Zones_Master (fixed), so "Tree_ID" in the output table
#    is exactly the same tree in every season -> direct comparison.
#
# Restriction to the area of interest (Plot 1):
#  - every read from disk (Tree_Zones_Master and each season mosaic) is clipped to the PLOT1_COORDS polygon before
#    it enters memory; rasterio.mask reads only the window that contains the polygon and sets the pixels outside
#    the polygon itself (not only outside its bounding box) to zero.
#
# Required input format of each mosaic: 4-band GeoTIFF, bands 1-3 = RGB, band 4 = vegetation mask
# (0 = background/non-vegetation, any other value = tree/canopy). This includes the original
# Final_Orthomosaic_4Band.tif of every season (2021 included).
# ============================================================

import rasterio
from rasterio.warp import reproject, Resampling, transform as transform_coords
from rasterio.mask import mask as rio_mask
from rasterio.transform import Affine
from shapely.geometry import Polygon
import numpy as np
from scipy.ndimage import center_of_mass
import pandas as pd
import os
import gc
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import config

# ============================================================
# CONFIGURATION - paths are set in config.py
# ============================================================

# The fixed raster (TreeID per pixel), created by tree_separation_grid.py
# from the 2021 mosaic (Tree_Zones_Master.tif)
zones_master_path = str(config.TREE_ZONES_RASTER)

# 4-band mosaics per season (bands 1-3 = RGB, band 4 = binary vegetation mask 0/1)
# 2021 = the original mosaic (Final_Orthomosaic_4Band.tif) with the original vegetation mask
# (not the "separated" one), so the definition of a canopy pixel is consistent with the other seasons
mosaics = {str(y): str(p) for y, p in config.MOSAICS.items()}

# Reference season for the radiometric matching (linear correction per channel) and the baseline statistics.
# All other seasons are corrected (shift + scale) so that their RGB matches this season, and the
# Z-score / min-max of EBI and NGRDI are computed relative to its statistics.
reference_year = os.environ.get("REFERENCE_YEAR", "2024")

_eps_tag = "" if os.environ.get("EBI_EPS", "256") in ("256", "256.0") else f"_eps{os.environ['EBI_EPS']}"
output_folder = str(config.out_dir("ebi", f"ref{reference_year}{_eps_tag}"))
master_excel = os.path.join(output_folder, f"Master_Trees_Time_Series_Plot1_ref{reference_year}.xlsx")
stats_path = os.path.join(output_folder, f"baseline_{reference_year}_plot1_stats.csv")

# --- FIX: epsilon of EBI/NGRDI matched to the DN range (0-255) ---
# The old epsilon = 1e-6 was too small to stabilize (B + eps) and (R - B + eps) in the EBI denominator: when R is
# close to B (greyish/bright pixels), (R - B + 1e-6) becomes negligible and EBI "explodes" to huge values (in the
# extreme case millions or billions). This was found in diagnose_ebi_deep_check.py: 2023 had raw_ebi with
# mean = 5,534,695, and 2021 had an SD about 4 to 8 times that of 2022/2024; both results of the same numerical
# instability, not a real biological difference.
#
# The solution (as in Chen et al. 2019, Eq. 1): EBI_EPS = 256 for raw DN data in the range 0-255. This keeps
# (B + EBI_EPS) and (R - B + EBI_EPS) within [1, 511], so EBI stays bounded (about 0 to 3) and does not explode.
EBI_EPS = float(os.environ.get("EBI_EPS", "256"))  # 256 in the paper; other values only for the sensitivity analysis

# "Technical" epsilon: guard against division by zero when this_std == 0 (unrelated to the EBI/NGRDI formula
# itself, so it stays very small)
epsilon = 1e-6

# --- FIX (memory): percentile from a random sample ---
# np.percentile / np.nanpercentile internally creates a sorted copy of the whole array. For an array of hundreds of
# millions of pixels this can take several extra gigabytes and cause an out-of-memory error. A random sample of a
# few million pixels gives an almost identical percentile estimate at negligible memory cost.
def sample_percentile(arr, q, max_samples=5_000_000):
    if arr.size > max_samples:
        rng = np.random.default_rng(0)
        idx = rng.choice(arr.size, size=max_samples, replace=False)
        return np.percentile(arr[idx], q)
    return np.percentile(arr, q)

# ============================================================
# Plot 1 polygon: corners in the projected frame of the mosaics, in perimeter order (NW, NE, SE, SW).
#
# ** Reference frame: 2022/2023/2024 (the "true" frame) **
# The original coordinates were in the (shifted) 2021 frame. They were corrected by adding
# DX = +65.60 m, DY = +42.80 m (mean of the 2022/2023/2024 offsets) so that the polygon sits exactly on the plot
# boundary in the 2022-2024 mosaics. The corners were measured directly on the 2023 mosaic (true frame); they are
# stored in config.PLOT_A_LOCAL in the local frame and moved to the projected frame with the local-frame origin.
# Note: the SE corner is almost identical to the old polygon (difference < 2 m). The NW/NE corners lie about 23 m
# south of the polygon derived from 2021 plus a uniform shift, because 2021 has a geometric distortion (not only
# a simple shift).
# ============================================================
PLOT1_COORDS = config.plot_a_polygon_projected()
plot1_polygon = Polygon(PLOT1_COORDS)


# ============================================================
# Correction of the georeferencing offset between seasons
#
# ** Change of reference frame **
# The previous reference frame was 2021 (ZONES_OFFSET_M["2021"] = (0, 0)), but 2021 is the shifted one;
# 2022/2023/2024 lie exactly on top of each other (the "true" frame). The reference frame was therefore changed:
#   - PLOT1_COORDS is now in the true frame (2022/2023/2024)
#   - POLYGON_OFFSET sets how far to move the polygon into the frame of each season
#   - ZONES_OFFSET_M sets how far to move zones_master (which stays in the 2021 frame) to align it with each
#     season's mosaic
#
# Earlier ZONES_OFFSET_M values (cross-correlation, m):
#   2022: dx=+65.20, dy=+42.65
#   2023: dx=+66.15, dy=+43.05
#   2024: dx=+65.45, dy=+42.70
# ============================================================

# How far to move PLOT1_COORDS (true frame) to obtain the polygon in the coordinate frame of each mosaic
POLYGON_OFFSET = {
    # 2021: clip offset of the paper's configuration. It only decides which zones of the 2021 raster are
    # extracted (1,537 zones; data/trees_plot_zones.csv holds 1,376 of them, see data/README.md); the tree coordinates use
    # NATIVE_TO_TRUE_2021 below.
    "2021": (-66.15, -43.05),  # Plot A polygon shift into the native 2021 mosaic frame
    "2022": (0.0, 0.0),
    "2023": (0.0, 0.0),
    "2024": (0.0, 0.0),
}

# How far to move zones_master (always in the 2021 frame) to align it with the coordinate frame of each mosaic
ZONES_OFFSET_M = {"2021": (0.0, 0.0), "2022": (64.657, 42.386), "2023": (64.805, 43.001), "2024": (64.651, 42.105)}  # refined offsets (data/zone_offsets.json, "refined")

# Shift of the 2021 tree-zone raster from its native georeferencing to the true frame (used for the tree coordinates)
NATIVE_TO_TRUE_2021 = (64.65, 42.10)


# ============================================================
# Helper: read a raster clipped to the Plot 1 polygon.
# rasterio.mask reads only the window that contains the polygon (not the whole raster) and sets (fill = 0) the
# pixels outside the polygon itself.
# ============================================================
def clip_raster(path, polygon_offset=(0.0, 0.0)):
    """Clip a raster to the Plot 1 polygon.
    polygon_offset: how far to move PLOT1_COORDS (true frame) to obtain the polygon in the coordinate frame of the
    requested raster.
    """
    off_x, off_y = polygon_offset
    if off_x == 0.0 and off_y == 0.0:
        poly = plot1_polygon
    else:
        poly = Polygon([(x + off_x, y + off_y) for x, y in PLOT1_COORDS])
    with rasterio.open(path) as src:
        out_image, out_transform = rio_mask(
            src, [poly], crop=True, all_touched=True, filled=True
        )
        crs = src.crs
        nodatavals = src.nodatavals
    return out_image, out_transform, crs, nodatavals


# ============================================================
# Step 0: clip Tree_Zones_Master to Plot 1 and build the base table
# (Tree_ID and the centre of every tree zone, local x/y), fixed and identical for all seasons
# ============================================================
print("Clipping Tree_Zones_Master to Plot 1...")
# zones_master was created in the 2021 frame -> clip with the polygon in the 2021 frame
zm_image, zm_transform, zm_crs, zm_nodatavals = clip_raster(zones_master_path,
                                                              polygon_offset=POLYGON_OFFSET["2021"])
zones_master_arr = zm_image[0]
zm_nodata = zm_nodatavals[0] if zm_nodatavals and zm_nodatavals[0] is not None else 0

valid_zone_mask = zones_master_arr > 0
if zm_nodata != 0:
    valid_zone_mask &= (zones_master_arr != zm_nodata)

tree_ids = np.unique(zones_master_arr[valid_zone_mask])
tree_ids = tree_ids[tree_ids > 0]
print(f"  -> {len(tree_ids)} tree zones inside Plot 1.")

weights = np.ones(zones_master_arr.shape, dtype=np.float32)
centers = center_of_mass(weights, labels=zones_master_arr, index=tree_ids)

base_rows = []
for tid, (row, col) in zip(tree_ids, centers):
    x_utm, y_utm = rasterio.transform.xy(zm_transform, row, col)
    # zones_master centroid is in the native 2021 frame; true frame = native + NATIVE_TO_TRUE_2021
    # (64.65, 42.10), estimated by src/tree_zones/estimate_2021_frame_shift.py (data/zone_offsets.json,
    # "native_to_true_frame_2021"), then moved to the local frame of the distributed tables
    x_utm_true = x_utm + NATIVE_TO_TRUE_2021[0]
    y_utm_true = y_utm + NATIVE_TO_TRUE_2021[1]
    x_loc, y_loc = config.to_local(x_utm_true, y_utm_true)
    base_rows.append({
        "Tree_ID": f"Tree_{int(tid):04d}",
        "Zone_Value": int(tid),
        "x_local": x_loc,
        "y_local": y_loc,
    })

df_master = pd.DataFrame(base_rows)
print(f"  -> {len(df_master)} tree zones found.")

del weights, valid_zone_mask
gc.collect()


# ============================================================
# Function: process one season -> raw EBI/NGRDI for every canopy pixel and its TreeID
# (everything restricted to the bounding box and polygon of Plot 1)
# ============================================================
def compute_year_raw_metrics(mosaic_path, year, ref_stats=None):
    # clip the mosaic with the polygon in that season's coordinate frame
    poly_off = POLYGON_OFFSET.get(year, (0.0, 0.0))
    img, dst_transform, dst_crs, nodatavals = clip_raster(mosaic_path, polygon_offset=poly_off)

    mask = img[3]
    mask_nodata = nodatavals[3] if len(nodatavals) > 3 else None

    # move zones_master (2021 frame) into the coordinate frame of the season mosaic
    zm_off_x, zm_off_y = ZONES_OFFSET_M.get(year, (0.0, 0.0))
    zm_transform_corrected = Affine.translation(zm_off_x, zm_off_y) * zm_transform

    dst_shape = mask.shape
    zones_dst = np.zeros(dst_shape, dtype=np.int32)
    reproject(
        source=zones_master_arr,
        destination=zones_dst,
        src_transform=zm_transform_corrected,
        src_crs=zm_crs,
        dst_transform=dst_transform,
        dst_crs=dst_crs,
        src_nodata=zm_nodata,
        dst_nodata=0,
        resampling=Resampling.nearest,  # critical: the IDs are categorical
    )

    # A pixel counts as canopy if band 4 != 0 (and is not NoData), matching the original definition
    # "0 = non-vegetation, any other value = vegetation", and it lies inside a fixed tree zone
    # (this automatically includes the restriction to the Plot 1 polygon, because zones_dst == 0 outside it)
    canopy = (mask != 0) & (zones_dst > 0)
    if mask_nodata is not None:
        canopy &= (mask != mask_nodata)

    zones_c = zones_dst[canopy]

    # --- FIX (memory): extract the canopy pixels before converting to float32 ---
    # Only the subset of canopy pixels is converted to float32, not the whole Plot 1 rectangle. This saves several
    # full-size copies (R, G, B float32 over the whole clipped raster) that can take several gigabytes and cause an
    # out-of-memory error ("Killed").
    R_c = img[0][canopy].astype(np.float32)
    G_c = img[1][canopy].astype(np.float32)
    B_c = img[2][canopy].astype(np.float32)

    del img, mask, zones_dst, canopy
    gc.collect()

    # --- FIX: linear (affine) radiometric correction per channel instead of non-linear histogram matching ---
    # Histogram matching (per channel R, G, B) aligns the whole CDF of the channel, but with a different non-linear
    # curve for each channel. EBI depends critically on (R - B) and G/B, and different non-linear correction curves
    # can scramble the relative order of R and B from pixel to pixel; this is why EBI did not agree with the image in
    # seasons whose raw RGB differs strongly from 2021 (especially 2024).
    #
    # The new correction: a linear shift + scale per channel (aligns the mean and SD of the channel in the current
    # season with those of the same channel in the reference season). It is monotonic (it does not change the
    # relative order of values within a channel), but because aR/aG/aB (the scale ratios between channels) are not
    # equal, EBI does respond to it, unlike a uniform global brightness correction (gray world), which is a
    # mathematical no-op for EBI.
    this_mean_R, this_std_R = float(R_c.mean()), float(R_c.std())
    this_mean_G, this_std_G = float(G_c.mean()), float(G_c.std())
    this_mean_B, this_std_B = float(B_c.mean()), float(B_c.std())

    if ref_stats is not None:
        (ref_mean_R, ref_std_R, ref_mean_G, ref_std_G, ref_mean_B, ref_std_B) = ref_stats

        # --- FIX: shared scale factor across R/G/B (instead of per-channel) ---
        # Using a separate scale per channel (scale = ref_std/this_std for each
        # of R,G,B independently) makes scale_R != scale_B whenever the channels'
        # std ratios differ. Since EBI depends critically on (R-B), this injects
        # a brightness-dependent, year-specific bias even for color-neutral
        # (R==B) pixels - confirmed empirically (diagnose_ebi_deep_check.py PART 3,
        # 2022 was worst affected). Using ONE shared scale (avg of the three
        # per-channel std ratios) still corrects each channel's mean/offset and
        # overall contrast to match the reference year, but keeps (R-B) for a
        # gray pixel close to 0 in every year - removing that EBI artifact.
        this_std_avg = (this_std_R + this_std_G + this_std_B) / 3.0
        ref_std_avg = (ref_std_R + ref_std_G + ref_std_B) / 3.0
        shared_scale = ref_std_avg / max(this_std_avg, epsilon)

        def affine(values, this_mean, ref_mean, scale):
            return (values - this_mean) * scale + ref_mean

        R_c = affine(R_c, this_mean_R, ref_mean_R, shared_scale)
        G_c = affine(G_c, this_mean_G, ref_mean_G, shared_scale)
        B_c = affine(B_c, this_mean_B, ref_mean_B, shared_scale)

        # After shift + scale slightly negative values are possible (extreme pixels);
        # they are clipped to 0 to keep (B + epsilon) in EBI/NGRDI stable
        np.clip(R_c, 0, None, out=R_c)
        np.clip(G_c, 0, None, out=G_c)
        np.clip(B_c, 0, None, out=B_c)

        this_stats = None
    else:
        # Reference season: return its statistics (mean/SD per channel)
        # so that all other seasons are corrected to it
        this_stats = (this_mean_R, this_std_R, this_mean_G, this_std_G, this_mean_B, this_std_B)

    ebi_num = R_c + G_c + B_c
    ebi_den = (G_c / (B_c + EBI_EPS)) * (R_c - B_c + EBI_EPS)
    raw_ebi = np.divide(ebi_num, ebi_den, out=np.zeros_like(ebi_num), where=ebi_den != 0)

    # --- FIX: winsorize EBI ---
    # ebi_den approaches zero (R_c close to B_c) on grey or shaded pixels, which makes raw_ebi "explode" to values of
    # millions or even tens of millions. A single such pixel is enough to dominate the mean of a tree zone (and so
    # mean_ebi_ref / std_ebi_ref, the Z-score and the normalized value). Solved by winsorizing: every value beyond
    # the 1st-99th percentile of that season is clipped to the percentile limits.
    ebi_lo = sample_percentile(raw_ebi, 1)
    ebi_hi = sample_percentile(raw_ebi, 99)
    raw_ebi = np.clip(raw_ebi, ebi_lo, ebi_hi)

    ngrdi_num = G_c - R_c
    ngrdi_den = G_c + R_c
    raw_ngrdi = np.divide(ngrdi_num, ngrdi_den, out=np.zeros_like(ngrdi_num), where=ngrdi_den != 0)

    del R_c, G_c, B_c, ebi_num, ebi_den, ngrdi_num, ngrdi_den
    gc.collect()

    return zones_c, raw_ebi, raw_ngrdi, this_stats


# ============================================================
# Step 1: reference season - compute and save the baseline statistics
# ============================================================
print(f"--- Processing reference year: {reference_year} (Plot 1 only) ---")
zones_ref, raw_ebi_ref, raw_ngrdi_ref, ref_stats = compute_year_raw_metrics(
    mosaics[reference_year], reference_year, ref_stats=None
)

mean_ebi_ref = np.mean(raw_ebi_ref)
std_ebi_ref = np.std(raw_ebi_ref)
min_ebi_ref = sample_percentile(raw_ebi_ref, 1)
max_ebi_ref = sample_percentile(raw_ebi_ref, 99)

mean_ngrdi_ref = np.mean(raw_ngrdi_ref)
std_ngrdi_ref = np.std(raw_ngrdi_ref)
min_ngrdi_ref = sample_percentile(raw_ngrdi_ref, 1)
max_ngrdi_ref = sample_percentile(raw_ngrdi_ref, 99)

pd.DataFrame({
    "Metric": ["mean_ebi", "std_ebi", "min_ebi", "max_ebi",
               "mean_ngrdi", "std_ngrdi", "min_ngrdi", "max_ngrdi"],
    "Value": [mean_ebi_ref, std_ebi_ref, min_ebi_ref, max_ebi_ref,
              mean_ngrdi_ref, std_ngrdi_ref, min_ngrdi_ref, max_ngrdi_ref],
}).to_csv(stats_path, index=False)
print(f"  -> Baseline stats saved: {stats_path}")

range_ebi = (max_ebi_ref - min_ebi_ref) if (max_ebi_ref - min_ebi_ref) != 0 else 1e-6
range_ngrdi = (max_ngrdi_ref - min_ngrdi_ref) if (max_ngrdi_ref - min_ngrdi_ref) != 0 else 1e-6


# ============================================================
# Step 2: process all seasons (reference season included) - aggregate by fixed TreeID
# ============================================================
def aggregate_to_master(year, zones_c, raw_ebi, raw_ngrdi):
    z_score_ebi = (raw_ebi - mean_ebi_ref) / std_ebi_ref
    z_score_ngrdi = (raw_ngrdi - mean_ngrdi_ref) / std_ngrdi_ref

    norm_ebi = np.clip((raw_ebi - min_ebi_ref) / range_ebi, 0, 1)
    norm_ngrdi = np.clip((raw_ngrdi - min_ngrdi_ref) / range_ngrdi, 0, 1)

    # --- FIX (memory): aggregate by TreeID with np.bincount instead of a pandas DataFrame + groupby ---
    # groupby on a DataFrame with one row per canopy pixel (possibly hundreds of millions of rows) is very
    # memory-expensive. bincount gives the same result (mean per TreeID), but its output has one entry per tree
    # (a few thousand) only.
    n_bins = int(zones_c.max()) + 1
    counts = np.bincount(zones_c, minlength=n_bins).astype(np.float64)
    valid = counts > 0

    def zone_mean(values):
        sums = np.bincount(zones_c, weights=values, minlength=n_bins)
        out = np.full(n_bins, np.nan)
        out[valid] = sums[valid] / counts[valid]
        return out

    zone_values = np.where(valid)[0]
    df_year = pd.DataFrame({"Zone_Value": zone_values})
    df_year[f"EBI_Raw_{year}"] = np.round(zone_mean(raw_ebi)[valid], 4)
    df_year[f"NGRDI_Raw_{year}"] = np.round(zone_mean(raw_ngrdi)[valid], 4)
    df_year[f"EBI_Norm_{year}"] = np.round(zone_mean(norm_ebi)[valid], 4)
    df_year[f"NGRDI_Norm_{year}"] = np.round(zone_mean(norm_ngrdi)[valid], 4)
    df_year[f"EBI_Z_{year}"] = np.round(zone_mean(z_score_ebi)[valid], 4)
    df_year[f"NGRDI_Z_{year}"] = np.round(zone_mean(z_score_ngrdi)[valid], 4)
    return df_year


df_year = aggregate_to_master(reference_year, zones_ref, raw_ebi_ref, raw_ngrdi_ref)
df_master = pd.merge(df_master, df_year, on="Zone_Value", how="left")
del zones_ref, raw_ebi_ref, raw_ngrdi_ref, df_year
gc.collect()

for year, mosaic_path in mosaics.items():
    if year == reference_year:
        continue
    print(f"--- Processing {year} (Plot 1 only) ---")
    zones_c, raw_ebi, raw_ngrdi, _ = compute_year_raw_metrics(mosaic_path, year, ref_stats=ref_stats)
    df_year = aggregate_to_master(year, zones_c, raw_ebi, raw_ngrdi)
    df_master = pd.merge(df_master, df_year, on="Zone_Value", how="left")
    del zones_c, raw_ebi, raw_ngrdi, df_year
    gc.collect()

# ============================================================
# Step 3: save
# ============================================================
df_master.to_excel(master_excel, index=False)
print("=" * 50)
print("SUCCESS!")
print(f"Saved to: {master_excel}")
print(f"{len(df_master)} trees x {len(mosaics)} years (Plot 1 only).")
print("=" * 50)
