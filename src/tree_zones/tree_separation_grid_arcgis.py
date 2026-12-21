"""
tree_separation_grid.py
========================
Tree separation, combined method: grid + watershed allocation.

Idea:
  1. Detect the grid automatically (angle + spacing + phase) from the background pattern
     (the alleys between rows/columns), as before.
  2. Convert the alley centres (phase) to cell centres (phase + period/2); these
     are the expected tree-centre positions according to the grid, **for every cell**, including trees
     enclosed by 4 neighbours that therefore have no separate ridge/peak in the distance transform.
  3. At every intersection of the two centre lines (u and v) place a seed, one
     per expected tree, independent of the pixels.
  4. EucAllocation, masked to the canopy, assigns every tree pixel to its nearest
     seed, so the boundaries follow the actual crown shape (not straight
     lines), but **every tree expected from the grid gets its own zone**, even if it is
     surrounded by neighbours on all sides.

Two run modes:
  PREVIEW_ONLY = True   -> detects angle/spacing/phase on a downsampled image, saves a
                           preview (temp_grid_preview.tif) and stops.
                           Open it in ArcGIS Pro with a categorical symbology:
                           0 = tree, 1 = background, 2 = grid line (alignment check),
                           3 = seed (expected tree centre).
                           Check that the grid lines align with the real alleys
                           and that the seeds (3) fall roughly at the centre of each tree.
  PREVIEW_ONLY = False  -> runs the full pipeline: binarization -> noise removal
                           -> grid detection -> seeding at cell centres ->
                           EucAllocation -> separation lines -> removal of small
                           blobs -> 4-band mosaic composite.

If the automatic detection does not look right in the preview, it can be overridden with the fixed
values in MANUAL OVERRIDES below (angle in degrees, spacings in pixels, phases
in pixels, all relative to the image downsampled by DOWNSAMPLE_FACTOR).
"""

import arcpy
from arcpy.sa import *
import numpy as np
import os
# Season working folder on the ArcGIS Pro machine (set SEASON_WORK_DIR, e.g. D:\\uav\\2024_02_29)
WORK_DIR = os.environ.get("SEASON_WORK_DIR", r"C:\path\to\season_work_dir")
import math
import json

arcpy.CheckOutExtension("Spatial")
arcpy.env.overwriteOutput = True
arcpy.env.addOutputsToMap = False

# ==========================================
# Paths
# ==========================================
input_4band         = os.path.join(WORK_DIR, r"Final_Exports\Final_Orthomosaic_4Band.tif")
output_folder       = os.path.join(WORK_DIR, r"Final_Exports")
output_separated    = os.path.join(output_folder, "Trees_Final_Separated.tif")
output_mosaic_4band = os.path.join(output_folder, "Final_Mosaic_Trees_Separated.tif")
output_tree_zones   = os.path.join(output_folder, "Tree_Zones_Master.tif")
output_grid_params  = os.path.join(output_folder, "tree_grid_params.json")

arcpy.env.scratchWorkspace = output_folder
arcpy.env.compression = "LZW"
arcpy.env.cellSize    = input_4band
arcpy.env.extent      = input_4band
arcpy.env.snapRaster  = input_4band

# ==========================================
# Parameters
# ==========================================
PREVIEW_ONLY = True   # stage 1: True to check grid detection + seeds. Stage 2: False for the full run.

min_tree_blob_px            = 100   # area (px^2) below which a "tree" blob is noise
min_final_tree_diameter_px  = 100   # diameter (px): a final tree smaller than this is removed

DOWNSAMPLE_FACTOR = 8       # downsampling factor of the resolution for grid detection
GRID_LINE_WIDTH_PX = 5       # grid line width in the preview (pixels, full resolution)
SEED_SIZE_PX       = 7       # diameter of the seed spot at the centre of each cell (pixels, full resolution)

# Search range of the spacing between rows/columns, in full-resolution pixels.
# Tree about 300 px -> try a range that contains reasonable values around that.
SPACING_SEARCH_MIN_PX = 150
SPACING_SEARCH_MAX_PX = 600

# ---- MANUAL OVERRIDES (in downsampled-image units, px) ----
# If the automatic detection is wrong, fill in values here (not None) to override it.
MANUAL_ANGLE_DEG   = None   # e.g. 17.5
MANUAL_PERIOD_U    = None   # spacing in direction u (px, downsampled image)
MANUAL_PHASE_U     = None
MANUAL_PERIOD_V    = None   # spacing in direction v (px, downsampled image)
MANUAL_PHASE_V     = None

# ---- Dynamic spacing (per strip) ----
# In one of the directions (u or v) the spacing between trees is not constant (tree size/distance varies
# along the row). For that direction, instead of a constant global spacing, the actual alley positions
# (local peaks of background density) are located in every row (strip along the other, constant direction),
# and the tree centres are set to the midpoints between consecutive alleys.
# "u" = the direction with period_u, "v" = the direction with period_v (as printed in Step 3).
# From the preview: the "width" lines (the rows) are good -> they are the constant axis;
# the "length" lines (within the row) need to be dynamic.
DYNAMIC_AXIS = "u"

# Minimum number of background pixels (in the downsampled image) in a row for it to be analysed.
DYNAMIC_MIN_BG_PER_STRIP = 20

# Minimum distance between two consecutive alleys (gap_centers) along the dynamic axis, as a ratio
# of the constant spacing (period) along the other axis (row spacing); prevents detecting
# two separation lines/columns too close together. E.g. 0.8 = at least 80% of the row spacing.
DYNAMIC_MIN_SPACING_RATIO = 0.8

# Expected "tree width" along the dynamic axis = period (row size, along the constant axis) * this factor.
# A segment (between two consecutive alleys) wider than expected is split into equal trees:
# 150% -> 2 trees, 250% -> 3 trees, etc. (round(width / expected_width)).
TREE_WIDTH_REF_FACTOR = 1.0


# ==========================================
# Helper functions for grid detection
# ==========================================
def best_period_and_phase(values, min_period, max_period):
    """
    Takes a vector of coordinates (background pixels projected on a given direction),
    builds a histogram and finds the dominant frequency (= the grid spacing)
    and the phase (where the centre of the periodic band, i.e. an alley centre, lies).
    Returns (period, phase, score). Higher score = stronger periodicity.
    """
    if values.size < 200:
        return None, None, 0.0

    lo, hi = float(values.min()), float(values.max())
    span = hi - lo
    if span < min_period * 2:
        return None, None, 0.0

    nbins = max(int(span), 32)
    hist, edges = np.histogram(values, bins=nbins, range=(lo, hi))
    hist = hist.astype(float)
    hist -= hist.mean()

    fft = np.abs(np.fft.rfft(hist))
    freqs = np.fft.rfftfreq(len(hist))
    bin_width = span / nbins

    with np.errstate(divide='ignore'):
        periods = np.where(freqs > 0, (1.0 / np.maximum(freqs, 1e-12)) * bin_width, 0)

    valid = (periods >= min_period) & (periods <= max_period)
    if not np.any(valid):
        return None, None, 0.0

    fft_valid = np.where(valid, fft, 0)
    idx = int(np.argmax(fft_valid))
    if fft_valid[idx] <= 0:
        return None, None, 0.0

    period = periods[idx]

    baseline = fft[valid]
    baseline_mean = baseline.mean() if baseline.size else 1.0
    score = fft[idx] / (baseline_mean + 1e-9)

    peak_bin = int(np.argmax(hist))
    phase = lo + (peak_bin + 0.5) * bin_width

    return float(period), float(phase), float(score)


def block_reduce_any(arr, f):
    """
    Block downsampling f x f: each block becomes True if it holds at least one
    True pixel. Unlike strided skipping (arr[::f, ::f]), this does not
    lose thin patterns (such as alleys/gaps 1-3 px wide).
    """
    rows, cols = arr.shape
    r2 = (rows // f) * f
    c2 = (cols // f) * f
    cropped = arr[:r2, :c2]
    reshaped = cropped.reshape(r2 // f, f, c2 // f, f)
    return reshaped.any(axis=(1, 3))


def detect_grid(bg_small, spacing_min_small, spacing_max_small):
    """
    Searches for the grid angle (0-90 degrees) that maximizes the strength of the periodicity
    in the two mutually perpendicular directions (u and v).
    Returns a dict with angle_deg, period_u, phase_u, period_v, phase_v, score.
    phase_u/phase_v are the alley (background) centres in directions u/v.
    """
    ys, xs = np.where(bg_small)

    best = None
    for angle_deg in np.arange(0, 90, 1.0):
        theta = math.radians(angle_deg)
        cos_t, sin_t = math.cos(theta), math.sin(theta)

        u = xs * cos_t + ys * sin_t
        v = -xs * sin_t + ys * cos_t

        period_u, phase_u, score_u = best_period_and_phase(u, spacing_min_small, spacing_max_small)
        period_v, phase_v, score_v = best_period_and_phase(v, spacing_min_small, spacing_max_small)

        if period_u is None or period_v is None:
            continue

        total_score = score_u + score_v
        if best is None or total_score > best["score"]:
            best = {
                "angle_deg": angle_deg,
                "period_u": period_u, "phase_u": phase_u,
                "period_v": period_v, "phase_v": phase_v,
                "score": total_score,
            }

    return best


def _rotated_coords(shape, angle_deg):
    rows, cols = shape
    yy, xx = np.mgrid[0:rows, 0:cols]
    theta = math.radians(angle_deg)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    u = xx * cos_t + yy * sin_t
    v = -xx * sin_t + yy * cos_t
    return u, v


def _near(coord, period, phase, width):
    d = np.mod(coord - phase, period)
    d = np.minimum(d, period - d)
    return d < (width / 2.0)


def build_grid_mask(shape, angle_deg, period_u, phase_u, period_v, phase_v, line_width):
    """Boolean mask: True on the grid lines (alley centres), at angle angle_deg."""
    u, v = _rotated_coords(shape, angle_deg)
    return _near(u, period_u, phase_u, line_width) | _near(v, period_v, phase_v, line_width)


def build_seed_mask(shape, angle_deg, period_u, center_u, period_v, center_v, seed_size):
    """
    Boolean mask: True at the intersections of the cell centres (center_u/center_v);
    these are the expected tree-centre positions, one per grid cell.
    """
    u, v = _rotated_coords(shape, angle_deg)
    return _near(u, period_u, center_u, seed_size) & _near(v, period_v, center_v, seed_size)


def _near_abs(coord, center, width):
    """True within +-width/2 of center (not periodic, one specific position)."""
    return np.abs(coord - center) < (width / 2.0)


def smooth_1d(arr, sigma):
    """Simple Gaussian smoothing (without scipy)."""
    radius = max(1, int(round(sigma * 3)))
    x = np.arange(-radius, radius + 1)
    kernel = np.exp(-(x ** 2) / (2.0 * sigma ** 2))
    kernel /= kernel.sum()
    return np.convolve(arr, kernel, mode="same")


def find_local_maxima(arr, min_distance):
    """Indices of local maxima, with a minimum distance between two consecutive peaks."""
    peaks = []
    for i in range(1, len(arr) - 1):
        if arr[i] >= arr[i - 1] and arr[i] >= arr[i + 1] and arr[i] > 0:
            if peaks and (i - peaks[-1]) < min_distance:
                if arr[i] > arr[peaks[-1]]:
                    peaks[-1] = i
            else:
                peaks.append(i)
    return np.array(peaks, dtype=int)


def detect_dynamic_centers(bg_small, angle_deg, dynamic_axis,
                            strip_period, strip_phase,
                            scan_min, scan_max, min_bg_per_strip,
                            min_spacing_ratio=0.0,
                            tree_width_ref_factor=1.0):
    """
    Splits the image into rows (strips) along the constant axis (perpendicular to dynamic_axis),
    of width strip_period, so that the centre of each row = centre along the constant axis
    (strip_phase + period/2 + k*period, k integer).
    In each row it locates along dynamic_axis the actual alley positions (local peaks of
    background density, after smoothing) and computes tree centres = midpoints between consecutive alleys,
    splitting segments that are too wide (see tree_width_ref_factor).

    min_spacing_ratio: minimum distance between two consecutive gap_centers, as a ratio of
    strip_period (the row spacing); prevents detecting two "columns" too close together.

    tree_width_ref_factor: expected "tree width" = strip_period * this factor.
    A segment (between two consecutive gap_centers) that is wider is split into equal trees
    (round(width/expected_width)), i.e. 150% -> 2 trees, 250% -> 3, etc.

    Returns a list of dicts: strip_center, gap_centers (detected alley positions),
    tree_centers (expected tree centres, splits included). All values in bg_small units.
    """
    u, v = _rotated_coords(bg_small.shape, angle_deg)
    if dynamic_axis == "u":
        scan, strip = u, v
    else:
        scan, strip = v, u

    ys, xs = np.where(bg_small)
    scan_bg = scan[ys, xs]
    strip_bg = strip[ys, xs]

    scan_lo, scan_hi = float(scan.min()), float(scan.max())
    bin_w = max(scan_min / 4.0, 1.0)
    nbins = max(int((scan_hi - scan_lo) / bin_w), 8)
    edges = np.linspace(scan_lo, scan_hi, nbins + 1)

    # Minimum distance between two consecutive peaks (gap_centers): the maximum of
    # scan_min (the general search range) and min_spacing_ratio * strip_period
    # (ratio of the row spacing); prevents "columns" that are too close together.
    min_spacing = max(scan_min, min_spacing_ratio * strip_period)
    min_dist_bins = max(int(round(min_spacing / bin_w)), 1)

    results = []
    # Align the starting point to the periodic lattice (..., strip_phase-2*period,
    # strip_phase-period, strip_phase, strip_phase+period, ...) closest
    # to strip.min(), so the whole range is covered (not only around strip_phase).
    strip_min = float(strip.min())
    s_max = float(strip.max())
    offset = strip_phase - strip_period
    n_start = math.floor((strip_min - offset) / strip_period)
    s0 = offset + n_start * strip_period
    while s0 < s_max:
        s1 = s0 + strip_period
        sel = (strip_bg >= s0) & (strip_bg < s1)
        scan_vals = scan_bg[sel]
        strip_center = (s0 + s1) / 2.0
        if scan_vals.size >= min_bg_per_strip:
            hist, _ = np.histogram(scan_vals, bins=edges)
            hist_s = smooth_1d(hist.astype(float), sigma=2.0)
            peak_idx = find_local_maxima(hist_s, min_dist_bins)
            if peak_idx.size >= 2:
                gap_centers = edges[peak_idx] + bin_w / 2.0
                gap_centers.sort()

                # Expected "tree" width = distance between two consecutive alleys. If it is much larger
                # than strip_period (row size), an alley is probably missing in between
                # and there are several trees there; the segment is split into n equal parts
                # (n = round(width / (TREE_WIDTH_REF_FACTOR*strip_period)),
                # e.g. 150% -> 2 trees, 250% -> 3 trees).
                ref_width = strip_period * tree_width_ref_factor
                tree_centers = []
                for i in range(len(gap_centers) - 1):
                    width = gap_centers[i + 1] - gap_centers[i]
                    n = max(1, int(width / ref_width + 0.5))
                    for j in range(n):
                        tree_centers.append(gap_centers[i] + width * (j + 0.5) / n)

                results.append({
                    "strip_center": strip_center,
                    "gap_centers": gap_centers.tolist(),
                    "tree_centers": tree_centers,
                })
        s0 = s1

    return results


def build_dynamic_masks(shape, angle_deg, dynamic_axis, strip_period,
                         strip_results, line_width, seed_size):
    """
    Builds two boolean masks from the results of detect_dynamic_centers:
    - grid_mask: dynamic grid lines (at the gap_centers detected in each row).
    - seed_mask: seeds at the tree centres (tree_centers), within each row.
    """
    u, v = _rotated_coords(shape, angle_deg)
    if dynamic_axis == "u":
        scan, strip = u, v
    else:
        scan, strip = v, u

    grid_mask = np.zeros(shape, dtype=bool)
    seed_mask = np.zeros(shape, dtype=bool)

    for entry in strip_results:
        # dynamic separation lines: they must extend over the whole row height (strip_period)
        line_band = _near_abs(strip, entry["strip_center"], strip_period)
        for gap_c in entry["gap_centers"]:
            grid_mask |= line_band & _near_abs(scan, gap_c, line_width)

        # seeds: a small spot (seed_size x seed_size) at the centre of each tree, not a line
        # spanning the whole row height (otherwise seeds of neighbouring rows join into a line)
        seed_band = _near_abs(strip, entry["strip_center"], seed_size)
        for tree_c in entry["tree_centers"]:
            seed_mask |= seed_band & _near_abs(scan, tree_c, seed_size)

    return grid_mask, seed_mask


def place_seeds_full(shape, angle_deg, dynamic_axis, strip_results, seed_size):
    """
    Builds seed_mask at full resolution without building global u/v arrays (these would be
    arrays the size of the whole image, about 8 GB each, and cannot be allocated).
    Instead, for every expected tree (tree_center within a strip) its position
    (x, y) in image space is computed (inverse transform from u, v), and a small spot
    (seed_size x seed_size in u/v units) is placed only in a small local bounding box around it.
    """
    rows, cols = shape
    theta = math.radians(angle_deg)
    cos_t, sin_t = math.cos(theta), math.sin(theta)
    half = seed_size / 2.0

    # bounding box in (x, y) that contains a seed_size x seed_size square in (u, v)
    r = int(math.ceil(half * (abs(cos_t) + abs(sin_t)))) + 1

    seed_mask = np.zeros(shape, dtype=bool)

    for entry in strip_results:
        strip_center = entry["strip_center"]
        for tree_c in entry["tree_centers"]:
            if dynamic_axis == "u":
                u0, v0 = tree_c, strip_center
            else:
                u0, v0 = strip_center, tree_c

            # inverse transform: (u, v) -> (x, y)
            x0 = u0 * cos_t - v0 * sin_t
            y0 = u0 * sin_t + v0 * cos_t

            x_lo = max(int(math.floor(x0 - r)), 0)
            x_hi = min(int(math.ceil(x0 + r)) + 1, cols)
            y_lo = max(int(math.floor(y0 - r)), 0)
            y_hi = min(int(math.ceil(y0 + r)) + 1, rows)
            if x_lo >= x_hi or y_lo >= y_hi:
                continue

            yy, xx = np.mgrid[y_lo:y_hi, x_lo:x_hi]
            u = xx * cos_t + yy * sin_t
            v = -xx * sin_t + yy * cos_t
            local_mask = (np.abs(u - u0) < half) & (np.abs(v - v0) < half)
            seed_mask[y_lo:y_hi, x_lo:x_hi] |= local_mask

    return seed_mask


# ==========================================
# Pipeline
# ==========================================
print("Starting Grid-Seeded Watershed Tree Separation...")
try:
    # ---------------------------------------------------------
    # PART 1: BINARIZATION
    # ---------------------------------------------------------
    print("Step 1: Extracting Band 4 and standardizing mask...")
    band4 = Raster(input_4band + r"\Band_4")
    # Note: do not use IsNull(band4) | (band4==0); the Or operator propagates NoData,
    # so wherever band4 is NoData the whole expression becomes NoData (not 1).
    # Nesting a separate Con for each case solves this.
    binary_mask = Con(IsNull(band4), 1, Con(band4 == 0, 1, 0))  # 1 = background, 0 = tree

    # ---------------------------------------------------------
    # PART 1.5: NOISE REMOVAL (keeps the original blob value)
    # ---------------------------------------------------------
    print(f"Step 1.5: Removing tree-blobs smaller than {min_tree_blob_px} px (noise)...")
    all_blobs = RegionGroup(binary_mask, "EIGHT", "WITHIN")
    blob_value = Lookup(all_blobs, "LINK")
    blob_count = Lookup(all_blobs, "COUNT")
    binary_mask = Con((blob_value == 0) & (blob_count < min_tree_blob_px), 1, binary_mask)

    temp_binary_path = os.path.join(output_folder, "temp_binary_mask.tif")
    print("        > Saving binary mask to disk...")
    binary_mask.save(temp_binary_path)

    desc = arcpy.Describe(temp_binary_path)
    extent = desc.extent
    cellsize_x = desc.meanCellWidth
    cellsize_y = desc.meanCellHeight
    sr = desc.spatialReference
    lower_left = arcpy.Point(extent.XMin, extent.YMin)

    # ---------------------------------------------------------
    # PART 2: DETECT GRID (angle, spacings, phases) from the background
    # ---------------------------------------------------------
    print("Step 2: Loading binary mask into numpy...")
    bg_full = (arcpy.RasterToNumPyArray(temp_binary_path) == 1)
    print(f"        > full size: {bg_full.shape[1]}x{bg_full.shape[0]} pixels")

    f = DOWNSAMPLE_FACTOR
    bg_small = block_reduce_any(bg_full, f)
    print(f"        > background (block-reduce, any): {int(bg_small.sum())} pixels "
          f"of {bg_small.size} in the downsampled image ({bg_small.shape[1]}x{bg_small.shape[0]})")
    spacing_min_small = SPACING_SEARCH_MIN_PX / f
    spacing_max_small = SPACING_SEARCH_MAX_PX / f

    if MANUAL_ANGLE_DEG is not None:
        print("Step 3: Using MANUAL grid parameters (override)...")
        grid_params = {
            "angle_deg": MANUAL_ANGLE_DEG,
            "period_u": MANUAL_PERIOD_U, "phase_u": MANUAL_PHASE_U,
            "period_v": MANUAL_PERIOD_V, "phase_v": MANUAL_PHASE_V,
            "score": float("nan"),
        }
    else:
        print("Step 3: Detecting grid angle & spacing (auto)...")
        grid_params = detect_grid(bg_small, spacing_min_small, spacing_max_small)

    if grid_params is None:
        raise ValueError(
            "\n" + "=" * 50 +
            "\n🚨 No periodic grid found! 🚨\n"
            "Try changing SPACING_SEARCH_MIN_PX / SPACING_SEARCH_MAX_PX,\n"
            "or fill in MANUAL_* by hand.\n"
            + "=" * 50
        )

    angle_deg = grid_params["angle_deg"]
    period_u, phase_u = grid_params["period_u"], grid_params["phase_u"]
    period_v, phase_v = grid_params["period_v"], grid_params["phase_v"]

    # cell centres = alley centres + half a spacing (the midpoint between two consecutive alleys)
    center_u = phase_u + period_u / 2.0
    center_v = phase_v + period_v / 2.0

    print("        > grid detection results (downsampled-image units):")
    print(f"          angle_deg = {angle_deg:.2f}")
    print(f"          period_u  = {period_u:.2f}  (path_phase_u={phase_u:.2f}, center_u={center_u:.2f})")
    print(f"          period_v  = {period_v:.2f}  (path_phase_v={phase_v:.2f}, center_v={center_v:.2f})")
    print(f"          score     = {grid_params['score']:.2f}")
    print(f"        > at full resolution: period_u≈{period_u*f:.0f}px, period_v≈{period_v*f:.0f}px")

    # ---------------------------------------------------------
    # Dynamic spacing: along DYNAMIC_AXIS the actual tree centres are located for each row
    # (per strip), instead of a constant global spacing. The other (constant) axis keeps
    # using the global period/phase detected above.
    # ---------------------------------------------------------
    if DYNAMIC_AXIS == "u":
        fixed_period, fixed_phase = period_v, phase_v
    else:
        fixed_period, fixed_phase = period_u, phase_u

    print(f"        > DYNAMIC_AXIS = '{DYNAMIC_AXIS}' "
          f"(spacing in this direction is computed per strip, not globally)")
    strip_results_small = detect_dynamic_centers(
        bg_small, angle_deg, DYNAMIC_AXIS,
        strip_period=fixed_period, strip_phase=fixed_phase,
        scan_min=spacing_min_small, scan_max=spacing_max_small,
        min_bg_per_strip=DYNAMIC_MIN_BG_PER_STRIP,
        min_spacing_ratio=DYNAMIC_MIN_SPACING_RATIO,
        tree_width_ref_factor=TREE_WIDTH_REF_FACTOR,
    )
    n_trees_dynamic = sum(len(e["tree_centers"]) for e in strip_results_small)
    print(f"        > {len(strip_results_small)} rows with a valid alley pattern detected, "
          f"{n_trees_dynamic} dynamic tree centres in total")

    # ---------------------------------------------------------
    # PREVIEW MODE: saves a small preview (grid + seeds) and stops
    # ---------------------------------------------------------
    if PREVIEW_ONLY:
        print("Step 4 (PREVIEW): Building grid + seed overlay for visual check...")
        u_small, v_small = _rotated_coords(bg_small.shape, angle_deg)
        fixed_coord_small = v_small if DYNAMIC_AXIS == "u" else u_small

        line_width_small = max(GRID_LINE_WIDTH_PX / f, 1.0)
        seed_size_small = max(SEED_SIZE_PX / f, 1.0) * 2  # slightly larger for display

        # the constant grid lines (global frequency along the non-dynamic axis)
        fixed_grid_small = _near(fixed_coord_small, fixed_period, fixed_phase, line_width_small)
        # dynamic grid lines + seeds (per strip, along DYNAMIC_AXIS)
        dyn_grid_small, seed_small = build_dynamic_masks(
            bg_small.shape, angle_deg, DYNAMIC_AXIS, fixed_period,
            strip_results_small, line_width=line_width_small, seed_size=seed_size_small,
        )
        grid_small = fixed_grid_small | dyn_grid_small

        # 0 = tree, 1 = background, 2 = grid line, 3 = seed (categorical, for display)
        preview = np.where(bg_small, 1, 0).astype(np.uint8)
        preview[grid_small] = 2
        preview[seed_small] = 3

        preview_path = os.path.join(output_folder, "temp_grid_preview.tif")
        preview_lower_left = arcpy.Point(extent.XMin, extent.YMin)
        preview_raster = arcpy.NumPyArrayToRaster(
            preview, preview_lower_left, cellsize_x * f, cellsize_y * f
        )
        preview_raster.save(preview_path)
        arcpy.management.DefineProjection(preview_path, sr)

        print(f"\n✅ Preview saved: {preview_path}")
        print("   Open in ArcGIS Pro, categorical symbology (Unique Values):")
        print("   0 = tree (black), 1 = background/alley (white), 2 = grid line (red), 3 = seed/expected tree centre (blue).")
        print("   Check: (a) the red lines align with the real alleys,")
        print("          (b) the blue points fall roughly at the centre of each tree (enclosed trees included).")
        print("   If not, tune MANUAL_* at the top of the file and run again with PREVIEW_ONLY=True.")
        print("   When it looks right, set PREVIEW_ONLY=False and run the full pipeline.")

    else:
        # -----------------------------------------------------
        # PART 3: build the seed mask at full resolution
        # -----------------------------------------------------
        print("Step 4: Building full-resolution seed mask (one seed per expected tree)...")
        fixed_period_full = fixed_period * f
        strip_results_full = [
            {
                "strip_center": e["strip_center"] * f,
                "gap_centers": [g * f for g in e["gap_centers"]],
                "tree_centers": [t * f for t in e["tree_centers"]],
            }
            for e in strip_results_small
        ]

        seed_full = place_seeds_full(
            bg_full.shape, angle_deg, DYNAMIC_AXIS,
            strip_results_full, seed_size=SEED_SIZE_PX,
        )
        n_seeds_est = int(seed_full.sum())
        print(f"        > seed pixels: {n_seeds_est}")

        print("Step 5: Saving seed raster...")
        seed_arr = seed_full.astype(np.uint8)
        seed_raster = arcpy.NumPyArrayToRaster(seed_arr, lower_left, cellsize_x, cellsize_y)
        temp_seed_path = os.path.join(output_folder, "temp_seed_mask.tif")
        seed_raster.save(temp_seed_path)
        arcpy.management.DefineProjection(temp_seed_path, sr)

        del bg_full, seed_full, seed_arr  # free memory

        # -----------------------------------------------------
        # PART 4: EucAllocation from the seeds, masked to the canopy
        # -----------------------------------------------------
        print("Step 6: Assigning unique IDs to each seed...")
        seed_ids_raw = RegionGroup(Raster(temp_seed_path), "EIGHT", "WITHIN")
        # only cells that really were a seed (value==1) get an ID; the rest is NoData
        seed_ids = Con(Lookup(seed_ids_raw, "LINK") == 1, seed_ids_raw)

        print("Step 7: Allocating each canopy pixel to its nearest tree seed...")
        binary_raster_loaded = Raster(temp_binary_path)
        canopy = Con(binary_raster_loaded == 0, 1)  # NoData on the background

        arcpy.env.mask = canopy
        grown_trees = EucAllocation(seed_ids)
        arcpy.env.mask = ""

        # -----------------------------------------------------
        # PART 4.4: fixed partition (Tree_Zones_Master), reused in the following seasons
        # -----------------------------------------------------
        # EucAllocation without a canopy mask -> covers the whole image area (like Voronoi),
        # so every pixel (not only canopy) gets the TreeID of its nearest seed.
        # Because this partition depends only on the seed positions (not on the crown shape),
        # it is fixed and can be used every season (Zonal Statistics) to compare
        # the same tree (same Value = TreeID) between seasons.
        print("Step 7.5: Building FIXED tree-zone partition (Tree_Zones_Master)...")
        tree_zones_master = EucAllocation(seed_ids)
        tree_zones_master.save(output_tree_zones)
        print(f"✅ Fixed tree partition saved: {output_tree_zones}")
        print("   Every pixel is coded as Value = TreeID (identical to seed_ids).")
        print("   For later seasons: run the binarization (PART 1) on that season,")
        print("   then Zonal Statistics as Table with zone raster=Tree_Zones_Master.tif,")
        print("   zone field=VALUE, on that season's vegetation mask -> area/sum per TreeID.")

        print("Step 8: Drawing separation lines at allocation borders...")
        borders = FocalStatistics(grown_trees, NbrRectangle(3, 3, "CELL"), "VARIETY")

        # 0 = tree interior, 255 = background / separation line between trees
        final_mask = Con(IsNull(grown_trees), 255, Con(borders > 1, 255, 0))

        # -----------------------------------------------------
        # PART 4.5: remove tree blobs that are too small
        # -----------------------------------------------------
        min_final_area_px = math.pi * (min_final_tree_diameter_px / 2.0) ** 2
        print(f"Step 8.5: Removing leftover tree-blobs smaller than "
              f"{min_final_area_px:.0f} px² (diameter < {min_final_tree_diameter_px}px)...")

        final_blobs = RegionGroup(final_mask, "EIGHT", "WITHIN")
        final_value = Lookup(final_blobs, "LINK")
        final_count = Lookup(final_blobs, "COUNT")
        final_mask = Con((final_value == 0) & (final_count < min_final_area_px), 255, final_mask)

        final_mask.save(output_separated)
        print(f"✅ Success! Grid-seeded separated mask saved to: {output_separated}")

        # -----------------------------------------------------
        # PART 5: composite the 4-band mosaic (RGB + separated mask, coded 0/1)
        # -----------------------------------------------------
        print("Step 9: Compositing final 4-band mosaic...")
        final_band4 = Con(final_mask == 0, 1, 0)  # 1 = tree, 0 = background/separation (as in the original)

        temp_band4_path = os.path.join(output_folder, "temp_band4_separated.tif")
        final_band4.save(temp_band4_path)

        band1_path = input_4band + r"\Band_1"
        band2_path = input_4band + r"\Band_2"
        band3_path = input_4band + r"\Band_3"

        arcpy.management.CompositeBands(
            [band1_path, band2_path, band3_path, temp_band4_path],
            output_mosaic_4band
        )
        print(f"✅ 4-band mosaic saved to: {output_mosaic_4band}")
        print("   Band 1-3 = RGB (original)  |  Band 4 = separated segmentation mask (0/1)")

        # -----------------------------------------------------
        # PART 6: save the grid parameters for documentation/reproduction (not needed to
        # use the fixed partition, but useful for debugging/QA)
        # -----------------------------------------------------
        grid_params = {
            "angle_deg": angle_deg,
            "period_u_small": period_u, "phase_u_small": phase_u,
            "period_v_small": period_v, "phase_v_small": phase_v,
            "downsample_factor": f,
            "dynamic_axis": DYNAMIC_AXIS,
            "n_trees": n_seeds_est,
        }
        with open(output_grid_params, "w", encoding="utf-8") as fjson:
            json.dump(grid_params, fjson, ensure_ascii=False, indent=2)
        print(f"✅ Grid parameters saved: {output_grid_params}")

        # clean up intermediate files
        # note: temp_seed_path (the seed positions) is kept;
        # it is the "source" of Tree_Zones_Master and useful if the fixed partition
        # has to be rebuilt in the future.
        try:
            arcpy.management.Delete(temp_band4_path)
            arcpy.management.Delete(temp_binary_path)
        except Exception:
            pass

except Exception as e:
    print(f"❌ Error during processing: {e}")

finally:
    arcpy.CheckInExtension("Spatial")
    arcpy.env.addOutputsToMap = True
