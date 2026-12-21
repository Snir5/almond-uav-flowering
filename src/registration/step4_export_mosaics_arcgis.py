# ==========================================
# export_mosaics_to_tif.py
#
# Purpose: export (CopyRaster) the mosaic datasets that were already built
# (Mosaic_4Band, Mosaic_RGB in Mosaics.gdb, by build_mosaics_combined.py)
# to standard GeoTIFF files, with the same layout as 2021:
#   4band_mosaic/Final_Exports_<year>_<date>/Final_Orthomosaic_4Band.tif
#   4band_mosaic/Final_Exports_<year>_<date>/Final_Orthomosaic_RGB.tif
#
# so that the EBI pipeline (apply_fixed_zones_yearly.py, plot_ebi_heatmaps.py, etc.)
# can read the new mosaic.
#
# Run after the mosaic datasets have been built successfully.
# ==========================================

import arcpy
import os
# Season working folder on the ArcGIS Pro machine (set SEASON_WORK_DIR, e.g. D:\\uav\\2024_02_29)
WORK_DIR = os.environ.get("SEASON_WORK_DIR", r"C:\path\to\season_work_dir")

# ==========================================
# CONFIGURATION - update as needed
# ==========================================
gdb_path          = os.path.join(WORK_DIR, r"Mosaics\Mosaics.gdb")
mosaic_4band_name = "Mosaic_4Band"
mosaic_rgb_name   = "Mosaic_RGB"

# Final export folder - same layout as 2021
# (.../4band_mosaic/Final_Exports_<year>_<date>/Final_Orthomosaic_*.tif)
EXPORT_DATE_SUFFIX = "2024_XX_XX"  # e.g. "2024_02_29", as in earlier seasons
final_export_folder = os.path.join(
    os.environ.get("MOSAIC_EXPORT_ROOT", os.path.join(WORK_DIR, "4band_mosaic")), f"Final_Exports_{EXPORT_DATE_SUFFIX}"
)
final_4band_tif = os.path.join(final_export_folder, "Final_Orthomosaic_4Band.tif")
final_rgb_tif   = os.path.join(final_export_folder, "Final_Orthomosaic_RGB.tif")

arcpy.env.overwriteOutput = True
os.makedirs(final_export_folder, exist_ok=True)


# ==========================================
# EXPORT: mosaic dataset -> standard GeoTIFF (CopyRaster)
# ==========================================
def export_mosaic_to_tif(mosaic_path, out_tif, pixel_type="8_BIT_UNSIGNED"):
    if not arcpy.Exists(mosaic_path):
        print(f"  ❌ Mosaic dataset not found: {mosaic_path}")
        return None
    print(f"  Exporting {mosaic_path} -> {out_tif} ...")
    try:
        arcpy.management.CopyRaster(
            in_raster=mosaic_path,
            out_rasterdataset=out_tif,
            pixel_type=pixel_type,
            format="TIFF"
        )
        print(f"  ✅ Exported: {out_tif}\n")
        return out_tif
    except Exception as e:
        print(f"  ❌ Export failed for {mosaic_path}: {e}\n")
        return None


# ==========================================
# EXECUTION
# ==========================================
path_4band = os.path.join(gdb_path, mosaic_4band_name)
path_rgb   = os.path.join(gdb_path, mosaic_rgb_name)

print("Exporting mosaic datasets to final GeoTIFFs...")
exported_4band = export_mosaic_to_tif(path_4band, final_4band_tif, pixel_type="8_BIT_UNSIGNED")
exported_rgb   = export_mosaic_to_tif(path_rgb, final_rgb_tif, pixel_type="8_BIT_UNSIGNED")

print(f"{'='*50}")
print(f"DONE")
print(f"  4-Band GeoTIFF: {exported_4band}")
print(f"  RGB GeoTIFF:    {exported_rgb}")
print(f"{'='*50}")
