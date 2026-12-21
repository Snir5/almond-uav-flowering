"""Stage 3, step 1 (Python with GDAL; run on the ArcGIS Pro machine). Convert the season's reference orthomosaic to an
8-bit RGB registration reference (bands 3, 2, 1; 2nd to 98th percentile linear stretch per band). Paper 2.5.2."""
import os
# Season working folder on the ArcGIS Pro machine (set SEASON_WORK_DIR, e.g. D:\\uav\\2024_02_29)
WORK_DIR = os.environ.get("SEASON_WORK_DIR", r"C:\path\to\season_work_dir")
from osgeo import gdal
import numpy as np

input_raster  = os.path.join(WORK_DIR, r"Mosaic_Reference.tif")
output_raster = os.path.join(WORK_DIR, r"Mosaic_Reference_RGB_Fixed.tif")

ds = gdal.Open(input_raster)

print("Reading R(3), G(2), B(1)...")
red   = ds.GetRasterBand(3).ReadAsArray().astype(np.float32)
green = ds.GetRasterBand(2).ReadAsArray().astype(np.float32)
blue  = ds.GetRasterBand(1).ReadAsArray().astype(np.float32)

geo  = ds.GetGeoTransform()
proj = ds.GetProjection()
ds = None

def stretch_to_uint8(band_data, name="band", low_pct=2, high_pct=98):
    valid = band_data[band_data > 0]
    if len(valid) == 0:
        return np.zeros_like(band_data, dtype=np.uint8)
    lo = np.percentile(valid, low_pct)
    hi = np.percentile(valid, high_pct)
    print(f"  {name}: {lo:.4f} -> {hi:.4f}")
    return np.clip((band_data - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)

print("Stretching to uint8...")
red_u8   = stretch_to_uint8(red,   "Red  (band3)")
green_u8 = stretch_to_uint8(green, "Green(band2)")
blue_u8  = stretch_to_uint8(blue,  "Blue (band1)")

print("Writing RGB Fixed...")
driver = gdal.GetDriverByName('GTiff')
out_ds = driver.Create(
    output_raster, red_u8.shape[1], red_u8.shape[0], 3, gdal.GDT_Byte,
    options=['COMPRESS=LZW', 'TILED=YES', 'BIGTIFF=YES']
)
out_ds.SetGeoTransform(geo)
out_ds.SetProjection(proj)
out_ds.GetRasterBand(1).WriteArray(red_u8)
out_ds.GetRasterBand(2).WriteArray(green_u8)
out_ds.GetRasterBand(3).WriteArray(blue_u8)
out_ds.GetRasterBand(1).SetColorInterpretation(gdal.GCI_RedBand)
out_ds.GetRasterBand(2).SetColorInterpretation(gdal.GCI_GreenBand)
out_ds.GetRasterBand(3).SetColorInterpretation(gdal.GCI_BlueBand)
out_ds.FlushCache()
out_ds = None

print(f"Done! -> {output_raster}")
