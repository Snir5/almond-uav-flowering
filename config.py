"""Central path configuration. Every script reads its inputs through this module.

Override any location with an environment variable, e.g.
    DATA_ROOT=/path/to/data RAW_ROOT=/path/to/raw python src/analysis/paper_stats.py
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent

# Derived tables distributed with this repository (see data/README.md)
DATA_ROOT = Path(os.environ.get("DATA_ROOT", REPO_ROOT / "data"))
# Field and third-party records that are available on request only (not distributed)
RESTRICTED_ROOT = Path(os.environ.get("RESTRICTED_ROOT", REPO_ROOT / "data_restricted"))
# Imagery, registered mosaics, tree-zone raster, annotated image dataset (not distributed)
RAW_ROOT = Path(os.environ.get("RAW_ROOT", REPO_ROOT / "raw"))
# Everything the scripts write
OUTPUT_ROOT = Path(os.environ.get("OUTPUT_ROOT", REPO_ROOT / "outputs"))
# Trained segmentation weights (epoch-17 checkpoint)
MODEL_PATH = Path(os.environ.get("MODEL_PATH", REPO_ROOT / "models" / "best_model.pth"))

SEASONS = (2021, 2022, 2023, 2024)
CULTIVARS = ("UEF", "53", "54")
CRS_EPSG = 32636  # projection of the mosaics and field records (not of the distributed tables)

# Coordinates in data/ are in a local metric frame: the projected coordinates of the mosaics translated to an
# origin that is not distributed (x_local = X - x0, y_local = Y - y0). Distances and directions are preserved, so
# every statistic computed from the tables is unchanged. Scripts that read the mosaics or field records need that
# origin, supplied on request as RESTRICTED_ROOT/local_origin.json ({"x0": ..., "y0": ...}).
LOCAL_ORIGIN_JSON = RESTRICTED_ROOT / "local_origin.json"

# Plot A boundary (analysis plot), corners in the local frame, measured on the 2023 mosaic
PLOT_A_LOCAL = [(146.69, 414.25), (375.00, 355.50), (273.83, 52.97), (91.15, 156.32)]

# Expected layout of RAW_ROOT (not distributed)
TREE_ZONES_RASTER = RAW_ROOT / "tree_zones" / "Tree_Zones_Master.tif"          # 2021 reference tree-zone raster
MOSAICS = {y: RAW_ROOT / "mosaics" / str(y) / "Final_Orthomosaic_4Band.tif" for y in SEASONS}  # R, G, B, tree mask
TEST_SET_DIR = RAW_ROOT / "annotated_dataset" / "test"                          # COCO export, 18 test images
SURVEY_IMAGES_DIR = RAW_ROOT / "survey_images"                                  # <flight date>/ original survey JPGs

# Expected layout of RESTRICTED_ROOT (available on request)
RTK_POSITIONS_CSV = RESTRICTED_ROOT / "rtk_tree_positions.csv"                  # tree_id, latitude, longitude (WGS 84)
SURVEY_2021_CSV = RESTRICTED_ROOT / "phenology_survey_2021_20trees.csv"         # 2021 tree-level phenology survey
T50_CSV = RESTRICTED_ROOT / "t50_climate.csv"                                   # cultivar-season t50 (growers' survey)
GROWERS_SURVEY_DIR = RESTRICTED_ROOT / "growers_phenology"                      # growers' bud-and-bloom scores
STATION_DIR = RESTRICTED_ROOT / "climate_station"                               # 10-min station records per season
LAB_CROWNS_2023 = RESTRICTED_ROOT / "lab_crowns_2023.gpkg"                      # collaborating laboratory crown map


def local_origin():
    """Return (x0, y0) of the local frame; needs RESTRICTED_ROOT/local_origin.json (available on request)."""
    import json
    if not LOCAL_ORIGIN_JSON.exists():
        raise FileNotFoundError(f"{LOCAL_ORIGIN_JSON} not found: the local-frame origin is needed to work with the "
                                "mosaics or field records and is available on request")
    o = json.load(open(LOCAL_ORIGIN_JSON))
    return float(o["x0"]), float(o["y0"])


def to_local(x, y):
    """Projected mosaic coordinates -> local frame of the distributed tables."""
    x0, y0 = local_origin()
    return x - x0, y - y0


def to_projected(x, y):
    """Local frame of the distributed tables -> projected mosaic coordinates."""
    x0, y0 = local_origin()
    return x + x0, y + y0


def plot_a_polygon_projected():
    """Plot A corners in the projected frame of the mosaics."""
    return [to_projected(x, y) for x, y in PLOT_A_LOCAL]


def out_dir(*parts):
    """Return OUTPUT_ROOT/parts, created if needed."""
    p = OUTPUT_ROOT.joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p
