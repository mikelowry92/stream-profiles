"""Step 1. Put the combined DEM on a metric grid and separate land from sea.

Writes dem_work.tif (land elevations, everything else NaN), mask.tif
(0 outside the DEM, 1 land, 2 sea that reaches the DEM's southern edge, 3 enclosed
hole kept as land at sea level, 4 other sea)
and provenance.json.
"""
import datetime
import hashlib
import importlib.metadata as md
import json
import platform
import subprocess

import numpy as np
import rasterio
from rasterio.features import geometry_mask, rasterize
from rasterio.windows import Window, bounds as window_bounds
from rasterio.warp import Resampling, calculate_default_transform, reproject, transform_geom
from scipy import ndimage
from shapely.geometry import LineString, box, mapping

from methods import HERE, load_config, log

cfg, out = load_config()
c = cfg["dem"]
src_path = (HERE / cfg["input"]["dem"]).resolve()

sha = hashlib.sha256()
with open(src_path, "rb") as f:
    while chunk := f.read(1 << 24):
        sha.update(chunk)

with rasterio.open(src_path) as src:
    src_info = dict(file=src_path.name, bytes=src_path.stat().st_size, sha256=sha.hexdigest(), crs=str(src.crs),
                    width=src.width, height=src.height, cell=src.res, bounds=list(src.bounds), nodata=src.nodata, dtype=src.dtypes[0])
    T, w, h = calculate_default_transform(src.crs, c["work_crs"], src.width, src.height, *src.bounds, resolution=c["cell_m"])
    z = np.full((h, w), np.nan, "float32")
    reproject(rasterio.band(src, 1), z, dst_transform=T, dst_crs=c["work_crs"], dst_nodata=np.nan, resampling=Resampling[c["resampling"]])
    # The rectangle that holds all cells with a value, drawn on the working grid, tells "sea" apart from
    # "beyond the DEM". The file's own rectangle will not do: a mosaic can be padded with empty cells.
    has_row, has_col = np.zeros(src.height, bool), np.zeros(src.width, bool)
    for _, win in src.block_windows(1):
        valid = src.read_masks(1, window=win) > 0
        has_row[win.row_off:win.row_off + win.height] |= valid.any(1)
        has_col[win.col_off:win.col_off + win.width] |= valid.any(0)
    r_, c_ = np.flatnonzero(has_row), np.flatnonzero(has_col)
    data_bounds = window_bounds(Window(c_[0], r_[0], c_[-1] - c_[0] + 1, r_[-1] - r_[0] + 1), src.transform)
    src_info["data_bounds"] = list(data_bounds)
    # shortcut: if the sea is stored as nodata, this rectangle ends at the outermost land instead of the true
    # data edge, so a basin at that extreme point is flagged as cut; pass the true extent in config if that bites.
    extent = box(*data_bounds)
    extent = transform_geom(src.crs, c["work_crs"], mapping(extent.segmentize(extent.length / 4000)))
    south_edge = LineString([(data_bounds[0], data_bounds[1]), (data_bounds[2], data_bounds[1])])
    south_edge = transform_geom(src.crs, c["work_crs"], mapping(south_edge.segmentize(south_edge.length / 1000)))
inside = geometry_mask([extent], (h, w), T, invert=True)

land = inside & np.isfinite(z) & (z > c["sea_level_m"])
sea_values, sea_empty = (inside & (z <= c["sea_level_m"])).sum(), (inside & np.isnan(z)).sum()
labels, _ = ndimage.label(~land, np.ones((3, 3)))                 # 8-connected, like D8 flow
edge_labels = np.unique(np.concatenate([labels[0], labels[-1], labels[:, 0], labels[:, -1]]))
open_water = np.isin(labels, edge_labels[edge_labels > 0])       # not-land that connects to the edge of the grid
del labels
# Sea bodies are told apart by whether they touch the southern edge of the data (within two cells of it).
# shortcut: water that leaves the DEM through another edge without joining the southern sea inside the DEM
# (e.g. a strait at the east edge) counts as "other sea"; add a hand-drawn polygon if such basins are wanted.
seas, _ = ndimage.label(inside & ~land, np.ones((3, 3)))
near_south = ndimage.binary_dilation(rasterize([south_edge], (h, w), transform=T, all_touched=True).astype(bool), np.ones((3, 3)), iterations=2)
south_ids = np.unique(seas[near_south])
south_sea = np.isin(seas, south_ids[south_ids > 0])
del seas
mask = np.select([land, ~inside, south_sea, open_water], [1, 0, 2, 4], 3).astype("uint8")
# Enclosed holes (water bodies or voids cut off from the open sea) become flat land at sea level,
# so that flow is routed across them instead of ending there.
z[mask >= 2] = c["sea_level_m"]
z[mask % 2 == 0] = np.nan

prof = dict(driver="GTiff", width=w, height=h, count=1, crs=c["work_crs"], transform=T, compress="deflate", tiled=True)
with rasterio.open(out / "dem_work.tif", "w", dtype="float32", nodata=np.nan, **prof) as dst:
    dst.write(z, 1)
with rasterio.open(out / "mask.tif", "w", dtype="uint8", **prof) as dst:
    dst.write(mask, 1)

try:
    code = subprocess.run(["git", "describe", "--always", "--dirty"], cwd=HERE, capture_output=True, text=True, check=True).stdout.strip()
except Exception:
    code = "not-a-git-checkout"
pkgs = ("topotoolbox", "numpy", "scipy", "pandas", "rasterio", "pyproj", "geopandas", "shapely", "pyogrio", "matplotlib")
(out / "provenance.json").write_text(json.dumps(dict(
    run_started=datetime.datetime.now().isoformat(timespec="seconds"), code_version=code, dem=src_info, config=cfg,
    software=dict(python=platform.python_version(), **{p: md.version(p) for p in pkgs})), indent=2))

km2 = c["cell_m"] ** 2 / 1e6
log(out, "# Run log\n\nWhat this run did, step by step. Method choices are explained in DECISIONS.md.\n\n## Step 1 - DEM preparation", new=True)
log(out, f"- Input `{src_path.name}`: {src_info['width']} x {src_info['height']} cells, CRS {src_info['crs']}, "
         f"cell {src_info['cell'][0]:.6g} x {src_info['cell'][1]:.6g} (CRS units), nodata {src_info['nodata']}, sha256 `{sha.hexdigest()}`.")
log(out, f"- Cells with a value span {', '.join(f'{v:.5f}' for v in data_bounds)} (west, south, east, north); the file spans "
         f"{', '.join(f'{v:.5f}' for v in src_info['bounds'])}. Everything outside the first rectangle is treated as beyond the DEM.")
log(out, f"- Reprojected to {c['work_crs']} at {c['cell_m']} m with '{c['resampling']}' resampling: {w} x {h} cells.")
log(out, f"- Land {land.sum() * km2:,.0f} km2; sea that reaches the southern edge of the data {(mask == 2).sum() * km2:,.0f} km2; other sea {(mask == 4).sum() * km2:,.0f} km2; "
         f"enclosed holes (nodata or <= {c['sea_level_m']} m, surrounded by land; kept as flat land at sea level) {(mask == 3).sum() * km2:,.1f} km2.")
log(out, f"- Not-land inside the data rectangle: {sea_values * km2:,.0f} km2 are cells with a value <= {c['sea_level_m']} m, {sea_empty * km2:,.0f} km2 are empty (nodata) cells.")
log(out, f"- Code version `{code}`.")
