"""Step 2. Flow routing, stream network, basin selection, stream profiles, knickpoints.

Uses TopoToolbox for every routing and network operation. Writes outlets_all.csv,
basins_base.csv, basins.tif, channel_nodes.csv, chi_grid.npy and knickpoints.csv.
"""
import numpy as np
import pandas as pd
import rasterio
import topotoolbox as tt
from pyproj import Transformer
from scipy import ndimage

from methods import load_config, log, theta_values

cfg, out = load_config()
dem = tt.read_tif(str(out / "dem_work.tif"))
with rasterio.open(out / "mask.tif") as r:
    mask, prof = r.read(1), r.profile
cell, T = dem.cellsize, dem.transform
to_lonlat = Transformer.from_crs(cfg["dem"]["work_crs"], "EPSG:4326", always_xy=True)

# D8 flow directions (sinks carved/filled by TopoToolbox defaults), drainage area, channel network.
fd = tt.FlowObject(dem)
acc = fd.flow_accumulation()                                   # upstream area in cells
s = tt.StreamObject(fd, units="km2", threshold=cfg["basins"]["min_area_km2"])
basin_grid = fd.drainagebasins().z


def node_table(s):
    rows, cols = np.unravel_index(s.stream, dem.shape)
    return rows, cols, T.c + (cols + 0.5) * T.a, T.f + (rows + 0.5) * T.e


# Classify every channel outlet, then keep the basins that drain to the south coast.
rows, cols, x, y = node_table(s)
o = np.flatnonzero(s.streampoi("outlets"))
lon, lat = to_lonlat.transform(x[o], y[o])
outlets = pd.DataFrame(dict(basin=basin_grid[rows[o], cols[o]], x=x[o], y=y[o], lon=lon, lat=lat,
                            area_km2=acc.z[rows[o], cols[o]] * cell**2 / 1e6))
assert outlets.basin.is_unique
near = np.ones((3, 3), bool)
at_sea = ndimage.binary_dilation(mask == 2, near)[rows[o], cols[o]]         # the sea that reaches the DEM's southern edge
at_other_sea = ndimage.binary_dilation(mask == 4, near)[rows[o], cols[o]]
dem_edge = ndimage.binary_dilation(mask == 0, near)
dem_edge[[0, -1], :] = dem_edge[:, [0, -1]] = True
cut = np.isin(outlets.basin, np.unique(basin_grid[dem_edge & (mask % 2 == 1)]))
b = cfg["basins"]
in_box = (lat <= b.get("outlet_lat_max", np.inf)) & (lon >= b.get("outlet_lon_min", -np.inf)) & (lon <= b.get("outlet_lon_max", np.inf))
outlets["status"] = np.select([cut, at_sea & in_box, at_sea, at_other_sea], ["cut_by_dem_edge", "selected", "sea_outside_limits", "other_sea"], "not_at_sea")
outlets.to_csv(out / "outlets_all.csv", index=False)
selected = outlets[outlets.status == "selected"]
selected = selected.assign(coast_basin=selected.basin)
n_coast = len(selected)

# Keep only the channels of the selected basins; all node attributes below are for that network.
s = s.subgraph(np.isin(basin_grid[rows, cols], selected.basin))

# Optional uniform base level (as TAK's 'min_elevation'; Forte & Whipple, 2019): keep only channels at or above
# it. Every channel that crosses it becomes an outlet with its own basin; drainage areas are unchanged.
base_level = b.get("base_level_m", 0.0)
if base_level > 0:
    s = s.subgraph(tt.imposemin(s, dem) >= base_level)
    rows, cols, x, y = node_table(s)
    o = np.flatnonzero(s.streampoi("outlets"))
    coast = basin_grid[rows[o], cols[o]]
    basin_grid = fd.drainagebasins(outlets=s.stream[o]).z     # labels 1..k in outlet order, 0 elsewhere
    lon, lat = to_lonlat.transform(x[o], y[o])
    selected = pd.DataFrame(dict(basin=basin_grid[rows[o], cols[o]], x=x[o], y=y[o], lon=lon, lat=lat,
                                 area_km2=acc.z[rows[o], cols[o]] * cell**2 / 1e6, status="selected", coast_basin=coast))
    assert selected.basin.is_unique and (selected.basin > 0).all()
    s = s.subgraph(basin_grid[rows, cols] > 0)                # drops channels left with a single node: no length to measure
rows, cols, x, y = node_table(s)
n, src, tgt = s.stream.size, np.asarray(s.source), np.asarray(s.target)
lon, lat = to_lonlat.transform(x, y)
area = acc.z[rows, cols].astype(float) * cell**2
dist = s.distance().astype(float)                              # along-channel distance from the outlet
z = tt.imposemin(s, dem).astype(float)                         # elevations forced to never rise downstream
k = cfg["ksn"]
chi = s.chitransform(acc, a0=k["a0_m2"], mn=k["theta_ref"]).astype(float)
assert (dist[src] > dist[tgt]).all() and (z[src] >= z[tgt]).all() and area.min() >= b["min_area_km2"] * 1e6 * 0.999

down = np.full(n, -1)
down[src] = tgt
# Split the network into paths: at a confluence the path continues up the branch with the larger drainage area.
order = np.lexsort((area[src], tgt))
main_donor = np.full(n, -1)
main_donor[tgt[order]] = src[order]                            # last write per target = its largest-area donor
path = np.arange(n)
for a_, b_ in zip(src, tgt):                                   # edges are ordered upstream to downstream
    if main_donor[b_] == a_:
        path[b_] = path[a_]
head = np.arange(n)                                            # relabel each path by its channel-head node
head[tgt[main_donor[tgt] == src]] = -1
assert (path[head >= 0] == head[head >= 0]).all()
basin = basin_grid[rows, cols]
outlet_path = pd.Series(path[down < 0], index=basin[down < 0])
trunk = path == outlet_path.reindex(basin).to_numpy()

nodes = pd.DataFrame(dict(node=np.arange(n), down=down, basin=basin, path=path, trunk=trunk.astype(int), strahler=s.streamorder().astype(int),
                          x=x.round(1), y=y.round(1), lon=np.round(lon, 6), lat=np.round(lat, 6), z_dem=dem.z[rows, cols].round(2),
                          z=z.round(2), area_km2=(area / 1e6).round(4), dist_m=dist.round(1), chi=chi))
nodes.to_csv(out / "channel_nodes.csv", index=False)

# Chi for every candidate concavity (needed by the chi-based concavity method in step 3).
np.save(out / "chi_grid.npy", np.column_stack([s.chitransform(acc, a0=k["a0_m2"], mn=float(t)) for t in theta_values(cfg)]).astype("float32"))

# Basin raster (selected basins only) and the per-basin quantities that need the full DEM.
keep = np.isin(basin_grid, selected.basin)
basin_grid = np.where(keep, basin_grid, 0)
prof.update(dtype="int32", nodata=0)
with rasterio.open(out / "basins.tif", "w", **prof) as dst:
    dst.write(basin_grid.astype("int32"), 1)
ids = selected.basin.to_numpy()
cy, cx = np.array(ndimage.center_of_mass(keep, basin_grid, ids)).T
zmax = ndimage.maximum(dem.z, basin_grid, ids)
zmin = ndimage.minimum(dem.z, basin_grid, ids)
base = selected.drop(columns="status").rename(columns=dict(x="outlet_x", y="outlet_y", lon="outlet_lon", lat="outlet_lat"))
base = base.assign(centroid_x=T.c + (cx + 0.5) * T.a, centroid_y=T.f + (cy + 0.5) * T.e, z_max=zmax, relief_m=zmax - zmin)
base.to_csv(out / "basins_base.csv", index=False)

# Knickpoints on each basin's trunk channel (TopoToolbox knickpointfinder).
st = s.subgraph(trunk)
kp = st.knickpointfinder(tt.imposemin(st, dem), tolerance=cfg["knickpoints"]["tolerance_m"])
nodes[np.isin(s.stream, st.stream[kp])][["basin", "node", "x", "y", "lon", "lat", "z", "area_km2", "dist_m"]].to_csv(out / "knickpoints.csv", index=False)

log(out, "\n## Step 2 - streams and basins")
log(out, f"- Flow routing on {dem.shape[1]} x {dem.shape[0]} cells; channels where drainage area >= {b['min_area_km2']} km2.")
log(out, f"- {len(outlets)} channel outlets: " + ", ".join(f"{v} {k_}" for k_, v in outlets.status.value_counts().items()) + ".")
sel_coast = outlets[outlets.status == "selected"]
log(out, f"- Selected basins: {n_coast}, total {sel_coast.area_km2.sum():,.0f} km2, largest {sel_coast.area_km2.max():,.0f} km2. "
         f"Rule: the outlet touches the sea that reaches the southern edge of the DEM. Extra limits: latitude <= {b.get('outlet_lat_max', 'unbounded')}, longitude {b.get('outlet_lon_min', 'unbounded')} to {b.get('outlet_lon_max', 'unbounded')}.")
if base_level > 0:
    log(out, f"- Base level {base_level} m: channels below it were dropped. The {n_coast} coastal basins become {len(selected)} basins with outlets at "
             f"{base_level} m, total {selected.area_km2.sum():,.0f} km2, largest {selected.area_km2.max():,.0f} km2 ({selected.coast_basin.nunique()} coastal basins reach that elevation).")
log(out, f"- Channel nodes written: {n:,} ({(dist[src] - dist[tgt]).sum() / 1e3:,.0f} km of channel).")
log(out, f"- Trunk knickpoints at tolerance {cfg['knickpoints']['tolerance_m']} m: {int(kp.sum())} in {nodes.basin[np.isin(s.stream, st.stream[kp])].nunique()} basins.")
