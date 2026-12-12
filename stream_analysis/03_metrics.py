"""Step 3. Steepness per 1 km segment and per basin, concavity per basin (two methods),
flow direction, and the GIS layers.

Reads the step 2 tables. Writes segments.csv, basins.csv and streams.gpkg.
"""
from itertools import combinations
from math import comb

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.features import shapes

from methods import disorder, group_slope, load_config, log, slope_area, theta_values

cfg, out = load_config()
crs, seg_m, cc = cfg["dem"]["work_crs"], cfg["ksn"]["segment_m"], cfg["concavity"]
thetas = theta_values(cfg)
nodes = pd.read_csv(out / "channel_nodes.csv")                 # row i is node i
chi_grid = np.load(out / "chi_grid.npy")
assert (nodes.node == nodes.index).all() and len(chi_grid) == len(nodes)


def azimuth(dx, dy):
    """Compass bearing (degrees clockwise from north) of the vector (dx east, dy north)."""
    return np.degrees(np.arctan2(dx, dy)) % 360


# ---- 1 km segments: each path is cut into consecutive pieces measured up from its downstream end ----
along = nodes.dist_m - nodes.groupby("path").dist_m.transform("min")
piece = (along // seg_m).astype(int)
complete = (piece + 1) * seg_m <= along.groupby(nodes.path).transform("max")
sn = nodes[complete].assign(piece=piece[complete]).sort_values(["path", "piece", "dist_m"])
sn["segment"] = sn.groupby(["path", "piece"], sort=False).ngroup()
ksn, r2, n_nodes = group_slope(sn.segment.to_numpy(), sn.chi.to_numpy(), sn.z.to_numpy())
g = sn.groupby("segment")
lo, hi = g.first(), g.last()                                   # downstream and upstream end nodes
segments = pd.DataFrame(dict(
    segment=lo.index, basin=lo.basin, path=lo.path, strahler=lo.strahler, trunk=lo.trunk,
    x=g.x.mean().round(1), y=g.y.mean().round(1), lon=g.lon.mean().round(6), lat=g.lat.mean().round(6),
    easting_km=(g.x.mean() / 1e3).round(3), dist_outlet_km=(lo.dist_m / 1e3).round(3), length_m=(hi.dist_m - lo.dist_m).round(1),
    z_mean=g.z.mean().round(1), drop_m=(hi.z - lo.z).round(2), area_km2=g.area_km2.median(),
    ksn=np.round(ksn, 4) + 0, ksn_r2=r2, n_nodes=n_nodes.astype(int), azimuth=azimuth(lo.x - hi.x, lo.y - hi.y).round(1))).reset_index(drop=True)

# Steepness again at other reference concavities (sensitivity check). Chi for each comes from step 2's grid.
def ksn_at(j, groups, rows):
    return group_slope(groups, chi_grid[rows, j].astype(float), nodes.z.to_numpy()[rows])[0]


alt = {}
for t in [cfg["ksn"]["theta_ref"], *cfg["ksn"].get("theta_sensitivity", [0.3, 0.6])]:
    j = int(np.argmin(np.abs(thetas - t)))
    assert np.isclose(thetas[j], t), f"{t} is not on concavity.theta_grid"
    alt[f"ksn_theta_{t:g}".replace(".", "p")] = j
j_ref = alt.pop(next(iter(alt)))                               # self-check: the grid reproduces the main ksn
assert np.allclose(ksn_at(j_ref, sn.segment.to_numpy(), sn.node.to_numpy()), ksn, rtol=1e-3, atol=1e-3)
for c, j in alt.items():
    segments[c] = np.round(ksn_at(j, sn.segment.to_numpy(), sn.node.to_numpy()), 4) + 0
segments.to_csv(out / "segments.csv", index=False)

# ---- basins ----
basins = pd.read_csv(out / "basins_base.csv").set_index("basin")
gb = nodes.groupby("basin")
codes = gb.ngroup().to_numpy()
ksn_b, r2_b, n_b = group_slope(codes, nodes.chi.to_numpy(), nodes.z.to_numpy())
first = gb.basin.first()                                       # basin ids in group order
basins.loc[first.to_numpy(), ["ksn", "ksn_r2", "n_channel_nodes"]] = np.column_stack([ksn_b, r2_b, n_b])
for c, j in alt.items():
    basins.loc[first.to_numpy(), c] = ksn_at(j, codes, nodes.node.to_numpy())
sg = segments.groupby("basin").ksn
basins["ksn_segment_mean"], basins["ksn_segment_median"], basins["n_segments"] = sg.mean(), sg.median(), sg.size()
basins["n_segments"] = basins.n_segments.fillna(0).astype(int)

links = nodes[nodes.down >= 0]                                  # one row per channel link: node -> its downstream node
dn = nodes.loc[links.down]
link = pd.DataFrame(dict(basin=links.basin.to_numpy(), dx=dn.x.to_numpy() - links.x.to_numpy(), dy=dn.y.to_numpy() - links.y.to_numpy(),
                         drop=links.z.to_numpy() - dn.z.to_numpy(), length=links.dist_m.to_numpy() - dn.dist_m.to_numpy(),
                         area=links.area_km2.to_numpy() * 1e6, trunk=links.trunk.to_numpy()))
v = link.groupby("basin")[["dx", "dy", "length"]].sum()
basins["channel_km"] = v.length / 1e3
basins["azimuth_mean"] = azimuth(v.dx, v.dy).round(1)           # direction of the summed link vectors
basins["azimuth_strength"] = np.hypot(v.dx, v.dy) / v.length    # 1 = every link points the same way
vt = link[link.trunk == 1].groupby("basin")[["dx", "dy", "length"]].sum()
basins["trunk_km"] = vt.length / 1e3
basins["trunk_azimuth"] = azimuth(vt.dx, vt.dy).round(1)        # straight line from trunk head to outlet
basins["easting_km"], basins["outlet_easting_km"] = basins.centroid_x / 1e3, basins.outlet_x / 1e3

# Concavity, basin by basin.
link_rows = link.groupby("basin").indices
node_rows = gb.indices
rows = []
for b in basins.index:
    L = link.iloc[link_rows[b]] if b in link_rows else link.iloc[:0]
    th_sa, ks_sa, r2_sa, nb = slope_area(L.area.to_numpy(), L["drop"].to_numpy(), L.length.to_numpy(), cc["sa_bin_width_log10"]) if len(L) else (np.nan, np.nan, np.nan, 0)

    idx = node_rows[b]
    chi, z, path = chi_grid[idx], nodes.z.to_numpy()[idx], nodes.path.to_numpy()[idx]
    d = disorder(chi, z)
    trunk_path = path[nodes.trunk.to_numpy()[idx] == 1][0]
    tribs = np.setdiff1d(path, trunk_path)
    best = []
    if len(tribs) >= 3:
        if comb(len(tribs), 3) <= cc["chi_max_combinations"]:
            sets = list(combinations(tribs, 3))
        else:                                                   # seeded per basin, so the draw does not depend on processing order
            rng = np.random.default_rng([cc["random_seed"], int(b)])
            sets = [rng.choice(tribs, 3, replace=False) for _ in range(cc["chi_max_combinations"])]
        for trio in sets:
            m = np.isin(path, [trunk_path, *trio])
            best.append(thetas[np.nanargmin(disorder(chi[m], z[m]))])
    q = np.percentile(best, [25, 50, 75]) if best else [np.nan] * 3
    k = int(np.nanargmin(d)) if np.isfinite(d).any() else -1
    rows.append(dict(basin=b, theta_sa=th_sa, ks_sa=ks_sa, theta_sa_r2=r2_sa, theta_sa_bins=nb, theta_sa_ok=nb >= cc["sa_min_bins"],
                     theta_chi=thetas[k] if k >= 0 else np.nan, theta_chi_disorder=d[k] if k >= 0 else np.nan,
                     theta_chi_at_grid_end=k in (0, len(thetas) - 1), theta_chi_q25=q[0], theta_chi_median=q[1], theta_chi_q75=q[2],
                     n_tributaries=len(tribs), n_combinations=len(best), theta_chi_ok=len(tribs) >= cc["chi_min_tributaries"]))
basins = basins.join(pd.DataFrame(rows).set_index("basin"))

kp = pd.read_csv(out / "knickpoints.csv")
basins["n_knickpoints"] = kp.groupby("basin").size().reindex(basins.index, fill_value=0)
basins["has_knickpoint"] = basins.n_knickpoints > 0
basins.reset_index().to_csv(out / "basins.csv", index=False)

# ---- GIS layers (one GeoPackage; opens in QGIS and ArcGIS) ----
gpkg = out / "streams.gpkg"
gpkg.unlink(missing_ok=True)
with rasterio.open(out / "basins.tif") as r:
    grid, T = r.read(1), r.transform
polys = gpd.GeoDataFrame([(int(v), shapely.geometry.shape(s)) for s, v in shapes(grid, mask=grid > 0, transform=T)],
                         columns=["basin", "geometry"], crs=crs).dissolve("basin")
polys.join(basins).to_file(gpkg, layer="basins")
gpd.GeoDataFrame(segments, geometry=shapely.linestrings(sn[["x", "y"]].to_numpy(), indices=sn.segment.to_numpy()), crs=crs).to_file(gpkg, layer="segments_1km")
tr = nodes[nodes.trunk == 1].sort_values(["basin", "dist_m"])
tr = tr[tr.groupby("basin").basin.transform("size") > 1]
gpd.GeoDataFrame(dict(basin=tr.basin.unique()), geometry=shapely.linestrings(tr[["x", "y"]].to_numpy(), indices=tr.groupby("basin").ngroup().to_numpy()), crs=crs).to_file(gpkg, layer="trunks")
for name in ("outlets_all", "knickpoints"):
    t = pd.read_csv(out / f"{name}.csv")
    gpd.GeoDataFrame(t, geometry=gpd.points_from_xy(t.x, t.y), crs=crs).to_file(gpkg, layer=name)

# Where the segments with no elevation drop sit: the evidence for (or against) a base level above sea level.
band = pd.cut(segments.z_mean, [-np.inf, 2, 5, 10, 20, 30, 50, 100, 200, 500, np.inf], right=False)
flat = segments.groupby(band, observed=False).ksn.agg(n_segments="size", n_ksn_zero=lambda v: int((v == 0).sum()))
flat["share_ksn_zero"] = (flat.n_ksn_zero / flat.n_segments).round(3)
flat.rename_axis("mean_elevation_m").reset_index().to_csv(out / "zero_ksn_by_elevation.csv", index=False)

log(out, "\n## Step 3 - steepness, concavity, flow direction")
log(out, f"- {len(segments):,} complete {seg_m} m segments in {segments.basin.nunique()} basins; "
         f"median ksn {segments.ksn.median():.1f} (theta_ref {cfg['ksn']['theta_ref']}, A0 {cfg['ksn']['a0_m2']} m2); {(segments.ksn == 0).sum()} segments have ksn = 0 (no elevation drop).")
log(out, "- Share of segments with ksn = 0 by mean elevation (zero_ksn_by_elevation.csv): " + "; ".join(f"{i} m {r.share_ksn_zero:.0%} of {r.n_segments:.0f}" for i, r in flat[flat.n_segments > 0].iterrows()) + ".")
log(out, f"- Basins: {len(basins)}; with no complete segment: {(basins.n_segments == 0).sum()}.")
log(out, f"- Slope-area concavity: computed for {basins.theta_sa.notna().sum()} basins, {basins.theta_sa_ok.sum()} pass the >= {cc['sa_min_bins']} bins rule "
         f"(median theta of those {basins.theta_sa[basins.theta_sa_ok].median():.2f}).")
log(out, f"- Chi-disorder concavity: computed for {basins.theta_chi.notna().sum()} basins, {basins.theta_chi_ok.sum()} pass the >= {cc['chi_min_tributaries']} tributaries rule "
         f"(median of their theta_chi_median {basins.theta_chi_median[basins.theta_chi_ok].median():.2f}); {(basins.theta_chi_at_grid_end & basins.theta_chi_ok).sum()} of those sit at an end of the tested range "
         f"{thetas[0]}-{thetas[-1]}; {(basins.n_combinations == cc['chi_max_combinations']).sum()} basins hit the {cc['chi_max_combinations']}-combination cap.")
