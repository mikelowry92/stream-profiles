"""Step 5. Validation against the streams picked by hand in TecDEM.

For every stream trace stored in the TecDEM project file, ksn is computed three times with the
same formula (slope of elevation against chi, reference concavity from config.toml):
  ksn_tecdem_stored  - from the profile exactly as TecDEM stored it (its elevations, areas, distances)
  ksn_tecdem_profile - same, but with along-channel distance re-measured from the trace coordinates
                       (TecDEM's stored distance adds one cell width per node, diagonal steps included)
  ksn_pipeline       - from this pipeline's channel nodes that lie along the same trace
All three use only the part of the trace that has a pipeline channel within snap_m.
area_ratio is pipeline / TecDEM drainage area along that part (TecDEM worked one tile at a time,
so its areas are cut off where a river enters from a neighbouring tile).
Writes validation_tecdem.csv, a 'tecdem_traces' layer in streams.gpkg and fig8_validation.

If table1_mapping.csv exists next to this script (columns: trace, stream_code, table1_ksn), the
published Table 1 values are added as a third column.
"""
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer
from scipy.io import loadmat
from scipy.spatial import cKDTree

from methods import HERE, linfit, load_config, log, savefig

cfg, out = load_config()
V, theta, a_min = cfg["validation"], cfg["ksn"]["theta_ref"], cfg["basins"]["min_area_km2"]
mat_path = HERE / V["tecdem_stream_mat"]
if not mat_path.exists():
    log(out, f"\n## Step 5 - validation\n- Skipped: {mat_path} not found.")
    raise SystemExit
streams = np.atleast_1d(loadmat(mat_path, squeeze_me=True, struct_as_record=False)["stream"])
info = loadmat(HERE / V["tecdem_info_mat"], squeeze_me=True, struct_as_record=False)["area_info"]
lon0, lat0, px = info.TiePoints.WorldPoints.X, info.TiePoints.WorldPoints.Y, info.PixelScale[0]
to_utm = Transformer.from_crs("EPSG:4326", cfg["dem"]["work_crs"], always_xy=True)   # the tile's "Moznet" datum label is WGS 84

nodes = pd.read_csv(out / "channel_nodes.csv")
tree = cKDTree(nodes[["x", "y"]].to_numpy())
rows, geoms = [], []
for i, s in enumerate(streams, 1):
    # TecDEM stores the raster row in .x and the column in .y, 1-based, ordered from head to mouth.
    r, c = s.x.astype(float) - 1, s.y.astype(float) - 1
    x, y = to_utm.transform(lon0 + (c + 0.5) * px, lat0 - (r + 0.5) * px)
    use = s.area >= a_min                                       # same channel-head rule as the pipeline
    row = dict(trace=i, n_points=len(r), head_x=x[0], head_y=y[0], mouth_x=x[-1], mouth_y=y[-1], length_km=float(s.len[-1] - s.len[0]),
               area_km2_at_mouth=float(s.area[-1]), azimuth=float(np.degrees(np.arctan2(x[-1] - x[0], y[-1] - y[0])) % 360),
               stored_over_measured_length=float((s.len[-1] - s.len[0]) * 1e3 / np.hypot(np.diff(x), np.diff(y)).sum()),
               ksn_tecdem_stored=np.nan, ksn_tecdem_profile=np.nan, ksn_pipeline=np.nan, matched_fraction=0.0, area_ratio=np.nan)
    geoms.append(shapely.LineString(np.column_stack([x, y])))
    if use.sum() > 10:
        a = s.area[use] * 1e6
        z = np.minimum.accumulate(s.elevation[use].astype(float))          # never rising downstream
        dist, idx = tree.query(np.column_stack([x[use], y[use]]))
        m = dist <= V["snap_m"]                                             # trace points that have a pipeline channel node nearby
        row["matched_fraction"] = float(m.mean())
        if m.sum() > 10:                                                    # all three values use the matched stretch only
            for name, step in (("ksn_tecdem_stored", np.diff(s.len[use] * 1e3)), ("ksn_tecdem_profile", np.hypot(np.diff(x[use]), np.diff(y[use])))):
                chi = np.concatenate([np.cumsum((0.5 * (a[1:] ** -theta + a[:-1] ** -theta) * step)[::-1])[::-1], [0]]) * cfg["ksn"]["a0_m2"] ** theta
                row[name] = linfit(chi[m], z[m])[0]
            row["area_ratio"] = float(np.median(nodes.area_km2.to_numpy()[idx[m]] / s.area[use][m]))   # pipeline / TecDEM drainage area
            hit = np.unique(idx[m])
            row["ksn_pipeline"] = linfit(nodes.chi.to_numpy()[hit], nodes.z.to_numpy()[hit])[0]
    rows.append(row)
val = pd.DataFrame(rows)
val["ratio"] = val.ksn_pipeline / val.ksn_tecdem_profile
mapping = HERE / "table1_mapping.csv"
if mapping.exists():
    val = val.merge(pd.read_csv(mapping), on="trace", how="left")
val.to_csv(out / "validation_tecdem.csv", index=False)
gpd.GeoDataFrame(val, geometry=geoms, crs=cfg["dem"]["work_crs"]).to_file(out / "streams.gpkg", layer="tecdem_traces")

ok = val.dropna(subset=["ksn_tecdem_profile", "ksn_pipeline"])
well = (ok.matched_fraction >= 0.9) & ok.area_ratio.between(0.9, 1.1)      # same channel and same drainage area in both
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e7e7e7",
                     "axes.axisbelow": True, "figure.constrained_layout.use": True})
fig, ax = plt.subplots(figsize=(4.6, 4.6))
if len(ok):
    both = pd.concat([ok.ksn_tecdem_profile, ok.ksn_pipeline])
    lim = [0.7 * both[both > 0].min(), 1.4 * both.max()]
    ax.plot(lim, lim, color="#c2c2c2", linewidth=1)
    for sel, face, label in ((well, "#257de0", "same channel and drainage area"), (~well, "white", "partly matched, or drainage area differs")):
        ax.scatter(ok.ksn_tecdem_profile[sel], ok.ksn_pipeline[sel], s=22, facecolors=face, edgecolors="#257de0", linewidths=0.8, zorder=3, label=f"{label} ({sel.sum()})")
    ax.legend(fontsize=7, loc="upper left", frameon=False)
    for _, v in ok.iterrows():
        ax.annotate(int(v.trace), (v.ksn_tecdem_profile, v.ksn_pipeline), xytext=(4, 2), textcoords="offset points", fontsize=6, color="#666666")
    ax.set(xlim=lim, ylim=lim, aspect="equal", xscale="log", yscale="log")
ax.set(xlabel="ksn from the TecDEM profile (distance re-measured)", ylabel="ksn from this pipeline, same trace")
ax.set_title(f"Validation on {len(ok)} hand-picked TecDEM traces (log axes; line is 1:1)", loc="left")
savefig(fig, out, "fig8_validation")

log(out, "\n## Step 5 - validation against TecDEM traces")
log(out, f"- {len(val)} traces in {mat_path.name}; {len(ok)} could be compared (more than 10 points above {a_min} km2 matched to pipeline channels within {V['snap_m']} m).")
if len(ok) > 2:
    log(out, f"- Pipeline / TecDEM-profile ksn ratio: median {ok.ratio.median():.2f}, interquartile range {ok.ratio.quantile(.25):.2f}-{ok.ratio.quantile(.75):.2f}; "
             f"with TecDEM's stored distances instead, median {(ok.ksn_pipeline / ok.ksn_tecdem_stored).median():.2f}; "
             f"TecDEM stored length / length measured along the trace: median {val.stored_over_measured_length.median():.2f}; Spearman rho {ok.ksn_pipeline.corr(ok.ksn_tecdem_profile, method='spearman'):.2f}; median matched fraction {ok.matched_fraction.median():.2f}.")
if well.sum() > 2:
    log(out, f"- {(~ok.area_ratio.between(0.9, 1.1)).sum()} traces have a pipeline drainage area more than 10% different from TecDEM's (area_ratio column).")
    log(out, f"- For the {well.sum()} traces with >= 90% of points matched and drainage area within 10%: ratio median {ok.ratio[well].median():.2f}, range {ok.ratio[well].min():.2f}-{ok.ratio[well].max():.2f}.")
log(out, f"- Table 1 values {'joined from table1_mapping.csv' if mapping.exists() else 'not joined: no table1_mapping.csv (see README)'}.")
