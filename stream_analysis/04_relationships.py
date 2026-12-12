"""Step 4. Relationships and figures.

ksn against easting and flow direction; concavity against basin properties.
Writes stats.csv, ksn_by_easting.csv, ksn_by_azimuth.csv, concavity_ols.csv and figures/.
Every number quoted from this step is in one of those tables; this script draws no conclusions.
"""
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from scipy import stats as st

from methods import load_config, log, savefig, stamp

cfg, out = load_config()
R = cfg["relationships"]
seg = pd.read_csv(out / "segments.csv")
bas = pd.read_csv(out / "basins.csv")
INK, MUTED, GRID, BLUE, ORANGE = "#191919", "#666666", "#e7e7e7", "#257de0", "#f47230"
SEQ = LinearSegmentedColormap.from_list("blue", ["#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"])
plt.rcParams.update({"font.size": 8, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
                     "axes.axisbelow": True, "figure.constrained_layout.use": True, "legend.frameon": False})
rows = []


def record(analysis, level, statistic, value, p, n, note=""):
    rows.append(dict(analysis=analysis, level=level, statistic=statistic, value=value, p=p, n=n, note=note))


def quartiles(g):
    return pd.DataFrame(dict(n=g.size(), q25=g.quantile(0.25), median=g.median(), q75=g.quantile(0.75)))


# ---------------- ksn against easting ----------------
w = R["easting_bin_km"]
seg["easting_bin"] = np.floor(seg.easting_km / w) * w
by_e = quartiles(seg.groupby("easting_bin").ksn).add_prefix("ksn_").rename(columns=dict(ksn_n="n_segments"))
by_e.insert(1, "n_basins", seg.groupby("easting_bin").basin.nunique())
by_e.reset_index().to_csv(out / "ksn_by_easting.csv", index=False)
NOT_INDEP = "segments within a basin are not independent, so this p is too small; see the basin-level row"
r = st.spearmanr(seg.easting_km, seg.ksn)
record("ksn vs easting", "segment", "Spearman rho", r.statistic, r.pvalue, len(seg), NOT_INDEP)
r = st.spearmanr(bas.easting_km, bas.ksn)
record("ksn vs easting", "basin", "Spearman rho", r.statistic, r.pvalue, len(bas), "basin chi-plot ksn against basin-centroid easting")
# Spearman only detects a steady rise or fall. This asks whether easting bins differ at all, which also catches a hump.
bas["easting_bin"] = np.floor(bas.easting_km / w) * w
groups = [g.ksn.to_numpy() for _, g in bas.groupby("easting_bin") if len(g) >= 5]
if len(groups) >= 2:
    r = st.kruskal(*groups)
    record("ksn vs easting", "basin", f"Kruskal-Wallis H across the {len(groups)} {w} km bins with >= 5 basins", r.statistic, r.pvalue, sum(map(len, groups)),
           "basin chi-plot ksn by bin of basin-centroid easting; detects any difference between bins, not only a trend")

# ---------------- ksn against flow direction ----------------
k = R["azimuth_sectors"]
centres = np.arange(k) * 360 / k
names = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"] if k == 8 else [f"{c:.0f}" for c in centres]
sector = lambda az: (np.round(az / (360 / k)) % k).astype(int)
seg["sector"] = sector(seg.azimuth)
seg["ksn_rel"] = seg.ksn / seg.groupby("easting_bin").ksn.transform("median")     # ksn relative to its easting bin
bas["sector"] = sector(bas.azimuth_mean)
by_a = pd.concat([quartiles(seg.groupby("sector").ksn).add_prefix("ksn_"), quartiles(seg.groupby("sector").ksn_rel).add_prefix("ksn_rel_").drop(columns="ksn_rel_n")], axis=1)
by_a = by_a.rename(columns=dict(ksn_n="n_segments")).reindex(range(k))
by_a.insert(0, "direction", names)
by_a.insert(1, "centre_deg", centres)
by_a.insert(3, "n_basins", seg.groupby("sector").basin.nunique())
by_a.reset_index().to_csv(out / "ksn_by_azimuth.csv", index=False)
for col, label in (("ksn", "ksn vs flow direction"), ("ksn_rel", f"ksn relative to {w} km easting-bin median vs flow direction")):
    ok = seg[np.isfinite(seg[col])]
    r = st.kruskal(*[g[col].to_numpy() for _, g in ok.groupby("sector")])
    record(label, "segment", f"Kruskal-Wallis H across {k} sectors", r.statistic, r.pvalue, len(ok), NOT_INDEP)
bas["ksn_rel"] = bas.ksn / bas.groupby("easting_bin").ksn.transform("median")    # same correction as for segments, with basin values
for col, label in (("ksn", "ksn vs flow direction"), ("ksn_rel", f"ksn relative to {w} km easting-bin median vs flow direction")):
    groups = [g[col].to_numpy() for _, g in bas[np.isfinite(bas[col])].groupby("sector") if len(g) >= 5]
    if len(groups) >= 2:
        r = st.kruskal(*groups)
        record(label, "basin", f"Kruskal-Wallis H across the {len(groups)} sectors with >= 5 basins", r.statistic, r.pvalue, sum(map(len, groups)),
               "basin chi-plot ksn by sector of basin mean flow direction")

# Flow direction measured from one axis (0-90 degrees), per degree of longitude: location against orientation in one figure.
axis = R.get("axis_azimuth", 195.0)
from_axis = lambda az: np.abs(((az - axis + 90) % 180) - 90)
seg["angle_bin"] = np.minimum(from_axis(seg.azimuth), 89.999) // 15 * 15
seg["lon_band"] = np.floor(seg.lon)
by_ax = quartiles(seg.groupby(["lon_band", "angle_bin"]).ksn).rename(columns=dict(n="n_segments"))
by_ax.reset_index().to_csv(out / "ksn_by_axis_angle.csv", index=False)
for col, label in (("ksn", "ksn"), ("ksn_rel", f"ksn relative to {w} km easting-bin median")):
    ok = bas[np.isfinite(bas[col]) & bas.azimuth_mean.notna()]
    r = st.spearmanr(from_axis(ok.azimuth_mean), ok[col])
    record(f"{label} vs angle from the {axis:g} degree axis", "basin", "Spearman rho", r.statistic, r.pvalue, len(ok),
           "basin mean flow direction; 0 = along the axis, 90 = at right angles to it")

# ---------------- checks on the ksn pattern: reference concavity, position along the stream, knickpoints ----------------
nodes = pd.read_csv(out / "channel_nodes.csv")
kp = pd.read_csv(out / "knickpoints.csv").merge(nodes[["node", "chi"]], on="node")
ref = cfg["ksn"]["theta_ref"]
kcols = {"ksn": ref, **{c: float(c[10:].replace("p", ".")) for c in seg.columns if c.startswith("ksn_theta_")}}   # column -> its concavity

# 1. Is the easting pattern the same at another reference concavity? Units differ between concavities, so each
#    column is divided by its own all-segment median before comparing.
sens = seg.groupby("easting_bin")[list(kcols)].median()
sens = sens.join((sens / seg[list(kcols)].median()).add_suffix("_rel"))
sens.insert(0, "n_segments", seg.groupby("easting_bin").size())
sens.reset_index().to_csv(out / "ksn_theta_sensitivity.csv", index=False)
for c, t in list(kcols.items())[1:]:
    r = st.spearmanr(sens.ksn, sens[c])
    record(f"ksn easting pattern: concavity {t:g} vs {ref:g}", "easting bin", "Spearman rho of bin medians", r.statistic, r.pvalue, len(sens),
           f"1 = same pattern along the coast; highest bin starts at {sens[c].idxmax():.0f} km vs {sens.ksn.idxmax():.0f} km")
    groups = [g[c].to_numpy() for _, g in bas[np.isfinite(bas[c])].groupby("easting_bin") if len(g) >= 5]
    if len(groups) >= 2:
        r = st.kruskal(*groups)
        record(f"ksn (concavity {t:g}) vs easting", "basin", f"Kruskal-Wallis H across the {len(groups)} {w} km bins with >= 5 basins", r.statistic, r.pvalue, sum(map(len, groups)))

# 2. Where along the streams is the steepness? Medians by elevation band and easting bin, and inside each basin
#    the rank correlation of segment ksn with segment elevation, tested across basins.
cuts = R.get("elevation_bands_m", [100, 300, 1000])
band_names = [f"below {cuts[0]} m", *[f"{a}-{b} m" for a, b in zip(cuts, cuts[1:])], f"above {cuts[-1]} m"]
seg["elev_band"] = pd.cut(seg.z_mean, [-np.inf, *cuts, np.inf], right=False, labels=band_names)
gz = seg.groupby(["elev_band", "easting_bin"], observed=True)
by_z = gz[list(kcols)].median()
by_z.insert(0, "n_segments", gz.size())
by_z.reset_index().to_csv(out / "ksn_by_elevation_easting.csv", index=False)
big = seg[seg.groupby("basin").basin.transform("size") >= 5]
trend = pd.DataFrame({c: big.groupby("basin").apply(lambda g: g[c].corr(g.z_mean, method="spearman")) for c in kcols}).add_prefix("rho_")
trend.insert(0, "n_segments", big.groupby("basin").size())
trend.insert(0, "easting_km", bas.set_index("basin").easting_km)
trend.reset_index().to_csv(out / "ksn_elevation_trend_by_basin.csv", index=False)
for c, t in kcols.items():
    v = trend["rho_" + c].dropna()
    if len(v) >= 10:
        record(f"ksn (concavity {t:g}) vs elevation within basins", "basin", "median of per-basin Spearman rho; p from Wilcoxon signed-rank", v.median(), st.wilcoxon(v).pvalue, len(v),
               f"basins with >= 5 segments; positive = steeper upstream; {(v > 0).mean():.0%} of basins positive")

# 3. Knickpoints: elevation and chi (distance upstream scaled by drainage area) along the coast.
kp["easting_km"] = kp.x / 1e3
for col, name in (("z", "elevation"), ("chi", "chi")):
    if len(kp) >= 10:
        r = st.spearmanr(kp.easting_km, kp[col])
        record(f"knickpoint {name} vs easting", "knickpoint", "Spearman rho", r.statistic, r.pvalue, len(kp),
               f"median {kp[col].median():.4g}, IQR {kp[col].quantile(.25):.4g}-{kp[col].quantile(.75):.4g}; knickpoints in {kp.basin.nunique()} basins, several can share a basin")

# ---------------- concavity against basin properties ----------------
METHODS = (("theta_sa", "theta_sa_ok", "slope-area", BLUE), ("theta_chi_median", "theta_chi_ok", "chi disorder", ORANGE))
both = bas[bas.theta_sa_ok & bas.theta_chi_ok]
if len(both) > 2:
    r = st.spearmanr(both.theta_sa, both.theta_chi_median)
    record("concavity: slope-area vs chi disorder", "basin", "Spearman rho", r.statistic, r.pvalue, len(both))
    record("concavity: slope-area minus chi disorder", "basin", "median difference", (both.theta_sa - both.theta_chi_median).median(), np.nan, len(both))
ols = []
for col, okcol, label, _ in METHODS:
    b = bas[bas[okcol] & bas[col].notna() & (bas.ksn > 0)]
    if len(b) < 12:
        continue
    record(f"concavity ({label})", "basin", "median", b[col].median(), np.nan, len(b), f"IQR {b[col].quantile(.25):.3f}-{b[col].quantile(.75):.3f}")
    for f in ("area_km2", "relief_m", "easting_km", "ksn"):
        r = st.spearmanr(b[f], b[col])
        record(f"concavity ({label}) vs {f}", "basin", "Spearman rho", r.statistic, r.pvalue, len(b))
    az = np.radians(b.azimuth_mean)
    X = np.column_stack([np.ones(len(b)), np.cos(az), np.sin(az)])
    r2 = 1 - ((b[col] - X @ np.linalg.lstsq(X, b[col], rcond=None)[0]) ** 2).sum() / ((b[col] - b[col].mean()) ** 2).sum()
    record(f"concavity ({label}) vs azimuth_mean", "basin", "circular-linear R2", r2, st.chi2.sf(len(b) * r2, 2), len(b), "regression on cos and sin of azimuth; p from n*R2 ~ chi2(2)")
    yes, no = b[col][b.has_knickpoint], b[col][~b.has_knickpoint]
    if len(yes) > 2 and len(no) > 2:
        r = st.mannwhitneyu(yes, no)
        record(f"concavity ({label}) vs has_knickpoint", "basin", "Mann-Whitney U", r.statistic, r.pvalue, len(b), f"median with {yes.median():.3f} (n={len(yes)}), without {no.median():.3f} (n={len(no)})")
    # All factors together: ordinary least squares on standardised predictors.
    P = pd.DataFrame(dict(log10_area=np.log10(b.area_km2), relief=b.relief_m, easting=b.easting_km, cos_azimuth=np.cos(az), sin_azimuth=np.sin(az),
                          log10_ksn=np.log10(b.ksn), has_knickpoint=b.has_knickpoint.astype(float)))
    P = P.loc[:, P.std() > 0]
    X = np.column_stack([np.ones(len(P)), (P - P.mean()) / P.std()])
    beta, *_ = np.linalg.lstsq(X, b[col].to_numpy(), rcond=None)
    resid = b[col].to_numpy() - X @ beta
    dof = len(P) - X.shape[1]
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * (resid @ resid) / dof)
    r2 = 1 - resid @ resid / ((b[col] - b[col].mean()) ** 2).sum()
    for name, bb, s_ in zip(["intercept", *P.columns], beta, se):
        ols.append(dict(method=label, predictor=name, coefficient_per_sd=bb, std_error=s_, t=bb / s_, p=2 * st.t.sf(abs(bb / s_), dof), n=len(P), r2_model=r2))
pd.DataFrame(ols).to_csv(out / "concavity_ols.csv", index=False)
stats = pd.DataFrame(rows)
stats.to_csv(out / "stats.csv", index=False)

# ======================= figures =======================
with rasterio.open(out / "mask.tif") as r_:
    f = max(1, r_.width // 2500)
    land = r_.read(1, out_shape=(r_.height // f, r_.width // f)) % 2 == 1
    ext = np.array([r_.bounds.left, r_.bounds.right, r_.bounds.bottom, r_.bounds.top]) / 1e3
polys = gpd.read_file(out / "streams.gpkg", layer="basins")
lines = gpd.read_file(out / "streams.gpkg", layer="segments_1km")
trunks = gpd.read_file(out / "streams.gpkg", layer="trunks")
km = lambda g: g.scale(1e-3, 1e-3, origin=(0, 0))
aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])


def basemap(ax):
    ax.imshow(np.where(land, 0.93, 1.0), cmap="gray", vmin=0, vmax=1, extent=ext, interpolation="nearest")
    ax.set(xlabel="Easting (km, UTM 48S)", ylabel="Northing (km)", aspect="equal")
    ax.grid(False)


# Map: which basins were selected (the check on the "south coast" rule).
outl = pd.read_csv(out / "outlets_all.csv")
fig, ax = plt.subplots(figsize=(11, 11 * aspect + 1.2))
basemap(ax)
km(polys.geometry).plot(ax=ax, facecolor="#cce3fd", edgecolor="#1757ac", linewidth=0.3)
for (status, colour, marker) in (("selected", "#1757ac", "o"), ("cut_by_dem_edge", ORANGE, "s"), ("other_sea", "#008a17", "D"), ("sea_outside_limits", "#6a4ce2", "^"), ("not_at_sea", "#ec4647", "x")):
    o = outl[outl.status == status]
    if len(o):
        ax.scatter(o.x / 1e3, o.y / 1e3, s=10, c=colour, marker=marker, linewidths=0.6, label=f"{status.replace('_', ' ').replace('dem', 'DEM')} ({len(o)})", zorder=3)
ax.legend(title="Channel outlets", loc="lower left", fontsize=7)
bl = cfg["basins"].get("base_level_m", 0.0)
ax.set_title(f"Basin selection: {len(polys)} basins drain to the sea on the DEM's southern side and are complete on the DEM" + (f" (outlets at {bl} m)" if bl > 0 else ""), loc="left")
savefig(fig, out, "fig1_basin_selection")

# Map: ksn of the 1 km segments.
fig, ax = plt.subplots(figsize=(11, 11 * aspect + 1.2))
basemap(ax)
km(polys.geometry).boundary.plot(ax=ax, color="#c2c2c2", linewidth=0.3)
pos = lines[lines.ksn > 0].sort_values("ksn")
norm = LogNorm(*np.percentile(pos.ksn, [2, 98]))
ksn_cmap = plt.get_cmap(R.get("ksn_colormap", "turbo"))        # multi-colour by request; any matplotlib colormap name works
gpd.GeoDataFrame(pos[["ksn"]], geometry=km(pos.geometry)).plot(ax=ax, column="ksn", cmap=ksn_cmap, norm=norm, linewidth=0.5 + 0.25 * pos.strahler.to_numpy())
fig.colorbar(plt.cm.ScalarMappable(norm, ksn_cmap), ax=ax, shrink=0.6, extend="both", label=f"ksn (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$), log scale")
ax.set_title(f"Normalised steepness of {len(lines):,} channel segments of {cfg['ksn']['segment_m']} m (reference concavity {cfg['ksn']['theta_ref']})", loc="left")
savefig(fig, out, "fig2_map_ksn")

# Map: concavity per basin, both methods.
fig, axes = plt.subplots(2, 1, figsize=(11, 2 * (11 * aspect + 0.9)))
norm = Normalize(0, 1)
for ax, (col, okcol, label, _) in zip(axes, METHODS):
    basemap(ax)
    ok = polys[okcol].astype(bool) & polys[col].notna()
    km(polys.geometry[~ok]).plot(ax=ax, facecolor="#dddddd", edgecolor="white", linewidth=0.2)
    if ok.any():
        gpd.GeoDataFrame(polys.loc[ok, [col]], geometry=km(polys.geometry[ok])).plot(ax=ax, column=col, cmap=SEQ, norm=norm, edgecolor="white", linewidth=0.2)
    km(trunks.geometry).plot(ax=ax, color="white", linewidth=0.4)       # trunk channels, to show where each basin reaches the sea
    ax.set_title(f"Basin concavity, {label} method ({int(ok.sum())} basins; grey = too small for this method; white lines = trunk channels)", loc="left")
fig.colorbar(plt.cm.ScalarMappable(norm, SEQ), ax=axes, shrink=0.4, extend="both", label="concavity index")
savefig(fig, out, "fig3_map_concavity")

# ksn against easting.
floor = 0.1                                                    # bottom of the log axis; lower values (and zeros) are off the plot
mid = by_e.index + w / 2


def draw_easting(ax):
    pos = seg[seg.ksn > 0]
    ax.scatter(pos.easting_km, pos.ksn, s=2, c="#c2c2c2", linewidths=0, alpha=0.5, rasterized=True,
               label=f"{cfg['ksn']['segment_m']} m segments (n={len(seg):,}; {(seg.ksn < floor).sum()} below {floor} not shown)")
    ax.fill_between(mid, by_e.ksn_q25.clip(floor), by_e.ksn_q75.clip(floor), color=BLUE, alpha=0.25, linewidth=0, label=f"interquartile range per {w} km bin")
    ax.plot(mid, by_e.ksn_median.clip(floor), color=BLUE, linewidth=2, marker="o", markersize=3, label=f"median per {w} km bin")
    ax.set(yscale="log", ylim=(floor, None), xlabel="Easting (km, UTM 48S)", ylabel=f"ksn (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$)")


fig, ax = plt.subplots(figsize=(9, 4.2))
draw_easting(ax)
ax.set_title("Normalised steepness against easting", loc="left")
ax.legend(loc="upper left", fontsize=7, ncols=3)
savefig(fig, out, "fig4_ksn_vs_easting")

# Location against orientation, side by side (the layout of the manuscript's proposed figure).
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
draw_easting(axes[0])
axes[0].set_title(f"Steepness along the coast (median and interquartile range per {w} km)", loc="left")
for band, colour in zip(sorted(seg.lon_band.unique()), (BLUE, ORANGE, "#008a17", "#6a4ce2", "#ec4647")):   # shortcut: five colours, so at most five degrees of longitude
    d = by_ax.loc[band]
    d = d[d.n_segments >= 5]
    axes[1].fill_between(d.index + 7.5, d.q25.clip(floor), d.q75.clip(floor), color=colour, alpha=0.13, linewidth=0)
    axes[1].plot(d.index + 7.5, d["median"].clip(floor), "-o", color=colour, linewidth=2, markersize=4, label=f"{band:.0f}-{band + 1:.0f}°E (n={int(d.n_segments.sum()):,})")
axes[1].set(xlim=(0, 90), xticks=range(0, 91, 15), xlabel=f"Angle between flow direction and the {axis:g}° axis (°)\n0 = along the axis, 90 = at right angles to it")
axes[1].set_title("Steepness by flow direction within each degree of longitude\n(median and interquartile range per 15°)", loc="left")
axes[1].legend(fontsize=7, loc="lower left")
savefig(fig, out, "fig12_ksn_location_vs_axis")

# ksn against flow direction.
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
for ax, pre, title, ylab in ((axes[0], "ksn_", "ksn by flow direction", f"ksn (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$)"),
                             (axes[1], "ksn_rel_", f"Same, after dividing each segment by the\nmedian ksn of its {w} km easting bin", "ksn / easting-bin median")):
    ax.vlines(range(k), by_a[pre + "q25"], by_a[pre + "q75"], color=BLUE, linewidth=2, alpha=0.4)
    ax.plot(range(k), by_a[pre + "median"], "o", color=BLUE, markersize=6)
    for i, n_ in enumerate(by_a.n_segments.fillna(0).astype(int)):
        ax.annotate(f"n={n_}", (i, 0), xycoords=("data", "axes fraction"), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=6, color=MUTED)
    ax.set_xticks(range(k), names)
    ax.set(xlabel="Direction the segment flows towards", ylabel=ylab, ylim=(0, None))
    ax.set_title(title, loc="left")
    ax.grid(axis="x", visible=False)
axes[1].axhline(1, color="#c2c2c2", linewidth=1)
fig.suptitle("Dots are medians, bars are interquartile ranges", x=0.01, ha="left", fontsize=7, color=MUTED)
savefig(fig, out, "fig5_ksn_vs_flow_direction")

# Concavity: the two methods.
fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
bins = np.arange(-0.2, 1.5001, 0.05)
for col, okcol, label, colour in METHODS:
    v = bas[col][bas[okcol]].dropna()
    axes[0].hist(v.clip(bins[0], bins[-1]), bins=bins, histtype="stepfilled", color=colour, alpha=0.45, edgecolor=colour, linewidth=1.2,
                 label=f"{label}: median {v.median():.2f} (n={len(v)})" if len(v) else label)
axes[0].axvline(cfg["ksn"]["theta_ref"], color=INK, linewidth=1, linestyle="--")
axes[0].annotate(f"reference {cfg['ksn']['theta_ref']}", (cfg["ksn"]["theta_ref"], 1), xycoords=("data", "axes fraction"), xytext=(-3, -8), textcoords="offset points", fontsize=7, ha="right")
axes[0].set(xlabel="concavity index (values beyond the axis are counted in the end bins)", ylabel="number of basins")
axes[0].set_title("Basin concavity by method", loc="left")
axes[0].legend(fontsize=7, loc="upper right")
axes[1].errorbar(both.theta_sa, both.theta_chi_median, yerr=[both.theta_chi_median - both.theta_chi_q25, both.theta_chi_q75 - both.theta_chi_median],
                 fmt="o", color=BLUE, markersize=3, elinewidth=0.6, ecolor="#84b9f3")
axes[1].plot([0, 1.2], [0, 1.2], color="#c2c2c2", linewidth=1)
axes[1].set(xlabel="slope-area concavity", ylabel="chi-disorder concavity (median, IQR)", xlim=(-0.2, 1.5), ylim=(0, 1.05))
axes[1].set_title(f"Same basins, both methods (n={len(both)}); line is 1:1", loc="left")
savefig(fig, out, "fig6_concavity_methods")

# Concavity against each factor.
FACTORS = (("area_km2", "Drainage area (km$^2$)", True), ("relief_m", "Basin relief (m)", False), ("easting_km", "Easting (km)", False),
           ("azimuth_mean", "Mean flow direction (deg)", False), ("ksn", "Basin ksn", True), ("has_knickpoint", "Trunk knickpoint", False))
fig, axes = plt.subplots(2, 6, figsize=(13, 5), sharey="row")
for row, (col, okcol, label, colour) in zip(axes, METHODS):
    b = bas[bas[okcol] & bas[col].notna()]
    for ax, (fac, flabel, logx) in zip(row, FACTORS):
        if fac == "has_knickpoint":
            jitter = np.random.default_rng(0).uniform(-0.15, 0.15, len(b))        # display only
            ax.scatter(b[fac].astype(int) + jitter, b[col], s=6, c=colour, alpha=0.6, linewidths=0)
            ax.set_xticks([0, 1], ["no", "yes"])
            ax.set_xlim(-0.5, 1.5)
        else:
            ax.scatter(b[fac], b[col], s=6, c=colour, alpha=0.6, linewidths=0)
            if logx:
                ax.set_xscale("log")
        hit = stats[stats.analysis == f"concavity ({label}) vs {fac}"]
        if len(hit):
            h = hit.iloc[0]
            ax.set_title(f"{h.statistic.replace('Spearman ', '').replace('circular-linear ', '').replace('Mann-Whitney ', '')} = {h.value:.3g}, p = {h.p:.2g}", fontsize=7, loc="left")
        ax.set_xlabel(flabel)
    row[0].set_ylabel(f"concavity ({label})\nn = {len(b)}")
    row[0].set_ylim(-0.2, 1.5)
savefig(fig, out, "fig7_concavity_factors")

# Check 1: the easting pattern at each reference concavity.
fig, ax = plt.subplots(figsize=(9, 3.8))
for (c, t), colour in zip(kcols.items(), (BLUE, ORANGE, "#008a17", "#6a4ce2", "#ec4647")):   # shortcut: five colours, so at most four sensitivity values are drawn
    ax.plot(sens.index + w / 2, sens[c + "_rel"], color=colour, linewidth=2.2 if c == "ksn" else 1.3, marker="o", markersize=3,
            label=f"reference concavity {t:g}" + (" (used in every other figure)" if c == "ksn" else ""))
ax.axhline(1, color="#c2c2c2", linewidth=1)
ax.set(yscale="log", xlabel="Easting (km, UTM 48S)", ylabel=f"median ksn per {w} km bin\n/ median ksn of all segments")
ax.set_title("Does the pattern along the coast depend on the reference concavity?", loc="left")
ax.legend(fontsize=7, ncols=3, loc="lower center")
savefig(fig, out, "fig9_ksn_theta_sensitivity")

# Check 2: steepness by elevation band along the coast, and the within-basin trend with elevation.
fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), width_ratios=(3, 2))
for name, colour in zip(band_names, SEQ(np.linspace(0.1, 1, len(band_names)))):
    if name in by_z.index.get_level_values(0):
        d = by_z.loc[name]
        d = d[d.n_segments >= 5]
        axes[0].plot(d.index + w / 2, d.ksn.clip(0.1), color=colour, linewidth=1.6, marker="o", markersize=3, label=f"{name} (n={int(by_z.loc[name].n_segments.sum()):,})")
axes[0].set(yscale="log", xlabel="Easting (km, UTM 48S)", ylabel=f"median ksn (m$^{{{2 * ref:.1f}}}$) per {w} km bin")
axes[0].set_title("Steepness along the coast by segment elevation (bins with >= 5 segments)", loc="left")
axes[0].legend(fontsize=7, ncols=2, loc="upper left")
axes[1].scatter(trend.easting_km, trend.rho_ksn, s=4 + 2 * np.sqrt(trend.n_segments), c=BLUE, alpha=0.6, linewidths=0)
axes[1].axhline(0, color=INK, linewidth=1)
axes[1].set(xlabel="Basin-centroid easting (km)", ylabel="rank correlation of segment ksn\nwith elevation, per basin", ylim=(-1.05, 1.05))
axes[1].set_title(f"Above 0 = steeper upstream ({len(trend)} basins with >= 5 segments;\nlarger dot = more segments)", loc="left")
savefig(fig, out, "fig10_ksn_along_stream")

# Check 3: knickpoint elevation and chi along the coast, and elevations against where trunk channel exists.
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
for ax, col, lab in ((axes[0], "z", "Knickpoint elevation (m)"), (axes[1], "chi", f"Knickpoint chi (m$^{{{2 * ref:.1f}}}$)")):
    ax.scatter(kp.easting_km, kp[col], s=14, c=ORANGE, alpha=0.8, linewidths=0)
    ax.set(xlabel="Easting (km, UTM 48S)", ylabel=lab)
axes[0].set_title(f"{len(kp)} trunk knickpoints in {kp.basin.nunique()} basins", loc="left")
axes[1].set_title("Same, as chi from the basin outlet", loc="left")
tz = nodes.z[nodes.trunk == 1]
zbins = np.arange(0, max(tz.max(), 100) + 100, 100)
axes[2].hist(kp.z, bins=zbins, weights=np.full(len(kp), 1 / max(len(kp), 1)), color=ORANGE, alpha=0.6, label="knickpoints")
axes[2].hist(tz, bins=zbins, weights=np.full(len(tz), 1 / len(tz)), histtype="step", color=INK, linewidth=1.2, label="all trunk channel")
axes[2].set(xlabel="Elevation (m), 100 m bins", ylabel="share")
axes[2].set_title("Knickpoint elevations against trunk channel", loc="left")
axes[2].legend(fontsize=7)
savefig(fig, out, "fig11_knickpoints")

# Profile atlas: the largest basins, long profile and chi plot.
top = bas.sort_values("area_km2", ascending=False).head(R["atlas_n_basins"])
with PdfPages(out / "figures" / "profile_atlas.pdf") as pdf:
    for start in range(0, len(top), 3):
        fig, axes = plt.subplots(3, 2, figsize=(8.3, 11))
        for (ax1, ax2), (_, b) in zip(axes, top.iloc[start:start + 3].iterrows()):
            n = nodes[nodes.basin == b.basin]
            t, tr = n[n.trunk == 0], n[n.trunk == 1].sort_values("dist_m")
            for ax, xcol, scale in ((ax1, "dist_m", 1e-3), (ax2, "chi", 1)):
                ax.scatter(t[xcol] * scale, t.z, s=0.3, c="#c2c2c2", linewidths=0, rasterized=True, label="tributaries")
                ax.plot(tr[xcol] * scale, tr.z, color="#1757ac", linewidth=1.2, label="trunk")
                kk = n[n.node.isin(kp.node)]
                ax.plot(kk[xcol] * scale, kk.z, "v", color=ORANGE, markersize=5, linestyle="none", label="knickpoint")
            ax1.set(xlabel="Distance from outlet (km)", ylabel="Elevation (m)")
            ax1.set_title(f"Basin {int(b.basin)}: {b.area_km2:,.0f} km$^2$, outlet {b.outlet_lon:.3f}E {b.outlet_lat:.3f}", loc="left", fontsize=8)
            ax2.set(xlabel=f"chi (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$), concavity {cfg['ksn']['theta_ref']}")
            ax2.set_title(f"ksn {b.ksn:.0f}; concavity {b.theta_sa:.2f} (slope-area), {b.theta_chi_median:.2f} (chi)", loc="left", fontsize=8)
        axes[0, 0].legend(fontsize=6, loc="upper left")
        for ax in axes.ravel()[2 * len(top.iloc[start:start + 3]):]:
            ax.set_axis_off()
        fig.get_layout_engine().set(rect=(0, 0.02, 1, 0.98))
        fig.text(0.995, 0.003, stamp(out), ha="right", va="bottom", fontsize=5, color=MUTED)
        pdf.savefig(fig, dpi=200)
        plt.close(fig)

log(out, "\n## Step 4 - relationships and figures")
log(out, f"- {len(stats)} test results in stats.csv; binned tables in ksn_by_easting.csv and ksn_by_azimuth.csv; regression in concavity_ols.csv.")
log(out, f"- Figures 1-7 and 9-12 as PNG and PDF, and profile_atlas.pdf for the {len(top)} largest basins, in figures/.")
