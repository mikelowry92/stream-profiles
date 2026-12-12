"""Step 7 (optional). Rock type against steepness and concavity.

Runs only if the folder lithology.dir (default: geology/ next to this script) holds polygon shapefiles with the
columns SYMBOLS (map unit), FORMATION and CLASS_LITH (lithology class). Each 1 km segment takes the polygon its
midpoint falls in. Writes segments_lithology.csv, basins_lithology.csv, ksn_by_lithology.csv,
ksn_lithology_easting.csv, lithology_stats.csv and fig14_lithology.
"""
import hashlib

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats as st

from methods import HERE, load_config, log, savefig

cfg, out = load_config()
files = sorted((HERE / cfg.get("lithology", {}).get("dir", "geology")).glob("**/*.shp"))
log(out, "\n## Step 7 - rock type")
if not files:
    log(out, "- Skipped: no shapefiles in the geology folder (see README).")
    raise SystemExit
w = cfg["relationships"]["easting_bin_km"]
geo = pd.concat([gpd.read_file(f).to_crs(4326).assign(source=f.name) for f in files], ignore_index=True)
geo["geometry"] = geo.geometry.make_valid()
fix = pd.read_csv(HERE / "lithology_classes.csv")              # spelling and language variants of one class -> one label
geo["lith_class"] = geo.CLASS_LITH.str.strip().replace(dict(zip(fix.CLASS_LITH, fix["class"]))).fillna("not classified")

seg = pd.read_csv(out / "segments.csv")
pts = gpd.GeoDataFrame(seg[["segment"]], geometry=gpd.points_from_xy(seg.lon, seg.lat), crs=4326)
j = gpd.sjoin(pts, geo[["SYMBOLS", "FORMATION", "lith_class", "geometry"]], how="left", predicate="within")
clash = int((j.groupby(level=0).SYMBOLS.nunique() > 1).sum())  # midpoint inside overlapping polygons of different units
j = j[~j.index.duplicated()]                                   # the first file (alphabetical) wins
seg["map_unit"], seg["formation"], seg["lith_class"] = j.SYMBOLS, j.FORMATION, j.lith_class
seg["easting_bin"] = np.floor(seg.easting_km / w) * w
for name, by in (("easting", "easting_bin"), ("class", "lith_class"), ("unit", "map_unit")):   # ksn relative to the median of its group
    seg["ksn_rel_" + name] = seg.ksn / seg.groupby(by).ksn.transform("median").replace(0, np.nan)
seg[["segment", "basin", "easting_km", "ksn", "map_unit", "formation", "lith_class", "ksn_rel_easting", "ksn_rel_class", "ksn_rel_unit"]].to_csv(out / "segments_lithology.csv", index=False)

g = seg.groupby("lith_class")
by_class = pd.DataFrame(dict(n_segments=g.size(), n_basins=g.basin.nunique(), ksn_q25=g.ksn.quantile(0.25), ksn_median=g.ksn.median(), ksn_q75=g.ksn.quantile(0.75),
                             ksn_rel_easting_median=g.ksn_rel_easting.median())).sort_values("ksn_median")
by_class.reset_index().to_csv(out / "ksn_by_lithology.csv", index=False)
g = seg.groupby("easting_bin")
by_e = pd.DataFrame(dict(n_segments=g.size(), raw=g.ksn.median() / seg.ksn.median(), class_held_fixed=g.ksn_rel_class.median(), unit_held_fixed=g.ksn_rel_unit.median()))
by_e.reset_index().to_csv(out / "ksn_lithology_easting.csv", index=False)

# Basins: the class with the most segments (ties: first alphabetically), then the same relative values with basin ksn.
known = seg.dropna(subset=["lith_class"])
dom = known.groupby("basin").lith_class.agg(lambda v: v.mode().iloc[0]).rename("lith_class").to_frame()
dom["class_share"] = (known.lith_class == known.basin.map(dom.lith_class)).groupby(known.basin).mean()
bas = pd.read_csv(out / "basins.csv").merge(dom, left_on="basin", right_index=True)
bas["easting_bin"] = np.floor(bas.easting_km / w) * w
bas["ksn_rel_easting"] = bas.ksn / bas.groupby("easting_bin").ksn.transform("median")
bas["ksn_rel_class"] = bas.ksn / bas.groupby("lith_class").ksn.transform("median")
bas[["basin", "easting_km", "ksn", "lith_class", "class_share", "ksn_rel_easting", "ksn_rel_class"]].to_csv(out / "basins_lithology.csv", index=False)

rows = []


def kruskal(table, value, by, analysis, level, note=""):
    t = table[np.isfinite(table[value])]
    groups = [v[value].to_numpy() for _, v in t.groupby(by) if len(v) >= 5]
    if len(groups) >= 2:
        r = st.kruskal(*groups)
        rows.append(dict(analysis=analysis, level=level, statistic=f"Kruskal-Wallis H across the {len(groups)} groups with >= 5 {level}s", value=r.statistic, p=r.pvalue, n=sum(map(len, groups)), note=note))


kruskal(seg, "ksn", "lith_class", "ksn vs lithology class", "segment", "segments within a basin are not independent, so this p is too small; see the basin-level rows")
kruskal(bas, "ksn", "lith_class", "ksn vs lithology class", "basin", "basin chi-plot ksn by the basin's most common class")
kruskal(bas, "ksn_rel_easting", "lith_class", f"ksn relative to {w} km easting-bin median vs lithology class", "basin", "rock type with location held fixed")
kruskal(bas, "ksn_rel_class", "easting_bin", "ksn relative to lithology-class median vs easting", "basin", "location with rock type held fixed")
for col, okcol, label in (("theta_sa", "theta_sa_ok", "slope-area"), ("theta_chi_median", "theta_chi_ok", "chi disorder")):
    kruskal(bas[bas[okcol]], col, "lith_class", f"concavity ({label}) vs lithology class", "basin")
pos = seg[(seg.ksn > 0) & seg.map_unit.notna()]
y = np.log10(pos.ksn.to_numpy())
for cols in (["lith_class"], ["map_unit"], ["easting_bin"], ["lith_class", "easting_bin"], ["map_unit", "easting_bin"]):
    X = np.column_stack([np.ones(len(pos)), pd.get_dummies(pos[cols].astype(str), drop_first=True).to_numpy(float)])
    resid = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    rows.append(dict(analysis=f"log10 ksn explained by {' + '.join(cols)}", level="segment", statistic="R2 of a least-squares fit on group indicators",
                     value=1 - resid @ resid / ((y - y.mean()) ** 2).sum(), p=np.nan, n=len(pos), note="segments with ksn > 0 inside the map; descriptive, no test"))
res = pd.DataFrame(rows)
res.to_csv(out / "lithology_stats.csv", index=False)

BLUE, ORANGE, GREEN = "#257de0", "#f47230", "#008a17"
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c2c2c2", "axes.grid": True, "grid.color": "#e7e7e7",
                     "axes.axisbelow": True, "figure.constrained_layout.use": True, "legend.frameon": False})
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), width_ratios=(2, 3))
c = by_class[by_class.n_segments >= 30]
axes[0].hlines(range(len(c)), c.ksn_q25, c.ksn_q75, color=BLUE, linewidth=2, alpha=0.4)
axes[0].plot(c.ksn_median, range(len(c)), "o", color=BLUE, markersize=5)
axes[0].set_yticks(range(len(c)), [f"{i} (n={n:,})" for i, n in zip(c.index, c.n_segments)], fontsize=6.5)
axes[0].set(xlabel=f"ksn (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$): median and interquartile range")
axes[0].grid(axis="y", visible=False)
axes[0].set_title("Steepness by lithology class (classes with >= 30 segments)", loc="left")
mid = by_e.index + w / 2
for col, colour, label in (("raw", BLUE, "as measured"), ("class_held_fixed", ORANGE, "lithology class held fixed"), ("unit_held_fixed", GREEN, "map unit held fixed")):
    axes[1].plot(mid, by_e[col], "-o", color=colour, linewidth=2 if col == "raw" else 1.4, markersize=3, label=label)
axes[1].axhline(1, color="#c2c2c2", linewidth=1)
axes[1].set(yscale="log", xlabel="Easting (km, UTM 48S)", ylabel=f"median per {w} km bin of ksn relative to\nthe median of all segments / of its class / of its unit")
axes[1].set_title("Steepness along the coast, with and without rock type held fixed", loc="left")
axes[1].legend(fontsize=7, loc="lower center", ncols=3)
savefig(fig, out, "fig14_lithology")

for f in files:
    log(out, f"- Geology file {f.name}: {f.stat().st_size:,} bytes, sha256 `{hashlib.sha256(f.read_bytes()).hexdigest()}`.")
log(out, f"- {seg.map_unit.notna().sum():,} of {len(seg):,} segments fall inside a mapped polygon ({seg.map_unit.nunique()} map units, {seg.lith_class.nunique()} lithology classes); "
         f"{(seg.lith_class == 'not classified').sum():,} are in polygons with no class; {clash} lie in overlapping polygons of different units.")
log(out, f"- {len(bas)} basins given a most-common class; {len(res)} results in lithology_stats.csv.")
