"""Step 6 (optional). Terrace uplift rate against the steepness of the basin behind each listed stream mouth.

Runs only if terrace_rates.csv exists next to this script (columns: stream, rate_mm_yr, mouth_lon, mouth_lat;
lines starting with # are ignored). Each mouth is matched to the largest selected coastal basin whose outlet
lies within terraces.snap_km (default 1 km). Extra columns are carried through. Writes terrace_vs_ksn.csv, terrace_stats.csv and fig13_terrace_vs_ksn.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy import stats as st

from methods import HERE, load_config, log, savefig

cfg, out = load_config()
src = HERE / "terrace_rates.csv"
log(out, "\n## Step 6 - terrace uplift rate against steepness")
if not src.exists():
    log(out, "- Skipped: no terrace_rates.csv (see README).")
    raise SystemExit
snap_km = cfg.get("terraces", {}).get("snap_km", 1.0)
t = pd.read_csv(src, comment="#")
outl = pd.read_csv(out / "outlets_all.csv").query("status == 'selected'")
bas = pd.read_csv(out / "basins.csv")
seg = pd.read_csv(out / "segments.csv").merge(bas[["basin", "coast_basin"]], on="basin")
kcols = [c for c in seg.columns if c == "ksn" or c.startswith("ksn_theta_")]

mx, my = Transformer.from_crs("EPSG:4326", cfg["dem"]["work_crs"], always_xy=True).transform(t.mouth_lon, t.mouth_lat)
rows = []
for x, y in zip(mx, my):
    d = np.hypot(outl.x - x, outl.y - y) / 1e3
    near = outl[d <= snap_km]
    if near.empty:
        rows.append(dict(coast_basin=np.nan, match_km=d.min()))                 # nearest outlet is further than snap_km: left unmatched
        continue
    o = near.loc[near.area_km2.idxmax()]
    s = seg[seg.coast_basin == o.basin]
    rows.append(dict(coast_basin=o.basin, match_km=d[o.name], outlet_lon=o.lon, outlet_lat=o.lat, basin_km2=o.area_km2, n_segments=len(s),
                     **{c + "_median": s[c].median() for c in kcols}))
t = pd.concat([t, pd.DataFrame(rows)], axis=1)
t.to_csv(out / "terrace_vs_ksn.csv", index=False)
ok = t.dropna(subset=["ksn_median"])
res = []
for c in kcols:
    r = st.spearmanr(ok.rate_mm_yr, ok[c + "_median"]) if len(ok) >= 4 else None
    res.append(dict(analysis=f"terrace uplift rate vs basin median {c}", statistic="Spearman rho", value=r.statistic if r else np.nan, p=r.pvalue if r else np.nan, n=len(ok)))
res = pd.DataFrame(res)
res.to_csv(out / "terrace_stats.csv", index=False)

plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c2c2c2", "axes.grid": True, "grid.color": "#e7e7e7",
                     "axes.axisbelow": True, "figure.constrained_layout.use": True})
fig, ax = plt.subplots(figsize=(5.5, 4.2))
ax.scatter(ok.ksn_median, ok.rate_mm_yr, s=28, c="#257de0", linewidths=0)
for r in ok.itertuples():
    ax.annotate(f"S{r.stream}", (r.ksn_median, r.rate_mm_yr), xytext=(5, 3), textcoords="offset points", fontsize=7, color="#666666")
ax.set(xlabel=f"Median ksn of the basin's {cfg['ksn']['segment_m']} m segments (m$^{{{2 * cfg['ksn']['theta_ref']:.1f}}}$)", ylabel="Terrace uplift rate (mm/yr)", xlim=(0, None), ylim=(0, None))
ax.set_title(f"Terrace uplift rate against basin steepness\n({len(ok)} streams, Spearman rho = {res.value[0]:.2f}, p = {res.p[0]:.2g})", loc="left")
savefig(fig, out, "fig13_terrace_vs_ksn")

dup = ok.coast_basin[ok.coast_basin.duplicated()].nunique()
log(out, f"- {len(t)} streams listed; {len(ok)} matched to a selected coastal basin within {snap_km} km (largest match distance {ok.match_km.max():.2f} km); "
         f"{dup} basins are shared by more than one listed stream.")
log(out, "- " + "; ".join(f"{r.analysis}: rho {r.value:.2f}, p {r.p:.2g}, n {r.n}" for r in res.itertuples()) + ".")
