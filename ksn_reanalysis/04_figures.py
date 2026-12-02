"""Figures for the ksn re-analysis. Usage: python figures.py wjava_utm30.tif outdir"""
import sys, numpy as np, pandas as pd, rasterio, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LightSource, LogNorm, LinearSegmentedColormap
DEM, OUT = sys.argv[1], sys.argv[2]
INK, INK2, BLUE, ORANGE = '#191919', '#666666', '#257de0', '#f47230'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK2, 'xtick.color': INK2,
                     'ytick.color': INK2, 'text.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
s = pd.read_csv(f'{OUT}/segments.csv')
s = s[s.coastal & ~s.cut_north & ~s.cut_east].copy()
s['dev'] = np.abs(((s.azimuth - 195 + 90) % 180) - 90)

# ---- Figure A: map of segment ksn
with rasterio.open(DEM) as r:
    z = r.read(1)[::3, ::3]; b = r.bounds
hs = LightSource(315, 45).hillshade(np.nan_to_num(z, nan=0), vert_exag=3, dx=90, dy=90)
hs = np.where(np.isfinite(z), 0.55 + 0.45 * hs, 1.0)
cmap = LinearSegmentedColormap.from_list('seq', ['#cce3fd', '#6aabf1', '#257de0', '#0f4a96', '#0e3d7e'])
fig, ax = plt.subplots(figsize=(11, 5.6))
ax.imshow(hs, cmap='gray', vmin=0, vmax=1, extent=[b.left / 1e3, b.right / 1e3, b.bottom / 1e3, b.top / 1e3])
o = s.sort_values('ksn')
sc = ax.scatter(o.x / 1e3, o.y / 1e3, c=o.ksn.clip(3, 300), s=7, cmap=cmap, norm=LogNorm(3, 300), linewidths=0)
x107 = s.x[(s.lon - 107).abs().idxmin()] / 1e3
ax.axvline(x107, color=INK, lw=0.8, ls=(0, (4, 3))); ax.text(x107 + 1, b.top / 1e3 - 4, '107°E tile boundary', fontsize=8, va='top')
ax.set_xlim(s.x.min() / 1e3 - 8, s.x.max() / 1e3 + 5); ax.set_ylim(s.y.min() / 1e3 - 6, b.top / 1e3)
ax.set_xlabel('UTM 48S easting (km)'); ax.set_ylabel('northing (km)')
cb = fig.colorbar(sc, ax=ax, shrink=0.7, pad=0.01, ticks=[3, 10, 30, 100, 300]); cb.ax.set_yticklabels(['≤3', '10', '30', '100', '≥300'])
cb.set_label('k$_{sn}$ (m$^{0.9}$, θ$_{ref}$ = 0.45)'); cb.outline.set_visible(False)
ax.set_title('Channel steepness of 2 km segments, south-draining basins of SW Java', loc='left', fontsize=11)
fig.savefig(f'{OUT}/fig_ksn_map.png', dpi=200, bbox_inches='tight'); plt.close(fig)

# ---- Figure B: location vs orientation
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={'width_ratios': [1.25, 1]})
bins = np.arange(106.25, 108.01, 0.125)
g = s.groupby(pd.cut(s.lon, bins), observed=True).ksn
mid = [i.mid for i in g.median().index]
a1.scatter(s.lon, s.ksn.clip(lower=1), s=3, color='#b8b8b8', linewidths=0, zorder=1)
a1.fill_between(mid, g.quantile(.25), g.quantile(.75), color=BLUE, alpha=0.18, lw=0, zorder=2)
a1.plot(mid, g.median(), color=BLUE, lw=2, marker='o', ms=4, zorder=3)
a1.set_yscale('log'); a1.set_ylim(1, 600); a1.axvline(107, color=INK, lw=0.8, ls=(0, (4, 3)))
a1.set_xlabel('longitude (°E)'); a1.set_ylabel('k$_{sn}$ (m$^{0.9}$)')
a1.set_title('Steepness rises eastward (median and interquartile range)', loc='left', fontsize=10)
a1.grid(axis='y', color='#e6e6e6', lw=0.6); a1.set_axisbelow(True)
edges = np.arange(0, 91, 15); cen = edges[:-1] + 7.5
for tile, col, lab in [('S08E106', BLUE, 'west tile (106–107°E)'), ('S08E107', ORANGE, 'east tile (107–108°E)')]:
    t = s[s.tile == tile]; gg = t.groupby(pd.cut(t.dev, edges, include_lowest=True), observed=True).ksn
    a2.fill_between(cen, gg.quantile(.25), gg.quantile(.75), color=col, alpha=0.15, lw=0)
    a2.plot(cen, gg.median(), color=col, lw=2, marker='o', ms=5)
    a2.text(cen[-1] + 2, gg.median().iloc[-1], lab.split(' (')[0], color=INK, va='center', fontsize=8)
a2.set_yscale('log'); a2.set_ylim(1, 600); a2.set_xlim(0, 105); a2.set_xticks(edges)
a2.set_xlabel('angle between flow direction and 195° axis (°)\n0 = across the fold (N–S), 90 = along it (E–W)')
a2.set_title('Orientation changes steepness much less than location', loc='left', fontsize=10)
a2.grid(axis='y', color='#e6e6e6', lw=0.6); a2.set_axisbelow(True)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_ksn_location_vs_orientation.png', dpi=200, bbox_inches='tight'); plt.close(fig)
