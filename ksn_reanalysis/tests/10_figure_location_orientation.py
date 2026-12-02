import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
s = pd.read_csv('ksn/out3/segments.csv'); s = s[s.coastal & ~s.cut_north & ~s.cut_east & (s.ksn > 0)]
B, O, A, K, G = '#257de0', '#f47230', '#1baf7a', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': G, 'xtick.color': G, 'ytick.color': G})
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
a.scatter(s.lon, s.ksn, s=2, color='#bbbbbb', rasterized=True)
s['lb'] = (s.lon/0.125).round()*0.125; g = s.groupby('lb').ksn.quantile([.25, .5, .75]).unstack(); g = g[s.groupby('lb').size() >= 30]
a.fill_between(g.index, g[.25], g[.75], color=B, alpha=.2, lw=0); a.plot(g.index, g[.5], '-o', color=B, lw=2, ms=4)
a.set_yscale('log'); a.set_ylim(1, 600); a.set_xlabel('Longitude (°E)', color=K); a.set_ylabel('k$_{sn}$ (m$^{0.9}$)', color=K)
a.set_title('Steepness peaks near 107.5°E (median and interquartile range)', loc='left', fontsize=11, color=K)
dev = np.abs(((s.azimuth - 195 + 90) % 180) - 90); s['dev'] = dev; s['db'] = (np.minimum(dev, 89.9)//15)*15+7.5
for t, c, lab in (('S08E106', B, '106–107°E'), ('S08E107', O, '107–108°E'), ('S08E108', A, '108–109°E')):
    q = s[s.tile == t].groupby('db').ksn.quantile([.25, .5, .75]).unstack()
    b.fill_between(q.index, q[.25], q[.75], color=c, alpha=.13, lw=0); b.plot(q.index, q[.5], '-o', color=c, lw=2); b.text(86, q[.5].iloc[-1], lab, color=c, va='center', fontweight='bold', fontsize=9)
b.set_xlim(0, 105); b.set_xticks(range(0, 91, 15)); b.set_xlabel('Angle between flow direction and 195° axis (°)\n0 = across the fold (N–S), 90 = along it (E–W)', color=K)
b.set_title('Orientation changes steepness much less than location', loc='left', fontsize=11, color=K)
fig.tight_layout(); fig.savefig('ksn/out3/fig_ksn_location_vs_orientation.png', dpi=200)
