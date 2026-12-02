import numpy as np, pandas as pd
from scipy import stats
from pyproj import Transformer
seg = pd.read_csv('ksn/out3/segments.csv')
ns = pd.read_csv('ksn/out3/numbered_streams.csv').set_index('stream')
ns.loc[21, 'outlet'] = ns.loc[22, 'outlet']     # checked by eye: stream 21 drains to the 107.42E mouth
rate = {2: 0.5, 9: 0.5, 15: 0.57, 20: 1.4, 21: 2.7, 25: 1.3, 26: 0.94, 29: 0.46, 34: 0.35, 39: 0.32}
use = seg[seg.coastal & ~seg.cut_north & ~seg.cut_east]
rows = []
for s, r in rate.items():
    b = seg[seg.outlet == ns.loc[s, 'outlet']]; m = b.loc[b.dist_m.idxmin()]
    w = use[(use.lon > m.lon-0.06) & (use.lon < m.lon+0.06)]
    low = b[b.dist_m < 8000]
    rows.append(dict(stream=s, rate=r, mouth_lon=round(m.lon, 2), basin_km2=round(b.basin_km2.iloc[0]), n=len(b), ksn_basin=round(b.ksn.median(), 1), ksn_lower8km=round(low.ksn.median(), 1), ksn_lonwindow=round(w.ksn.median(), 1)))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv('ksn/out3/terrace_vs_ksn.csv', index=False)
for col in ('ksn_basin', 'ksn_lower8km', 'ksn_lonwindow'):
    for label, tt in (('map value 1.4 for S20', T), ('profile value 0.5 for S20', T.assign(rate=T.rate.where(T.stream != 20, 0.5))), ('without S21', T[T.stream != 21])):
        rho, p = stats.spearmanr(tt.rate, tt[col]); print(f'{col:14s} {label:26s} n={len(tt)} Spearman rho={rho:.2f} p={p:.3f}')
# all 42 numbered streams: which rank are 20 and 21?
ns['ksn_basin2'] = [seg[seg.outlet == o].ksn.median() for o in ns.outlet]
bas = ns.drop_duplicates('outlet').sort_values('ksn_basin2', ascending=False)
print(bas[['mouth_lon', 'basin_km2', 'ksn_basin2']].head(8).round(1).to_string())
# Garsela fault (approximate trace)
tr = Transformer.from_crs('EPSG:4326', 'EPSG:32748', always_xy=True)
A = np.array(tr.transform(107.52, -7.36)); B = np.array(tr.transform(107.82, -7.08))
P = seg[['x', 'y']].values; t = np.clip(((P-A)@(B-A))/((B-A)@(B-A)), 0, 1); d = np.linalg.norm(P-(A+t[:, None]*(B-A)), axis=1)/1e3
seg['d_fault'] = d
v = seg[~seg.cut_east & (seg.lon > 107.0) & (seg.lon < 108.3) & (seg.area_km2 >= 1)]
v = v.assign(bin=pd.cut(v.d_fault, [0, 5, 10, 15, 20, 30, 40, 60, 100]))
print(v.groupby('bin', observed=True).agg(n=('ksn', 'size'), ksn_med=('ksn', 'median'), z_med=('z', 'median')).round(1).to_string())
print('Spearman ksn vs distance', stats.spearmanr(v.d_fault, v.ksn))
