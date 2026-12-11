"""Segment-based normalized steepness (ksn) for SW Java from the 1-arcsec DEM tiles.

Usage: python ksn_analysis.py wjava_utm30.tif outdir
Outputs segments.csv (one row per independent ~2 km channel segment) and basins.csv.
"""
import sys, numpy as np, pandas as pd, topotoolbox as tt
from pyproj import Transformer

DEM, OUT = sys.argv[1], sys.argv[2]
import os
THETA = float(os.environ.get("THETA", 0.45))   # reference concavity
AMIN_KM2 = 1.0        # channel-head drainage area threshold
SEG = float(os.environ.get("SEG", 2000.0))   # segment length (m) for ksn and flow azimuth
CELL = 30.0

dem = tt.read_tif(DEM)
fd = tt.FlowObject(dem)
acc = fd.flow_accumulation()
s = tt.StreamObject(fd, units='pixels', threshold=AMIN_KM2 * 1e6 / CELL**2)
n = s.stream.size
src, tgt = np.asarray(s.source), np.asarray(s.target)
rows, cols = np.unravel_index(s.stream, dem.shape)
T = dem.transform
x = T.c + (cols + 0.5) * T.a
y = T.f + (rows + 0.5) * T.e
z = dem.z[rows, cols].astype(float)
A = acc.z[rows, cols].astype(float) * CELL**2          # m^2

nxt = np.full(n, -1); nxt[src] = tgt
# check edges are ordered upstream -> downstream
pos = np.full(n, -1); pos[src] = np.arange(src.size)
assert np.all((pos[tgt] == -1) | (pos[tgt] > np.arange(src.size))), 'edge order not topological'

# minima imposition (remove DEM noise bumps so elevation never rises downstream)
zc = z.copy()
for a_, b_ in zip(src, tgt):
    if zc[b_] > zc[a_]: zc[b_] = zc[a_]
# distance from outlet, chi (A0 = 1 m^2 so d z / d chi = ksn), outlet id
dx = np.hypot(x[src] - x[tgt], y[src] - y[tgt])
d = np.zeros(n); chi = np.zeros(n); outlet = np.arange(n)
for i in range(src.size - 1, -1, -1):
    a_, b_ = src[i], tgt[i]
    d[a_] = d[b_] + dx[i]
    chi[a_] = chi[b_] + 0.5 * (A[a_]**-THETA + A[b_]**-THETA) * dx[i]
    outlet[a_] = outlet[b_]

# node SEG metres downstream of every node
cur = np.arange(n)
while True:
    m = (d - d[cur] < SEG) & (nxt[cur] >= 0)
    if not m.any(): break
    cur[m] = nxt[cur[m]]
L = d - d[cur]
ok = L >= SEG
ksn = np.where(ok, (zc - zc[cur]) / np.maximum(chi - chi[cur], 1e-12), np.nan)
az = (np.degrees(np.arctan2(x[cur] - x, y[cur] - y))) % 360      # flow azimuth, deg from N
sinu = L / np.maximum(np.hypot(x[cur] - x, y[cur] - y), 1)

# basins: which outlets are on the coast, which basins are cut by the DEM edge
db = fd.drainagebasins().z
valid = np.isfinite(dem.z)
edge = np.zeros_like(valid); edge[0, :] = edge[-1, :] = edge[:, 0] = edge[:, -1] = True
# tile limits are lat/lon lines, so the data edge is where valid cells meet the rectangle of the source tiles
tr = Transformer.from_crs(dem.georef, 'EPSG:4326', always_xy=True)
lon, lat = tr.transform(x, y)
R, C = np.nonzero(valid)
glon, glat = tr.transform(T.c + (C + .5) * T.a, T.f + (R + .5) * T.e)
tol = 0.0006
LONMAX = float(np.round(glon.max()))
cut_n = np.unique(db[R, C][glat > -7.0 - tol])
cut_e = np.unique(db[R, C][glon > LONMAX - tol])
cut_w = np.unique(db[R, C][glon < 106.0 + tol])
cut_s = np.unique(db[R, C][glat < -8.0 + tol])
node_db = db[rows, cols]
basin_area = np.bincount(db[valid].astype(int)) * CELL**2 / 1e6
out_ids = np.unique(outlet)
o_lon, o_lat = lon[out_ids], lat[out_ids]
is_edge_out = (o_lat > -7.0 - tol) | (o_lon > LONMAX - tol) | (o_lon < 106.0 + tol) | (o_lat < -8.0 + tol)

df = pd.DataFrame(dict(node=np.arange(n), x=x, y=y, lon=lon, lat=lat, z=z, zc=zc, area_km2=A / 1e6, chi=chi,
                       dist_m=d, outlet=outlet, basin=node_db.astype(int), ksn=ksn, azimuth=az, sinuosity=sinu))
df['basin_km2'] = basin_area[df.basin]
df['coastal'] = ~np.isin(df.outlet, out_ids[is_edge_out])
df['cut_north'] = np.isin(df.basin, cut_n)
df['cut_east'] = np.isin(df.basin, cut_e)
df['tile'] = 'S08E' + np.floor(df.lon).astype(int).astype(str)

# independent segments: one node per SEG metres of distance-from-outlet along each channel
seg_id = np.floor(d / SEG)
pick = ok & (nxt >= 0) & (seg_id != seg_id[np.where(nxt >= 0, nxt, 0)])
seg = df[pick].copy()
seg.to_csv(f'{OUT}/segments.csv', index=False, float_format='%.5g')

# basin summaries (comparable to a whole-channel value): slope of z on chi through all channel nodes
recs = []
for o, g in df.groupby('outlet'):
    if g.basin_km2.iloc[0] < 20: continue
    c = g.chi.values; zz = g.zc.values - g.zc.min()
    k = (c * zz).sum() / (c * c).sum()
    head = g.loc[g.dist_m.idxmax()]; mouth = df.loc[o]
    recs.append(dict(outlet=o, mouth_lon=mouth.lon, mouth_lat=mouth.lat, basin_km2=g.basin_km2.iloc[0],
                     relief_m=zz.max(), trunk_len_km=g.dist_m.max() / 1e3, ksn_basin=k,
                     ksn_seg_median=g.ksn.median(),
                     trunk_azimuth=np.degrees(np.arctan2(mouth.x - head.x, mouth.y - head.y)) % 360,
                     coastal=bool(g.coastal.iloc[0]), cut_north=bool(g.cut_north.iloc[0]), cut_east=bool(g.cut_east.iloc[0])))
pd.DataFrame(recs).sort_values('mouth_lon').to_csv(f'{OUT}/basins.csv', index=False, float_format='%.5g')
print('nodes', n, 'segments', len(seg), 'basins>=20km2', len(recs))
print(seg.groupby(['coastal', 'cut_north']).size())
