import re, json, numpy as np, pandas as pd
from PIL import Image
from pyproj import Transformer
from scipy.spatial import cKDTree
from scipy.ndimage import distance_transform_edt
g = json.load(open('figs/georef_kp.json')); k = 150/72
lab = {}
for m in re.finditer(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(\d+)</word>', open('figs/kp_bbox.html').read()):
    x0, y0, x1, y1, t = m.groups(); n = int(t)
    if 1 <= n <= 42 and float(x0) > 300 and n not in lab: lab[n] = ((float(x0)+float(x1))/2*k, (float(y0)+float(y1))/2*k)
im = np.asarray(Image.open('figs/kpmap150-1.png').convert('RGB')).astype(int)
mask = (im[..., 0] > 180) & (im[..., 1] < 90) & (im[..., 2] > 150)
# remove label glyphs from the mask
for n, (x, y) in lab.items(): mask[int(y)-14:int(y)+14, int(x)-18:int(x)+18] = False
mask[900:1000, 700:1100] = False
my, mx = np.nonzero(mask); MT = cKDTree(np.c_[mx, my])
D = distance_transform_edt(~mask)
tr = Transformer.from_crs('EPSG:4326', 'EPSG:32748', always_xy=True)
seg = pd.read_csv('ksn/out3/segments.csv')
px = g['a']*seg.lon+g['b']; py = g['c']*seg.lat+g['d']
ok = (px > 0) & (px < mask.shape[1]-1) & (py > 0) & (py < mask.shape[0]-1)
seg['dmag'] = 99.; seg.loc[ok, 'dmag'] = D[py[ok].round().astype(int), px[ok].round().astype(int)]
seg['px'] = px; seg['py'] = py
big = seg[(seg.area_km2 >= 2) & (seg.dmag <= 4)]
BT = cKDTree(big[['px', 'py']].values)
rows = []
for n, (lx, ly) in sorted(lab.items()):
    d, i = MT.query([lx, ly]); hx, hy = mx[i], my[i]
    d2, j = BT.query([hx, hy]); h = big.iloc[j]
    b = seg[(seg.outlet == h.outlet)]
    trunk = b[(b.dmag <= 4) & (b.area_km2 >= 2)]
    mouth = b.loc[b.dist_m.idxmin()]
    rows.append(dict(stream=n, lab_x=round(lx), lab_y=round(ly), snap_px=round(d), seg_px=round(d2), outlet=int(h.outlet), mouth_lon=round(mouth.lon, 3), mouth_lat=round(mouth.lat, 3),
                     basin_km2=round(h.basin_km2), n_basin=len(b), ksn_basin=round(b.ksn.median(), 1), n_trunk=len(trunk), ksn_trunk=round(trunk.ksn.median(), 1),
                     usable=bool(h.coastal and not h.cut_north and not h.cut_east)))
df = pd.DataFrame(rows); df.to_csv('ksn/out3/numbered_streams.csv', index=False); print(df.to_string())
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(30, 11)); ax.imshow(im.astype(np.uint8))
cols = plt.cm.tab20(np.arange(20))
for r in rows:
    b = seg[(seg.outlet == r['outlet']) & (seg.area_km2 >= 2)]
    ax.scatter(b.px, b.py, s=3, color=cols[r['stream'] % 20])
    ax.text(r['lab_x'], r['lab_y']-22, str(r['stream']), color='white', fontsize=9, ha='center', bbox=dict(fc=cols[r['stream'] % 20], pad=1))
ax.set_xlim(500, 3200); ax.set_ylim(1100, 200); fig.savefig('figs/t1_check.png', dpi=75, bbox_inches='tight')
