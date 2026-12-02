import re, json, numpy as np, pandas as pd
from PIL import Image
from scipy import stats
g = json.load(open('figs/georef_strata.json')); k = 2850/1368
im = np.asarray(Image.open('figs/strata150-1.png').convert('RGB')).astype(int)
H, W, _ = im.shape
# legend swatches
codes = []
for m in re.finditer(r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(\w+)</word>', open('figs/st_bbox.html').read()):
    x0, y0, x1, y1, t = m.groups(); x0, y0, y1 = float(x0), float(y0), float(y1)
    if 290 < y0 < 460 and re.match(r'^(Q|T|M|O|A)[A-Za-z0-9]*$', t) and t not in ('Pasir',):
        cy = int((y0+y1)/2*k); xs = int(x0*k)
        row = im[cy, max(0, xs-60):xs-4]; nonw = row[(row.sum(1) < 720)]
        if len(nonw) > 5: codes.append((t, np.median(nonw, 0)))
L = pd.DataFrame([(c, *v) for c, v in codes], columns=['code', 'r', 'g', 'b'])
L['code'] = L.code + L.groupby('code').cumcount().map(lambda i: '' if i == 0 else f'_{i+1}')
print(len(L), 'legend swatches'); 
seg = pd.read_csv('ksn/out3/segments.csv')
seg = seg[seg.coastal & ~seg.cut_north & ~seg.cut_east].copy()
px = (g['a']*seg.lon+g['b']).round().astype(int).values; py = (g['c']*seg.lat+g['d']).round().astype(int).values
inside = (px > 80) & (px < 2780) & (py > 75) & (py < 975) & ~((py > 590) & (px < 1420))
cols = np.full((len(seg), 3), np.nan)
def is_overlay(a):  # black stream lines, yellow/green knickpoint dots, grey label text
    r, g_, b = a[..., 0], a[..., 1], a[..., 2]
    return (a.sum(-1) < 200) | ((r > 200) & (g_ > 200) & (b < 90)) | ((g_ > 220) & (r < 150) & (b < 90))
for i in np.nonzero(inside)[0]:
    w = im[py[i]-6:py[i]+7, px[i]-6:px[i]+7].reshape(-1, 3); w = w[~is_overlay(w)]
    if len(w) > 30: cols[i] = np.median(w, 0)
ok = np.isfinite(cols[:, 0]); seg = seg[ok].copy(); cols = cols[ok]
LC = L[['r', 'g', 'b']].values
d = np.linalg.norm(cols[:, None, :]-LC[None], axis=2); j = d.argmin(1)
seg['unit'] = L.code.values[j]; seg['cdist'] = d.min(1)
# ocean / off-map
seg = seg[~((cols[:, 2] > 225) & (cols[:, 1] > 215) & (cols[:, 0] < 205))]
print('segments on map', len(seg), 'median colour distance to legend', round(seg.cdist.median(), 1), 'frac<25', round((seg.cdist < 25).mean(), 2))
def age(c):
    if c.startswith('QT') or c.startswith('Qt') : return 'Plio-Pleistocene volcanics/sed (QT)'
    if c[0] == 'Q' or c[0] == 'O': return 'Quaternary'
    if c.startswith('Tp'): return 'Pliocene'
    if c.startswith('Tm'): return 'Miocene'
    if c.startswith('To') or c.startswith('Te'): return 'Oligocene-Eocene'
    return 'pre-Tertiary/other'
seg['age'] = seg.unit.map(age); seg['lk'] = np.log(seg.ksn.clip(lower=1))
seg['lonbin'] = (seg.lon/0.25).round()*0.25
print(seg.groupby('age').agg(n=('ksn', 'size'), ksn_med=('ksn', 'median'), lon_min=('lon', 'min'), lon_max=('lon', 'max')).round(2).to_string())
u = seg.groupby('unit').agg(n=('ksn', 'size'), ksn_med=('ksn', 'median'), lon_med=('lon', 'median'), lon_lo=('lon', lambda s: s.quantile(.05)), lon_hi=('lon', lambda s: s.quantile(.95))).round(2)
print(u[u.n >= 25].sort_values('lon_med').to_string())
def r2(cols_):
    X = pd.get_dummies(seg[cols_].astype(str), drop_first=True).values.astype(float); X = np.c_[np.ones(len(seg)), X]
    b, *_ = np.linalg.lstsq(X, seg.lk.values, rcond=None); res = seg.lk.values - X@b
    return 1-res.var()/seg.lk.var(), res
r_u, res_u = r2(['unit']); r_l, _ = r2(['lonbin']); r_b, _ = r2(['unit', 'lonbin']); r_a, _ = r2(['age'])
print(f'R2 log ksn: unit only {r_u:.3f}; age class only {r_a:.3f}; longitude bin only {r_l:.3f}; both {r_b:.3f}')
print(f'-> longitude adds {r_b-r_u:.3f} beyond unit; unit adds {r_b-r_l:.3f} beyond longitude')
seg['res_u'] = res_u
t = seg.groupby('lonbin').agg(n=('ksn', 'size'), ksn_med=('ksn', 'median'), resid_factor=('res_u', lambda s: np.exp(s.median()))).round(2); print(t.to_string())
seg['zone'] = np.where((seg.lon >= 107.2) & (seg.lon < 107.8), 'centre', 'flank')
print('\nwithin-unit: centre (107.2-107.8E) vs flanks, units with >=12 segments on each side')
rows = []
for un, b in seg.groupby('unit'):
    c = b[b.zone == 'centre']; f = b[b.zone == 'flank']
    if len(c) >= 12 and len(f) >= 12:
        rows.append((un, len(c), len(f), round(c.ksn.median(), 1), round(f.ksn.median(), 1), round(c.ksn.median()/f.ksn.median(), 2), stats.mannwhitneyu(c.ksn, f.ksn).pvalue))
print(pd.DataFrame(rows, columns=['unit', 'n_centre', 'n_flank', 'ksn_centre', 'ksn_flank', 'ratio', 'p']).to_string())
for a, b in seg.groupby('age'):
    c = b[b.zone == 'centre']; f = b[b.zone == 'flank']
    if len(c) >= 12 and len(f) >= 12: print(a, len(c), len(f), round(c.ksn.median(), 1), round(f.ksn.median(), 1), 'ratio', round(c.ksn.median()/f.ksn.median(), 2), 'p=%.1e' % stats.mannwhitneyu(c.ksn, f.ksn).pvalue)
seg.to_csv('ksn/out3/segments_units.csv', index=False)
