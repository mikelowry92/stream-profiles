import numpy as np, sys, json, glob, os, shapefile
from PIL import Image
from scipy.ndimage import distance_transform_edt
from scipy.optimize import least_squares
which = sys.argv[1]
P = {}
for f in sorted(glob.glob('pg/PG*.shp')):
    try:
        r = shapefile.Reader(f); pts = np.array([s.points[0] for s in r.shapes() if s.points])
        if len(pts) > 5 and pts[:,0].max()<109.2 and pts[:,0].min()>106 and pts[:,1].min()>-8.0 and pts[:,1].max()<-6.8: P[int(os.path.basename(f)[2:-4])] = pts
    except Exception as e: pass
allp = np.vstack([p[::max(1, len(p)//60)] for p in P.values()])
lon, lat = allp[:, 0], allp[:, 1]
print(len(P), 'streams', lon.min(), lon.max(), lat.min(), lat.max())
if which == 'kp':
    im = np.asarray(Image.open('figs/kpmap150-1.png').convert('RGB')).astype(int)
    mask = (im[..., 0] > 180) & (im[..., 1] < 90) & (im[..., 2] > 150)
    a0s = np.arange(1100, 1400, 10)
else:
    im = np.asarray(Image.open('figs/strata150-1.png').convert('RGB')).astype(int)
    mask = im.sum(-1) < 90
    mask[560:, :1420] = False   # legend
    a0s = np.arange(950, 1250, 10)
print('mask px', mask.sum())
D = np.clip(distance_transform_edt(~mask), 0, 30)
H, W = D.shape
def cost(p, full=False):
    x = p[0]*lon + p[1]; y = p[2]*lat + p[3]
    ok = (x >= 0) & (x < W-1) & (y >= 0) & (y < H-1)
    r = np.full(len(x), 30.)
    r[ok] = D[np.round(y[ok]).astype(int), np.round(x[ok]).astype(int)]
    return r if full else r.mean()
best = (1e9, None)
for a in a0s:
    for c in (-a, -a*1.008, -a*0.992):
        X = a*lon; Y = c*lat
        for b in np.arange(-X.min(), W - X.max(), 8):
            for d in np.arange(-Y.min(), H - Y.max(), 8):
                v = cost((a, b, c, d))
                if v < best[0]: best = (v, (a, b, c, d))
print('grid', best)
# local brute refine
bp, bv = np.array(best[1]), best[0]
for it in range(4):
    for i, st in enumerate([2, 2, 2, 2]):
        for k in range(-8, 9):
            q = bp.copy(); q[i] += k*st/(2**it) * (1 if i in (1, 3) else 1)
            if i in (0, 2):  # scale change about data centre
                j = i+1; cen = lon.mean() if i == 0 else lat.mean(); q[j] = bp[j] + (bp[i]-q[i])*cen
            v = cost(q)
            if v < bv: bv, bp = v, q
print('brute', bv, bp, 'frac<4px', (cost(bp, True) < 4).mean())
json.dump(dict(zip('abcd', bp)), open(f'figs/georef_{which}.json', 'w'))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(24, 9)); ax.imshow(im.astype(np.uint8))
for k, pts in P.items():
    x = bp[0]*pts[:, 0]+bp[1]; y = bp[2]*pts[:, 1]+bp[3]
    ax.plot(x, y, '-', color='cyan' if which == 'kp' else 'red', lw=0.7)
    ax.text(x[np.argmin(y)], y.min()-6, str(k), color='white' if which == 'kp' else 'blue', fontsize=6, ha='center')
ax.set_xlim(0, W); ax.set_ylim(H, 0); fig.savefig(f'figs/georef_{which}.png', dpi=110, bbox_inches='tight')
