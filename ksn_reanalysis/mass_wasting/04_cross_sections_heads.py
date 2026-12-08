import numpy as np, rasterio, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import maximum_filter, minimum_filter
with rasterio.open('mw/crop.tif') as r: Z = r.read(1); T = r.transform
Z0 = np.where(np.isfinite(Z), Z, 0.)
def samp(xa, ya, xb, yb, n=300):
    xs = np.linspace(xa, xb, n)*1e3; ys = np.linspace(ya, yb, n)*1e3; c = ((xs-T.c)/30).astype(int); r = ((T.f-ys)/30).astype(int)
    return np.hypot(xs-xs[0], ys-ys[0])/1e3, Z0[r, c]
L = {'A W-E at N9170.5': (786, 9170.5, 792.5, 9170.5), 'A N-S at E789.8': (789.8, 9173.3, 789.8, 9166.5), 'A NW-SE axis': (788.2, 9172.2, 791.2, 9168.2),
     'B W-E at N9170': (792, 9170, 798.5, 9170), 'B N-S at E794.6': (794.6, 9173.3, 794.6, 9165),
     'C N-S at E809': (809, 9166.5, 809, 9160), 'C W-E at N9164': (806.6, 9164, 815, 9164),
     'D N-S at E819': (819, 9156, 819, 9150), 'D W-E at N9152': (817, 9152, 825, 9152)}
fig, axs = plt.subplots(3, 3, figsize=(18, 11))
for ax, (k, v) in zip(axs.ravel(), L.items()):
    d, z = samp(*v); ax.plot(d, z, 'k'); ax.set_title(k, fontsize=10); ax.grid(alpha=.3)
    print(k, 'min', z.min().round(), 'max', z.max().round(), 'profile(every ~10%):', z[::30].round().astype(int).tolist())
fig.tight_layout(); fig.savefig('mw/xs.png', dpi=60)
# channel heads with almost no relief above them
N = np.load('mw/net.npz'); x, y, zc, A, nxt = N['x'], N['y'], N['zc'], N['A'], N['nxt']
hasdon = np.zeros(x.size, bool); hasdon[nxt[nxt >= 0]] = True; heads = ~hasdon
mx = maximum_filter(Z0, size=41); r = ((T.f-y)/30).astype(int); c = ((x-T.c)/30).astype(int)
rel = mx[r, c]-zc
m = heads & (x > 775e3) & (x < 825e3) & (y < 9186e3) & (zc > 100)
print('channel heads in area', m.sum(), 'with <40 m of relief within 600 m:', (m & (rel < 40)).sum())
np.savez('mw/heads.npz', x=x[m], y=y[m], rel=rel[m], z=zc[m])
for name, (x0, x1, y0, y1) in dict(A=(786, 792.5, 9166, 9173.5), B=(791.5, 798.5, 9164.5, 9173.5), C=(806.5, 816, 9159.5, 9166.5), D=(816.5, 825, 9149.5, 9156), ALL=(775, 825, 9147, 9186)).items():
    k = m & (x > x0*1e3) & (x < x1*1e3) & (y > y0*1e3) & (y < y1*1e3); print(name, 'heads', k.sum(), 'low-relief heads', (k & (rel < 40)).sum(), 'share', round((k & (rel < 40)).sum()/max(k.sum(), 1), 2))
