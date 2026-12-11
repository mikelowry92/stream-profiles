import numpy as np, rasterio, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N = np.load('mw/net.npz'); x, y, A = N['x'], N['y'], N['A']
with rasterio.open('mw/crop.tif') as r: Z = r.read(1); T = r.transform
Z0 = np.where(np.isfinite(Z), Z, 0.); gy, gx = np.gradient(Z0, 30.); sl = np.degrees(np.arctan(np.hypot(gx, gy)))
def hs(az, alt=35):
    a, e = np.radians(az), np.radians(alt); nn = np.sqrt(gx**2+gy**2+1); return (-gx*np.sin(a)*np.cos(e)+gy*np.cos(a)*np.cos(e)+np.sin(e))/nn
H = 0.6*hs(315)+0.4*hs(20)
C = dict(A=(785.5, 792.5, 9165.5, 9173.5), B=(791.5, 798.5, 9164.5, 9173.5), C=(806.5, 816, 9159.5, 9166.5), D=(816.5, 825, 9149.5, 9156))
fig, axs = plt.subplots(2, 2, figsize=(24, 22)); 
for ax, (k, (x0, x1, y0, y1)) in zip(axs.ravel(), C.items()):
    c0, c1 = int((x0*1e3-T.c)/30), int((x1*1e3-T.c)/30); r0, r1 = int((T.f-y1*1e3)/30), int((T.f-y0*1e3)/30); ext = [x0, x1, y0, y1]
    ax.imshow(H[r0:r1, c0:c1], cmap='gray', extent=ext, vmin=0.25, vmax=1.0, interpolation='bilinear')
    ax.imshow(sl[r0:r1, c0:c1], cmap='YlOrRd', alpha=0.35, extent=ext, vmin=0, vmax=40)
    zz = Z0[r0:r1, c0:c1]; X = np.linspace(x0, x1, zz.shape[1]); Y = np.linspace(y1, y0, zz.shape[0])
    cs = ax.contour(X, Y, zz, levels=np.arange(0, 1500, 25), colors='k', linewidths=0.35); ax.clabel(cs, levels=np.arange(0, 1500, 100), fontsize=7, fmt='%d')
    m = (x > x0*1e3) & (x < x1*1e3) & (y > y0*1e3) & (y < y1*1e3); ax.scatter(x[m]/1e3, y[m]/1e3, s=np.clip(np.log10(A[m]/1e6)+0.8, 0.3, 3)*2, color='#1f5fd0', lw=0)
    ax.set_title(k, fontsize=16); ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.set_aspect('equal'); ax.grid(color='w', lw=0.2)
    print(k, 'floor stats: median slope', round(float(np.median(sl[r0:r1, c0:c1])), 1), 'elev p10/p50/p90', np.percentile(zz[zz > 0], [10, 50, 90]).round())
fig.tight_layout(); fig.savefig('mw/close.png', dpi=70)
