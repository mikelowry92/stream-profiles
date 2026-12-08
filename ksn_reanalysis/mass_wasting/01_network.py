import numpy as np, rasterio, topotoolbox as tt
from rasterio.windows import from_bounds
with rasterio.open('ksn/wjava3_utm30.tif') as r:
    w = from_bounds(760e3, 9140e3, 840e3, 9210e3, r.transform).round_offsets().round_lengths(); z = r.read(1, window=w); p = r.profile; p.update(width=z.shape[1], height=z.shape[0], transform=r.window_transform(w))
with rasterio.open('mw/crop.tif', 'w', **p) as o: o.write(z, 1)
dem = tt.read_tif('mw/crop.tif'); fd = tt.FlowObject(dem); acc = fd.flow_accumulation()
s = tt.StreamObject(fd, units='pixels', threshold=0.5e6/900)
n = s.stream.size; src, tgt = np.asarray(s.source), np.asarray(s.target)
rows, cols = np.unravel_index(s.stream, dem.shape); T = dem.transform
x = T.c+(cols+.5)*T.a; y = T.f+(rows+.5)*T.e; zz = dem.z[rows, cols].astype(float); A = acc.z[rows, cols]*900.
nxt = np.full(n, -1); nxt[src] = tgt
zc = zz.copy()
for a, b in zip(src, tgt):
    if zc[b] > zc[a]: zc[b] = zc[a]
dx = np.hypot(x[src]-x[tgt], y[src]-y[tgt]); d = np.zeros(n); chi = np.zeros(n); out = np.arange(n)
for i in range(src.size-1, -1, -1):
    a, b = src[i], tgt[i]; d[a] = d[b]+dx[i]; chi[a] = chi[b]+0.5*(A[a]**-.45+A[b]**-.45)*dx[i]; out[a] = out[b]
np.savez('mw/net.npz', x=x, y=y, z=zz, zc=zc, A=A, d=d, chi=chi, nxt=nxt, out=out, src=src, tgt=tgt, rows=rows, cols=cols)
print(n, 'nodes', dem.shape, [a for a in dir(fd) if not a.startswith('_')])
