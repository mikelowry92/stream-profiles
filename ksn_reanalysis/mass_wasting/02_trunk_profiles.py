import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N = np.load('mw/net.npz'); x, y, z, zc, A, d, chi, nxt, out = [N[k] for k in 'x y z zc A d chi nxt out'.split()]
n = x.size
# largest donor
don = np.full(n, -1); best = np.zeros(n)
for i in np.nonzero(nxt >= 0)[0]:
    j = nxt[i]
    if A[i] > best[j]: best[j] = A[i]; don[j] = i
outs = [o for o in np.unique(out) if nxt[o] < 0 and zc[o] < 20 and 775e3 <= x[o] <= 825e3 and y[o] < 9175e3 and A[out == o].max() >= 8e6]
outs.sort(key=lambda o: x[o]); print(len(outs), 'coastal basins >= 8 km2')
rows = []; fig, axs = plt.subplots(6, 6, figsize=(26, 20)); axs = axs.ravel(); trunks = {}
for k, o in enumerate(outs):
    t = [o]
    while don[t[-1]] >= 0: t.append(don[t[-1]])
    t = np.array(t); trunks[o] = t
    D, Z, AA = d[t], zc[t], A[t]
    # gradient over 600 m window
    g = np.full(len(t), np.nan)
    for i in range(len(t)):
        j = np.searchsorted(D, D[i]+600)
        if j < len(t): g[i] = (Z[j]-Z[i])/(D[j]-D[i])
    flat = (g < 0.006) & (Z > 80)
    # group flats
    i = 0
    while i < len(t):
        if flat[i]:
            j = i
            while j+1 < len(t) and flat[j+1]: j += 1
            L = D[j]-D[i]+600
            # steepest 600 m gradient within 2.5 km downstream
            m = (D < D[i]) & (D > D[i]-2500); gd = np.nanmax(g[m]) if m.any() else np.nan
            mu = (D > D[j]+600) & (D < D[j]+3100); gu = np.nanmax(g[mu]) if mu.any() else np.nan
            if L >= 900 and gd > 0.05:
                rows.append(dict(basin_x_km=round(x[o]/1e3, 1), flat_x=round(x[t[i]]/1e3, 2), flat_y=round(y[t[i]]/1e3, 2), elev=round(Z[i]), flat_len_m=round(L), area_km2=round(AA[i]/1e6, 1),
                                 drop_below_m=round(Z[i]-Z[np.searchsorted(D, max(D[i]-2500, 0))]), max_grad_below=round(gd, 3), max_grad_above=round(gu, 3) if np.isfinite(gu) else None))
            i = j+1
        else: i += 1
    if k < 36:
        a = axs[k]; a.plot(D/1e3, Z, 'k', lw=1); a.scatter(D[flat]/1e3, Z[flat], s=6, color='r', zorder=3)
        a.set_title(f'mouth E{x[o]/1e3:.1f}  {AA[0]/1e6:.0f} km2', fontsize=9)
F = pd.DataFrame(rows); print(F.to_string()); F.to_csv('mw/perched_flats.csv', index=False)
fig.tight_layout(); fig.savefig('mw/profiles.png', dpi=60)
np.save('mw/outs.npy', np.array(outs))
