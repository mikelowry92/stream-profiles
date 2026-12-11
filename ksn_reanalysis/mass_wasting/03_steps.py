import numpy as np, pandas as pd
N = np.load('mw/net.npz'); x, y, zc, A, d, nxt, out = [N[k] for k in 'x y zc A d nxt out'.split()]
n = x.size; don = np.full(n, -1); best = np.zeros(n)
for i in np.nonzero(nxt >= 0)[0]:
    j = nxt[i]
    if A[i] > best[j]: best[j] = A[i]; don[j] = i
outs = np.load('mw/outs.npy'); rows = []
for o in outs:
    t = [o]
    while don[t[-1]] >= 0: t.append(don[t[-1]])
    t = np.array(t); D, Z = d[t], zc[t]
    # steps: 500 m windows with gradient > 0.12; merge
    g = np.zeros(len(t)); j = np.searchsorted(D, D+500).clip(max=len(t)-1); g = (Z[j]-Z)/np.maximum(D[j]-D, 1)
    i = 0
    while i < len(t):
        if g[i] > 0.12 and A[t[i]] > 2e6:
            k = i
            while k+1 < len(t) and g[k+1] > 0.08: k += 1
            k2 = j[k]; ja = np.searchsorted(D, D[k2]+1500).clip(max=len(t)-1); jb = np.searchsorted(D, max(D[i]-1500, 0))
            rows.append(dict(mouth_E=round(x[o]/1e3, 1), step_E=round(x[t[i]]/1e3, 1), step_N=round(y[t[i]]/1e3, 1), base_m=round(Z[i]), top_m=round(Z[k2]), height_m=round(Z[k2]-Z[i]), length_m=round(D[k2]-D[i]),
                             area_km2=round(A[t[i]]/1e6), grad_above=round((Z[ja]-Z[k2])/max(D[ja]-D[k2], 1), 3), grad_below=round((Z[i]-Z[jb])/max(D[i]-D[jb], 1), 3)))
            i = k2+1
        else: i += 1
F = pd.DataFrame(rows); F = F[F.height_m >= 60]; print(F.to_string(index=False)); F.to_csv('mw/steps.csv', index=False)
