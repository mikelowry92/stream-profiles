import numpy as np, pandas as pd, rasterio, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
N = np.load('mw/net.npz'); x, y, A = N['x'], N['y'], N['A']
with rasterio.open('mw/crop.tif') as r: Z = r.read(1); T = r.transform
Z0 = np.where(np.isfinite(Z), Z, 0.); gy, gx = np.gradient(Z0, 30.)
def hs(az, alt=35):
    a, e = np.radians(az), np.radians(alt); nn = np.sqrt(gx**2+gy**2+1); return (-gx*np.sin(a)*np.cos(e)+gy*np.cos(a)*np.cos(e)+np.sin(e))/nn
H = 0.6*hs(315)+0.4*hs(20); x0, x1, y0, y1 = 774, 827, 9146, 9186
c0, c1 = int((x0*1e3-T.c)/30), int((x1*1e3-T.c)/30); r0, r1 = int((T.f-y1*1e3)/30), int((T.f-y0*1e3)/30)
fig, ax = plt.subplots(figsize=(15, 15*(y1-y0)/(x1-x0)+0.6))
ax.imshow(H[r0:r1, c0:c1], cmap='gray', extent=[x0, x1, y0, y1], vmin=0.25, vmax=1.0); ax.imshow(np.where(Z[r0:r1, c0:c1] > 0, Z[r0:r1, c0:c1], np.nan), cmap='terrain', alpha=0.22, extent=[x0, x1, y0, y1])
m = (A > 3e6); ax.scatter(x[m]/1e3, y[m]/1e3, s=np.clip(np.log10(A[m]/1e6), 0.3, 3)*0.8, color='#257de0', lw=0)
S = pd.read_csv('mw/steps.csv'); S = S[(S.step_N < 9175) & (S.height_m >= 80)]
ax.scatter(S.step_E, S.step_N, s=S.height_m*0.9, facecolor='none', edgecolor='#f47230', lw=2, label='Step on trunk stream (circle size = height)')
for k, (a, b, c, d_) in dict(A=(786.3, 791.8, 9167, 9173), B=(792.3, 797.5, 9165, 9173), C=(807, 811.5, 9162, 9165.6), D=(817.5, 821, 9152.3, 9155.5)).items():
    ax.add_patch(Rectangle((a, c), b-a, d_-c, fill=False, ec='#191919', lw=1.6, ls='--')); ax.text(a+0.2, d_-0.2, k, fontsize=15, fontweight='bold', va='top', color='#191919', bbox=dict(fc='w', ec='none', pad=1.5, alpha=.8))
for lab, e, n_ in (('1', 822.9, 9160.9), ('2', 813.0, 9169.0)): ax.text(e+0.9, n_, lab, fontsize=14, fontweight='bold', color='#f47230', va='center', bbox=dict(fc='w', ec='none', pad=1.5, alpha=.8))
ax.set_xlabel('UTM 48S easting (km)'); ax.set_ylabel('northing (km)'); ax.legend(loc='lower left', fontsize=10, framealpha=.9)
ax.set_title('Candidate mass-wasting features, SW Java coast 775–825 km E', loc='left', fontsize=13)
ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); fig.tight_layout(); fig.savefig('mw/fig_mass_wasting_candidates.png', dpi=110)
