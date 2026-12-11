import numpy as np, pandas as pd
from scipy import stats
pd.set_option('display.width',200)
s=pd.read_csv('segments.csv'); b=pd.read_csv('basins.csv')
print(b[b.coastal].round(1).to_string(index=False))
s=s[s.coastal & ~s.cut_north & ~s.cut_east].copy()
print('segments used',len(s), 'ksn<=0:',(s.ksn<=0).sum())
AX=195.0
s['c2']=np.cos(2*np.radians(s.azimuth-AX))            # +1 along 195/015, -1 perpendicular
s['dev']=np.abs(((s.azimuth-AX+90)%180)-90)           # 0..90 deg from the 195 axis
s['cls']=pd.cut(s.dev,[-1,25,65,91],labels=['across fold (N-S)','oblique','along fold (E-W)'])
s['lk']=np.log10(s.ksn.clip(lower=1))
s['blk']=(s.x//10000).astype(int).astype(str)+'_'+(s.y//10000).astype(int).astype(str)
def r2(y,X):
    X=np.c_[np.ones(len(y)),X]; be=np.linalg.lstsq(X,y,rcond=None)[0]; return 1-((y-X@be)**2).sum()/((y-y.mean())**2).sum(), be
for name,g in [('all',s)]+list(s.groupby('tile')):
    print(f'\n== {name}: n={len(g)} median ksn {g.ksn.median():.1f} mean {g.ksn.mean():.1f}')
    print(g.groupby('cls',observed=True).ksn.agg(['size','median','mean']).round(1))
    print('  R2 log ksn ~ cos2: %.3f | Spearman ksn vs dev: rho=%.3f'%(r2(g.lk.values,g.c2.values)[0],stats.spearmanr(g.dev,g.ksn)[0]))
# variance partition
tile=(s.tile=='S08E107').values.astype(float)
print('\nR2 tile only %.3f'%r2(s.lk.values,tile)[0])
def demean(v,k): return v-v.groupby(k).transform('mean')
for key in ['blk','outlet']:
    y=demean(s.lk,s[key]); c=demean(s.c2,s[key])
    r,be=r2(y.values,c.values)
    between=1-(y**2).sum()/((s.lk-s.lk.mean())**2).sum()
    # cluster bootstrap over groups
    ks=s[key].unique(); rng=np.random.default_rng(0); bs=[]
    grp={k:(y[s[key]==k].values,c[s[key]==k].values) for k in ks}
    for _ in range(1000):
        pick=rng.choice(ks,len(ks)); yy=np.concatenate([grp[k][0] for k in pick]); cc=np.concatenate([grp[k][1] for k in pick])
        bs.append((cc*yy).sum()/(cc*cc).sum())
    lo,hi=np.percentile(bs,[2.5,97.5])
    print(f'{key}: groups={len(ks)} explain {between:.3f} of var; within-group orientation R2 {r:.3f} (of within var); slope {be[1]:.3f} [{lo:.3f},{hi:.3f}] -> ratio along-axis/perp = {10**(2*be[1]):.2f} [{10**(2*lo):.2f},{10**(2*hi):.2f}]')
# also control for elevation & area
X=np.c_[tile,s.c2]; print('R2 tile+cos2 %.3f'%r2(s.lk.values,X)[0])
print('\nksn by 0.25deg longitude bin:'); print(s.groupby((s.lon//0.25)*0.25).ksn.agg(['size','median']).round(1).T.to_string())
print('\nksn by elevation bin:'); print(s.groupby(pd.cut(s.zc,[0,100,250,500,1000,3000])).ksn.agg(['size','median']).round(1).T.to_string())
print('\nclass share by tile:'); print(pd.crosstab(s.tile,s.cls,normalize='index').round(2))
# trunk vs tributary proxy: area
print(s.groupby(pd.cut(s.area_km2,[1,5,25,100,5000])).ksn.agg(['size','median']).round(1).T.to_string())
