import numpy as np, rasterio, sys
from rasterio.merge import merge
from rasterio.warp import calculate_default_transform, reproject, Resampling
D=sys.argv[1]
import glob
srcs=[rasterio.open(f) for f in sorted(glob.glob(f'{D}/S08E10[678].tif'))]
m,tr=merge(srcs,nodata=-32768); m=m[0].astype('float32')
m[m==-32768]=np.nan
src_crs='EPSG:4326'; dst='EPSG:32748'
h,w=m.shape
b=rasterio.transform.array_bounds(h,w,tr)
T,W,H=calculate_default_transform(src_crs,dst,w,h,*b,resolution=30)
out=np.full((H,W),np.nan,'float32')
reproject(m,out,src_transform=tr,src_crs=src_crs,dst_transform=T,dst_crs=dst,resampling=Resampling.bilinear,src_nodata=np.nan,dst_nodata=np.nan)
print(out.shape,np.nanmin(out),np.nanmax(out),np.isnan(out).mean(),(out<=0).mean())
out[~(out>0)]=np.nan   # sea / zero-elevation cells removed
with rasterio.open(sys.argv[2],'w',driver='GTiff',height=H,width=W,count=1,dtype='float32',crs=dst,transform=T,nodata=np.nan,compress='deflate') as d: d.write(out,1)
print('land frac',np.isfinite(out).mean())
