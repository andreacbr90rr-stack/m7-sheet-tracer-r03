"""Make a render-ready copy of a traced tifxyz: holes (unassigned cells) inside a chosen window are filled by nearest-valid
coordinate (ndi.distance_transform_edt indices) then lightly smoothed; filled cells are saved in filled_mask.npy and are
EXCLUDED from any scoring/candidate statistics. Chooses the n x n window with maximum valid fraction (step 50)."""
import sys,os,json,shutil,numpy as np,tifffile
from scipy import ndimage as ndi
src,dst,n=sys.argv[1],sys.argv[2],int(sys.argv[3]); os.makedirs(dst,exist_ok=True)
X,Y,Z=[tifffile.imread(f'{src}/{c}.tif') for c in 'xyz']; v=X>0; H,W=v.shape
I=ndi.uniform_filter(v.astype(np.float32),n,mode='constant')
best=(-1,0,0)
for r in range(n//2,H-n//2+1,25):
    for c in range(n//2,W-n//2+1,25):
        if I[r,c]>best[0]: best=(I[r,c],r-n//2,c-n//2)
f,r0,c0=best; print('window valid frac',round(float(f),4),'r0',r0,'c0',c0)
idx=ndi.distance_transform_edt(~v,return_distances=False,return_indices=True)
out={}
for nm,A in zip('xyz',(X,Y,Z)):
    F=A[idx[0],idx[1]].astype(np.float32); Fs=ndi.gaussian_filter(F,1.5); F=np.where(v,A,Fs); out[nm]=F
for nm in 'xyz': tifffile.imwrite(f'{dst}/{nm}.tif',out[nm])
meta=json.load(open(f'{src}/meta.json')); meta['filled_for_render']=dict(window=[int(r0),int(c0),n],valid_frac_in_window=round(float(f),4))
json.dump(meta,open(f'{dst}/meta.json','w'),indent=1); np.save(f'{dst}/filled_mask.npy',~v)
print(json.dumps(dict(r0=int(r0),c0=int(c0),n=n,valid_frac=round(float(f),4))))
