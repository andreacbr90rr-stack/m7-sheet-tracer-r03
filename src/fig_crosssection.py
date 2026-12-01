"""CT cross-section (one L0 z-slice, selective read) with the intersection curves of traced/official surfaces overlaid.
usage: fig_crosssection.py <vol_prefix> <z> <out.png> name1=dir1 [name2=dir2 ...]   (dirs = tifxyz; curve = cells with |z-z0|<=1)"""
import sys,numpy as np,tifffile,zarr,fsspec,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
vol,z0,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]; S=[a.split('=',1) for a in sys.argv[4:]]
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'; curves={}
for n,d in S:
    import json,os
    from scipy.ndimage import zoom
    X,Y,Z=[tifffile.imread(f'{d}/{c}.tif').astype(np.float32) for c in 'xyz']
    sc=json.load(open(f'{d}/meta.json')).get('scale',[0.5])[0]; up=max(1,int(round(0.5/sc)))
    if up>1:
        v=zoom((X>0).astype(np.uint8),up,order=0)>0; X,Y,Z=[zoom(A,up,order=1) for A in (X,Y,Z)]; X[~v]=-1
    m=(X>0)&(np.abs(Z-z0)<=1.0); curves[n]=(X[m],Y[m])
ref=[c for n,c in curves.items() if not n.startswith('official')] or list(curves.values())
allx=np.concatenate([c[0] for c in ref]); ally=np.concatenate([c[1] for c in ref])
x0,x1=int(allx.min())-150,int(allx.max())+150; y0,y1=int(ally.min())-150,int(ally.max())+150
ct=zarr.open(fsspec.get_mapper(B+vol),'r')['0'][z0,y0:y1,x0:x1]
fig,ax=plt.subplots(1,2,figsize=(16,8)); 
for a in ax: a.imshow(ct,cmap='gray',extent=(x0,x1,y1,y0))
cols=['#ff3030','#30a0ff','#ffd000','#30ff60']
for k,(n,(x,y)) in enumerate(curves.items()):
    ins=(x>x0)&(x<x1)&(y>y0)&(y<y1); ax[1].scatter(x[ins],y[ins],s=0.3,c=cols[k%4],label=n,alpha=0.8)
ax[1].set_xlim(x0,x1); ax[1].set_ylim(y1,y0)
ax[1].legend(markerscale=20,loc='upper right'); ax[0].set_title(f'CT z={z0} (L0, {vol.split("/")[0]})'); ax[1].set_title('surface intersections with this slice')
plt.tight_layout(); plt.savefig(out,dpi=90); print(out,ct.shape)
