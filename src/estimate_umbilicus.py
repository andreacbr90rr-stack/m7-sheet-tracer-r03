"""Approximate umbilicus (scroll axis) for volumes without a published one: per sampled z, the centroid of the filled papyrus
disc (Otsu foreground, holes filled, largest component) on a low-resolution level. Selective reads only (one slice per sample).
Validated against the published umbilicus of PHerc0800 / PHerc1203 (see out/UMB_VALIDATION.json). Output: same JSON format as
the published umbilicus ({"control_points":[{"x","y","z"}]}, L0 voxels)."""
import sys,json,numpy as np,zarr,fsspec
from skimage.filters import threshold_otsu
from scipy import ndimage as ndi
vol,out=sys.argv[1],sys.argv[2]; lev=int(sys.argv[3]) if len(sys.argv)>3 else 4; step=int(sys.argv[4]) if len(sys.argv)>4 else 400
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'
g=zarr.open(fsspec.get_mapper(B+vol),'r'); a=g[str(lev)]; f=2**lev; Z0=g['0'].shape[0]; pts=[]
for z in range(step,Z0-step,step):
    s=a[z//f].astype(np.float32)
    if (s>0).sum()<500: continue
    t=threshold_otsu(s[s>0]); fg=ndi.binary_fill_holes(ndi.binary_closing(s>t,iterations=3)); lab,n=ndi.label(fg)
    if n==0: continue
    sz=np.bincount(lab.ravel()); sz[0]=0; m=lab==sz.argmax()
    if m.sum()<2000: continue
    yy,xx=np.nonzero(m); pts.append(dict(x=float(xx.mean()*f),y=float(yy.mean()*f),z=float(z)))
json.dump(dict(control_points=pts,method=__doc__.split('\n')[0],source=vol,level=lev),open(out,'w'),indent=1); print(len(pts),'points')
