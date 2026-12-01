"""Estimate the umbilicus (spiral core) without a published one: on sampled z-slices of the public m7 surface prediction (level L),
compute the 2D structure tensor; at coherent sheet pixels the dominant gradient direction is the local sheet NORMAL, which for a
wound scroll points (approximately) at the core. The core = weighted least-squares intersection of all normal lines (robust: 3 IRLS
passes with Cauchy weights). Selective reads (one slice per sample). Output: published-umbilicus JSON format (L0 voxels)."""
import sys,json,numpy as np,zarr,fsspec
from skimage.feature import structure_tensor
from scipy import ndimage as ndi
pred,out=sys.argv[1],sys.argv[2]; lev=int(sys.argv[3]) if len(sys.argv)>3 else 2; step=int(sys.argv[4]) if len(sys.argv)>4 else 800
zr=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)>6 else None
loc=tuple(map(float,sys.argv[7:10])) if len(sys.argv)>9 else None  # LOCAL mode: x y half (L0): local centre of curvature of the window
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'
g=zarr.open(fsspec.get_mapper(B+pred),'r'); a=g[str(lev)]; f=2**lev; Z0=g['0'].shape[0]; pts=[]
zs=range(zr[0],zr[1]+1,step) if zr else range(step,Z0-step,step)
for z in zs:
    if loc:
        x0=int(max(0,loc[0]-loc[2])//f); x1=int((loc[0]+loc[2])//f); y0=int(max(0,loc[1]-loc[2])//f); y1=int((loc[1]+loc[2])//f)
        s=(a[z//f,y0:y1,x0:x1]>0).astype(np.float32); oy,ox=y0,x0
    else:
        s=(a[z//f]>0).astype(np.float32); oy,ox=0,0
    if s.sum()<2000: continue
    Arr,Arc,Acc=structure_tensor(s,sigma=3,order='rc'); tr=Arr+Acc; dif=np.sqrt((Arr-Acc)**2+4*Arc**2); coh=dif/(tr+1e-6)
    ang=0.5*np.arctan2(2*Arc,Arr-Acc)  # dominant gradient direction (normal), rows/cols
    yy,xx=np.nonzero((coh>0.6)&(tr>np.percentile(tr[tr>0],50)) if (tr>0).any() else coh>2)
    if len(yy)<500: continue
    sel=np.random.default_rng(0).choice(len(yy),min(len(yy),40000),replace=False); yy,xx=yy[sel],xx[sel]
    ny,nx=np.sin(ang[yy,xx]),np.cos(ang[yy,xx])  # normal unit vector (row,col)
    # line through p with direction n: distance of c to line = |(c-p) x n| ; LS: minimise sum w*((c-p).t)^2 with t = perpendicular to n
    ty,tx=-nx,ny; w=np.ones(len(yy))
    for _ in range(4):
        A=np.stack([ty,tx],1)*np.sqrt(w)[:,None]; b=(ty*yy+tx*xx)*np.sqrt(w)
        c,*_=np.linalg.lstsq(A,b,rcond=None); res=ty*(yy-c[0])+tx*(xx-c[1]); sc=np.median(np.abs(res))+1e-3; w=1/(1+(res/(2*sc))**2)
    pts.append(dict(x=float((c[1]+ox)*f),y=float((c[0]+oy)*f),z=float(z),n_lines=int(len(yy)),median_resid_L0=float(sc*f)))
    print(pts[-1],flush=True)
json.dump(dict(control_points=pts,method='structure-tensor normal-line intersection on m7 surface prediction',source=pred,level=lev),open(out,'w'),indent=1)
