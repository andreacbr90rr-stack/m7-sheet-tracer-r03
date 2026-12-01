"""Build a LOCAL cylindrical frame for volumes without a published umbilicus (R03 generalisation).
Given a seed point p (L0 x,y) and z range, estimate on the public m7 surface prediction (level 2, slices every dz):
  mode 'curv'  : local centre of curvature = robust LS intersection of sheet-normal lines inside a (2*half)^2 window around p
  mode 'plane' : virtual far centre p - Rbig * n, with n = mean sheet normal at p (window nearly planar; a cylinder of radius Rbig)
Writes an umbilicus-format JSON (vertical axis through the centre at each sampled z) + prints r0, theta0 of p in that frame."""
import sys,json,argparse,numpy as np,zarr,fsspec
from skimage.feature import structure_tensor
ap=argparse.ArgumentParser(); ap.add_argument('pred'); ap.add_argument('out'); ap.add_argument('--x',type=float); ap.add_argument('--y',type=float)
ap.add_argument('--z0',type=int); ap.add_argument('--z1',type=int); ap.add_argument('--dz',type=int,default=500); ap.add_argument('--half',type=float,default=1500)
ap.add_argument('--mode',default='curv'); ap.add_argument('--Rbig',type=float,default=20000); ap.add_argument('--lev',type=int,default=2)
a=ap.parse_args(); B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'
g=zarr.open(fsspec.get_mapper(B+a.pred),'r'); A=g[str(a.lev)]; f=2**a.lev; pts=[]; info=[]
for z in list(range(a.z0,a.z1,a.dz))+[a.z1]:
    x0=int(max(0,a.x-a.half)//f); y0=int(max(0,a.y-a.half)//f); s=(A[z//f,y0:int((a.y+a.half)//f),x0:int((a.x+a.half)//f)]>0).astype(np.float32)
    Arr,Arc,Acc=structure_tensor(s,sigma=3,order='rc'); tr=Arr+Acc; dif=np.sqrt((Arr-Acc)**2+4*Arc**2); coh=dif/(tr+1e-6); ang=0.5*np.arctan2(2*Arc,Arr-Acc)
    msk=(coh>0.6)&(tr>np.percentile(tr[tr>0],50)); yy,xx=np.nonzero(msk)
    if a.mode=='search':
        # choose the ray direction that crosses the sheets most perpendicularly = minimum median run length of the binary prediction
        from scipy.ndimage import map_coordinates
        py,px=(a.y/f-y0),(a.x/f-x0); best=None
        for phi in np.radians(np.arange(0,180,3)):
            d=np.array([np.sin(phi),np.cos(phi)]); t=np.array([-d[1],d[0]]); L=[]
            for u in np.linspace(-a.half/f/2,a.half/f/2,41):
                rr=np.arange(-a.half/f/2,a.half/f/2,0.5); yy_=py+u*t[0]+rr*d[0]; xx_=px+u*t[1]+rr*d[1]
                v=map_coordinates(s,[yy_,xx_],order=0)>0; dv=np.diff(v.astype(np.int8)); st=np.where(dv==1)[0]; en=np.where(dv==-1)[0]
                for q in st:
                    e=en[en>q]
                    if len(e): L.append(e[0]-q)
            if len(L)>20:
                ml=float(np.mean(np.clip(L,0,40)))
                if best is None or ml<best[0]: best=(ml,phi,len(L))
        ny,nx=np.sin(best[1]),np.cos(best[1]); cx,cy=a.x-a.Rbig*nx,a.y-a.Rbig*ny; info.append(dict(z=z,normal_xy=[float(nx),float(ny)],median_run_L2half=float(best[0]),n_runs=best[2]))
    elif a.mode=='plane':
        # mean normal near p (doubled-angle averaging), oriented away from the volume centre is irrelevant: sign chosen so p is outward
        py,px=(a.y/f-y0),(a.x/f-x0); near=np.hypot(yy-py,xx-px)<a.half/f/2; t=2*ang[yy[near],xx[near]]
        m2=np.arctan2(np.sin(t).mean(),np.cos(t).mean())/2; ny,nx=np.sin(m2),np.cos(m2)
        cx,cy=a.x-a.Rbig*nx,a.y-a.Rbig*ny; info.append(dict(z=z,normal_xy=[float(nx),float(ny)]))
    else:
        ny,nx=np.sin(ang[yy,xx]),np.cos(ang[yy,xx]); ty,tx=-nx,ny; w=np.ones(len(yy))
        for _ in range(4):
            M=np.stack([ty,tx],1)*np.sqrt(w)[:,None]; b=(ty*yy+tx*xx)*np.sqrt(w); c,*_=np.linalg.lstsq(M,b,rcond=None)
            res=ty*(yy-c[0])+tx*(xx-c[1]); sc=np.median(np.abs(res))+1e-3; w=1/(1+(res/(2*sc))**2)
        cx,cy=(c[1]+x0)*f,(c[0]+y0)*f; info.append(dict(z=z,resid_L0=float(sc*f)))
    pts.append(dict(x=float(cx),y=float(cy),z=float(z)))
# smooth the axis (median) and freeze it if plane mode
X=np.array([p['x'] for p in pts]); Y=np.array([p['y'] for p in pts])
if a.mode in ('plane','search'): X[:]=np.median(X); Y[:]=np.median(Y)
pts=[dict(x=float(x),y=float(y),z=p['z']) for x,y,p in zip(X,Y,pts)]
cxm,cym=np.median(X),np.median(Y); r0=float(np.hypot(a.x-cxm,a.y-cym)); th0=float(np.degrees(np.arctan2(a.y-cym,a.x-cxm)))
json.dump(dict(control_points=pts,method=f'local frame ({a.mode})',seed=[a.x,a.y],r0=r0,theta0=th0,info=info),open(a.out,'w'),indent=1)
print(json.dumps(dict(r0=round(r0,1),theta0=round(th0,2))))
