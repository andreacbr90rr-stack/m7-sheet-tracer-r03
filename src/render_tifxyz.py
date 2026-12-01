"""Render a surface volume from a tifxyz mesh + OME-zarr CT volume (anonymous HTTPS, uncompressed 128^3 chunks).
Window: grid rows [r0,r0+n), cols [c0,c0+n). Each grid cell upsampled by 1/scale (=20) -> 1 voxel per surface pixel.
Normals from grid cross-products (Gaussian-smoothed). Layers k=-L..L sampled along the normal, trilinear interpolation.
Output: local zarr [2L+1, H, W] uint8 + positions .npy (3D coords xyz of layer-0 pixels, float32, every 4th px) for coordinates."""
import sys, os, json, math, time, numpy as np, tifffile, requests, zarr, concurrent.futures as cf, argparse
from scipy.ndimage import zoom, gaussian_filter, map_coordinates
ap=argparse.ArgumentParser(); ap.add_argument('mesh'); ap.add_argument('volprefix'); ap.add_argument('out')
ap.add_argument('--r0',type=int); ap.add_argument('--c0',type=int); ap.add_argument('--n',type=int); ap.add_argument('--L',type=int,default=15)
ap.add_argument('--cache',default='chunkcache'); ap.add_argument('--um',type=float,default=8.64)
a=ap.parse_args(); t0=time.time()
B="https://vesuvius-challenge-open-data.s3.amazonaws.com/"
meta=json.load(open(a.mesh+'/meta.json')); up=int(round(1/meta['scale'][0]))
X,Y,Zc=[tifffile.imread(f"{a.mesh}/{c}.tif").astype(np.float64) for c in 'xyz']
sl=(slice(a.r0,a.r0+a.n+1),slice(a.c0,a.c0+a.n+1))
G=np.stack([X[sl],Y[sl],Zc[sl]],-1)  # (n+1,n+1,3) xyz
assert (G>0).all(), 'window has invalid mesh points'
d_r=np.linalg.norm(np.diff(G,axis=0),axis=-1).mean(); d_c=np.linalg.norm(np.diff(G,axis=1),axis=-1).mean()
print('mean grid spacing (voxels): rows',round(d_r,2),'cols',round(d_c,2),'upsample',up)
P=np.stack([zoom(G[...,i],up,order=1)[:a.n*up,:a.n*up] for i in range(3)],-1).astype(np.float32)  # (H,W,3)
du=np.gradient(G,axis=1); dv=np.gradient(G,axis=0); N=np.cross(du,dv); nn=np.linalg.norm(N,axis=-1,keepdims=True)
bad=~np.isfinite(N).all(-1)|(nn[...,0]<1e-6); N=np.where(bad[...,None],0,N/np.maximum(nn,1e-6))
if bad.any():  # R03 fix: degenerate cells (duplicated filled coordinates) take the normal of the nearest valid cell
    from scipy.ndimage import distance_transform_edt
    ii=distance_transform_edt(bad,return_distances=False,return_indices=True); N=N[ii[0],ii[1]]
N=np.stack([gaussian_filter(N[...,i],1.0) for i in range(3)],-1); N/=np.linalg.norm(N,axis=-1,keepdims=True)
N=np.stack([zoom(N[...,i],up,order=1)[:a.n*up,:a.n*up] for i in range(3)],-1); N/=np.linalg.norm(N,axis=-1,keepdims=True); N=N.astype(np.float32)
H,W=P.shape[:2]; L=a.L
# chunks needed
za=requests.get(B+a.volprefix+"0/.zarray").json(); C=za['chunks'][0]; assert za['compressor'] is None
need=set()
for k in (-L-1,0,L+1):
    Q=P+k*N; zz,yy,xx=(Q[...,2]//C).astype(int),(Q[...,1]//C).astype(int),(Q[...,0]//C).astype(int)
    for dz in (0,1):
        for dy in (0,1):
            for dx in (0,1):
                pass
    need|=set(zip(zz.ravel()[::7].tolist(),yy.ravel()[::7].tolist(),xx.ravel()[::7].tolist()))
# dilate by 1 chunk in each dim to be safe for trilinear neighbours at boundaries
need={(z+dz,y+dy,x+dx) for z,y,x in need for dz in (-1,0,1) for dy in (-1,0,1) for dx in (-1,0,1)}
os.makedirs(a.cache,exist_ok=True); nbytes=[0]
def fetch(k):
    f=f"{a.cache}/{'_'.join(map(str,k))}.npy"
    if os.path.exists(f): return
    r=requests.get(B+a.volprefix+"0/"+"/".join(map(str,k)),timeout=120)
    if r.status_code==404: np.save(f,np.zeros((C,C,C),np.uint8)); return
    r.raise_for_status(); nbytes[0]+=len(r.content); np.save(f,np.frombuffer(r.content,np.uint8).reshape(C,C,C))
print('chunks needed',len(need)); 
with cf.ThreadPoolExecutor(24) as ex: list(ex.map(fetch,sorted(need)))
print('downloaded bytes',nbytes[0],'sec',round(time.time()-t0,1))
# dense sub-volume over needed chunk bbox (memory check)
zs,ys,xs=zip(*need); z0,y0,x0=min(zs),min(ys),min(xs); z1,y1,x1=max(zs)+1,max(ys)+1,max(xs)+1
shape=((z1-z0)*C,(y1-y0)*C,(x1-x0)*C); print('dense subvolume',shape, np.prod(shape)/1e9,'GB')
sub=np.lib.format.open_memmap(a.cache+'_sub_'+os.path.basename(a.out)+'.npy',mode='w+',dtype=np.uint8,shape=shape)
for (z,y,x) in need:
    sub[(z-z0)*C:(z-z0+1)*C,(y-y0)*C:(y-y0+1)*C,(x-x0)*C:(x-x0+1)*C]=np.load(f"{a.cache}/{z}_{y}_{x}.npy")
sub.flush()
out=np.zeros((2*L+1,H,W),np.uint8)
for i,k in enumerate(range(-L,L+1)):
    Q=P+k*N
    for r in range(0,H,512):
        q=Q[r:r+512]
        coords=np.stack([q[...,2]-z0*C,q[...,1]-y0*C,q[...,0]-x0*C])
        out[i,r:r+512]=np.clip(map_coordinates(sub,coords,order=1,mode='constant',cval=0),0,255).astype(np.uint8)
g=zarr.open_group(a.out,'w'); g.create_dataset('0',data=out,chunks=(2*L+1,128,128),compressor=None,dimension_separator='/')
g.attrs.update(dict(multiscales=[dict(axes=[dict(name=n,type='space',unit='micrometer') for n in 'zyx'],datasets=[dict(path='0',coordinateTransformations=[dict(type='scale',scale=[a.um]*3)])])],
  render_info=dict(mesh=a.mesh,vol=a.volprefix,r0=a.r0,c0=a.c0,n=a.n,L=L,up=up,normal='cross(d/dcol,d/drow), gaussian sigma=1 grid cell',interp='trilinear')))
np.save(a.out+'_xyz_every4px.npy',P[::4,::4].astype(np.float32)); np.save(a.out+'_normal_every4px.npy',N[::4,::4].astype(np.float16))
json.dump(dict(chunks=len(need),bytes=nbytes[0],sec=round(time.time()-t0,1),shape=out.shape,spacing=[d_r,d_c]),open(a.out+'_render.json','w'))
os.remove(a.cache+'_sub_'+os.path.basename(a.out)+'.npy')
print('done',out.shape,round(time.time()-t0,1),'s')
