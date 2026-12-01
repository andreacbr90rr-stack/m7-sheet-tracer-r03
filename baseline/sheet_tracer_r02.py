"""m7-sheet-tracer R02 BASELINE (unchanged algorithm, kept for comparison) — headless CPU sheet tracer (no VC3D).
Starting point: the published m7 nnU-Net recto-surface prediction volume (binary, th 0.2) + published umbilicus.
1) Selective read: only the L1 (2x) block of the surface prediction covering the requested (theta,z,r) window (zarr region read over HTTPS).
2) Cylindrical resampling around the umbilicus: S(theta,z,r).
3) Per column (theta,z): sheet crossings = centres of runs of S>0 along r.
4) Seeded region growing on the (theta,z) grid choosing, for each new cell, the crossing nearest to the mean r of assigned neighbours,
   accepted only if |dr| <= tol (winding-jump guard). Height-field r=f(theta,z) => no folds/self-intersections by construction.
5) QA: area (true 3D area from grid cross products), largest 4-connected component, |dr| jump statistics, distance to adjacent sheets.
6) Export tifxyz-like grids x,y,z (L0 voxel units), one cell = 2 L0 voxels, + meta.json."""
import sys, json, time, argparse, heapq, numpy as np, zarr, fsspec, tifffile, os
from scipy.ndimage import map_coordinates, label as cclabel
ap=argparse.ArgumentParser()
ap.add_argument('--pred',required=True); ap.add_argument('--umb',required=True); ap.add_argument('--out',required=True)
ap.add_argument('--theta0',type=float,required=True,help='deg'); ap.add_argument('--dtheta',type=float,required=True,help='deg span')
ap.add_argument('--z0',type=int,required=True); ap.add_argument('--z1',type=int,required=True,help='L0 z range')
ap.add_argument('--r0',type=float,required=True); ap.add_argument('--dr',type=float,default=400,help='L0 half range of radius')
ap.add_argument('--tol',type=float,default=1.5,help='max |dr| between neighbours, L1 voxels'); ap.add_argument('--seed_r',type=float,default=None)
ap.add_argument('--bridge',type=int,default=0,help='max consecutive gap cells bridged by extrapolation (marked interpolated)')
ap.add_argument('--extrap',type=int,default=0,help='1: reference = local linear extrapolation along growth direction')
ap.add_argument('--um',type=float,default=8.64)
ap.add_argument('--nseed',type=int,default=1,help='nseed x nseed grid of seeds; each grows its own patch; largest kept')
a=ap.parse_args(); t0=time.time(); os.makedirs(a.out,exist_ok=True)
U=json.load(open(a.umb))['control_points']; uz=np.array([p['z'] for p in U]); ux=np.array([p['x'] for p in U]); uy=np.array([p['y'] for p in U])
o=np.argsort(uz); uz,ux,uy=uz[o],ux[o],uy[o]
S=2  # L1
th=np.radians(np.arange(a.theta0-a.dtheta/2, a.theta0+a.dtheta/2, np.degrees(S/a.r0)))   # 1 L1 voxel arc step at r0
zz=np.arange(a.z0,a.z1,S); rr=np.arange(a.r0-a.dr,a.r0+a.dr,S/2)  # r step half L1 voxel
cx=np.interp(zz,uz,ux); cy=np.interp(zz,uz,uy)
# memory-safe: per z-slab selective reads; crossings extracted per column, nothing 3D kept
TH=np.cos(th)[:,None]; TS=np.sin(th)[:,None]
arr=zarr.open(fsspec.get_mapper(a.pred),'r')['1']
nT,nZ,nR=len(th),len(zz),len(rr); cross=[[[] for _ in range(nZ)] for _ in range(nT)]; rd_bytes=0; blkshape=None
SL=96
import pickle
cache=a.out+'/crossings.pkl'
if os.path.exists(cache): cross,rd_bytes,blkshape=pickle.load(open(cache,'rb')); rngz=[]
else: rngz=range(0,nZ,SL)
for js in rngz:
    je=min(nZ,js+SL); zsl=zz[js:je]
    rx=rr[[0,-1]]; xa=cx[js:je,None,None]+rx[None,None,:]*TH[None]; ya=cy[js:je,None,None]+rx[None,None,:]*TS[None]
    bx0,bx1=int(xa.min())-8,int(xa.max())+8; by0,by1=int(ya.min())-8,int(ya.max())+8; del xa,ya
    blk=arr[zsl[0]//S:zsl[-1]//S+1, by0//S:by1//S+1, bx0//S:bx1//S+1]; rd_bytes+=blk.nbytes; blkshape=blk.shape
    for jj,z in enumerate(zsl):
        j=js+jj
        xs=(cx[j]+rr[None,:]*TH-bx0)/S+(bx0/S-bx0//S); ys=(cy[j]+rr[None,:]*TS-by0)/S+(by0/S-by0//S)
        col=map_coordinates(blk,[np.full_like(xs,z//S-zsl[0]//S),ys,xs],order=0,mode='constant')>0  # (nT,nR)
        d=np.diff(col.astype(np.int8),axis=1)
        for i in range(nT):
            s0=np.where(d[i]==1)[0]+1; e0=np.where(d[i]==-1)[0]
            for q in s0:
                e1=e0[e0>=q]
                if len(e1): cross[i][j].append((q+e1[0])/2)
    print('slab',js,'/',nZ,'blk',blk.shape,round(time.time()-t0,1),'s',flush=True)
if not os.path.exists(cache): pickle.dump((cross,rd_bytes,blkshape),open(cache,'wb'))
nper=np.array([[len(cross[i][j]) for j in range(nZ)] for i in range(nT)])
print('mean crossings/column',round(float(nper.mean()),2),flush=True)
# seed
ci,cj=nT//2,nZ//2; target=(a.seed_r-a.r0+a.dr)/(S/2) if a.seed_r else nR/2
best=None
for di in range(-10,11):
    for dj in range(-10,11):
        c=cross[ci+di][cj+dj]
        if c:
            k=min(c,key=lambda v:abs(v-target))
            if best is None or abs(k-target)<abs(best[2]-target): best=(ci+di,cj+dj,k)
R=np.full((nT,nZ),np.nan); GAP=np.zeros((nT,nZ),np.int16); PID=np.full((nT,nZ),-1,np.int32)
tol=a.tol*2  # in half-voxel r-steps
def val(p,q): return 0<=p<nT and 0<=q<nZ and PID[p,q]==pid
def grow(si,sj,sk):
    R[si,sj]=sk; PID[si,sj]=pid; heap=[(0.0,si,sj)]; n=1
    while heap:
        _,i,j=heapq.heappop(heap)
        for di,dj in ((1,0),(-1,0),(0,1),(0,-1)):
            p,q=i+di,j+dj
            if not(0<=p<nT and 0<=q<nZ and PID[p,q]<0): continue
            nb=[R[p+u,q+w] for u,w in ((1,0),(-1,0),(0,1),(0,-1)) if val(p+u,q+w)]
            ref=float(np.mean(nb))
            if a.extrap and val(i-di,j-dj) and GAP[i,j]==0 and GAP[i-di,j-dj]==0:
                ref=0.5*ref+0.5*(2*R[i,j]-R[i-di,j-dj])
            c=cross[p][q]
            k=min(c,key=lambda v:abs(v-ref)) if c else None
            if k is not None and abs(k-ref)<=tol:
                R[p,q]=k; GAP[p,q]=0; PID[p,q]=pid; n+=1; heapq.heappush(heap,(abs(k-ref),p,q))
            elif a.bridge and GAP[i,j]<a.bridge and (k is None or abs(k-ref)>2*tol):
                R[p,q]=ref; GAP[p,q]=GAP[i,j]+1; PID[p,q]=pid; n+=1; heapq.heappush(heap,(tol+GAP[p,q],p,q))
    return n
pid=0; best_seed=(best[0],best[1],best[2]); sizes_p=[]
seeds=[best_seed] if a.seed_r else []
for gi in np.linspace(nT*0.1,nT*0.9,a.nseed).astype(int):
    for gj in np.linspace(nZ*0.1,nZ*0.9,a.nseed).astype(int):
        if cross[gi][gj]: seeds.append((gi,gj,min(cross[gi][gj],key=lambda v:abs(v-target))))
for si,sj,sk in seeds:
    if PID[si,sj]>=0: continue
    n=grow(si,sj,sk); sizes_p.append(n); pid+=1
mainp=int(np.argmax(sizes_p)); R[PID!=mainp]=np.nan; GAP[PID!=mainp]=0
print('patches',len(sizes_p),'largest',max(sizes_p),flush=True)
# drop dangling bridged cells (bridges that never reconnected to measured cells): iteratively remove gap cells with <2 assigned neighbours
for _ in range(a.bridge+1):
    asg0=~np.isnan(R); nbc=np.zeros_like(R)
    nbc[1:]+=asg0[:-1]; nbc[:-1]+=asg0[1:]; nbc[:,1:]+=asg0[:,:-1]; nbc[:,:-1]+=asg0[:,1:]
    R[(GAP>0)&(nbc<2)]=np.nan
# QA
asg=~np.isnan(R)
# seam-free contiguity: connected components over 4-neighbour edges with |dR|<=tol only (edges across a winding-jump are cut)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
idx=np.arange(nT*nZ).reshape(nT,nZ); ei=[];ej=[]
for sl0,sl1 in (((slice(None,-1),slice(None)),(slice(1,None),slice(None))),((slice(None),slice(None,-1)),(slice(None),slice(1,None)))):
    ok=asg[sl0]&asg[sl1]&(np.abs(np.nan_to_num(R[sl0])-np.nan_to_num(R[sl1]))<=tol)
    ei.append(idx[sl0][ok]); ej.append(idx[sl1][ok])
ei=np.concatenate(ei); ej=np.concatenate(ej)
G=coo_matrix((np.ones(len(ei)),(ei,ej)),shape=(nT*nZ,nT*nZ)); ncomp,lab=connected_components(G,directed=False)
lab=lab.reshape(nT,nZ); lab[~asg]=-1; sizes=np.bincount(lab[asg]); big=np.argmax(sizes); keep=lab==big
R[~keep]=np.nan; asg=keep
rad=a.r0-a.dr+R*(S/2)
Xs=cx[None,:]+rad*np.cos(th)[:,None]; Ys=cy[None,:]+rad*np.sin(th)[:,None]; Zs=np.broadcast_to(zz[None,:],rad.shape).astype(float)
P=np.stack([Xs,Ys,Zs],-1)  # (theta,z,3) L0 voxels
du=np.diff(P,axis=0)[:,:-1]; dv=np.diff(P,axis=1)[:-1]; cellA=np.linalg.norm(np.cross(du,dv),axis=-1)
okc=asg[:-1,:-1]&asg[1:,:-1]&asg[:-1,1:]&asg[1:,1:]
UM=a.um
area_mm2=float(np.nansum(cellA[okc]))*(UM/1000)**2
dth=np.abs(np.diff(R,axis=0)); dz=np.abs(np.diff(R,axis=1)); dall=np.concatenate([dth[~np.isnan(dth)],dz[~np.isnan(dz)]])*(S/2)*UM
# adjacent sheet spacing: nearest other crossing from the traced one
sp=[]
for i in range(0,nT,7):
    for j in range(0,nZ,7):
        if asg[i,j] and len(cross[i][j])>1:
            o2=[abs(v-R[i,j]) for v in cross[i][j] if abs(v-R[i,j])>0.1]; sp.append(min(o2)*(S/2)*UM)
seam=np.zeros_like(asg)
gt=np.abs(np.diff(R,axis=0))>tol; gz=np.abs(np.diff(R,axis=1))>tol
seam[:-1]|=np.nan_to_num(gt,nan=0).astype(bool); seam[1:]|=np.nan_to_num(gt,nan=0).astype(bool); seam[:,:-1]|=np.nan_to_num(gz,nan=0).astype(bool); seam[:,1:]|=np.nan_to_num(gz,nan=0).astype(bool)
np.save(f'{a.out}/seam_mask.npy',seam.T); np.save(f'{a.out}/interp_mask.npy',((GAP>0)&asg).T)
qa_seam=dict(seam_cells=int(seam.sum()),seam_frac=round(float(seam.sum()/max(asg.sum(),1)),4),edges_over_guard=int(np.nansum(gt)+np.nansum(gz)))
qa=dict(interpolated_cells=int(((GAP>0)&asg).sum()),interpolated_frac=round(float(((GAP>0)&asg).sum()/max(asg.sum(),1)),4),winding_jump_seams=qa_seam,grid=[int(nT),int(nZ)],cell_L0_vox=S,assigned_cells=int(asg.sum()),fill_frac=round(float(asg.mean()),3),area_mm2=round(area_mm2,1),area_cm2=round(area_mm2/100,2),
  contiguous='largest seam-free component kept (4-connected, every kept edge |dr|<=guard)',dr_neighbour_um_p50_p99_max=[round(float(np.percentile(dall,50)),1),round(float(np.percentile(dall,99)),1),round(float(dall.max()),1)],
  winding_jump_guard_um=round(a.tol*S*UM,1),adjacent_sheet_spacing_um_p10_p50=[round(float(np.percentile(sp,10)),1),round(float(np.percentile(sp,50)),1)] if sp else None,
  self_intersection='none possible: single-valued height field r=f(theta,z) in cylindrical frame', mean_crossings_per_column=round(float(nper.mean()),2),
  args=vars(a),sec=round(time.time()-t0,1),block_L1_shape_last_slab=list(blkshape),bytes_decompressed_read=int(rd_bytes))
for c,A in zip('xyz',[Xs,Ys,Zs]):
    G=np.where(asg,A,-1).astype(np.float32).T  # rows=z, cols=theta
    tifffile.imwrite(f'{a.out}/{c}.tif',G)
json.dump(dict(format='tifxyz',scale=[1/S,1/S],type='seg',uuid=os.path.basename(a.out),bbox=[[float(np.nanmin(np.where(asg,A,np.nan))) for A in (Xs,Ys,Zs)],[float(np.nanmax(np.where(asg,A,np.nan))) for A in (Xs,Ys,Zs)]],
   provenance='m7-sheet-tracer (m7 surface prediction + umbilicus, cylindrical region growing)',qa=qa),open(f'{a.out}/meta.json','w'),indent=1)
print(json.dumps(qa))
