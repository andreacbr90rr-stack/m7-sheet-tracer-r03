"""m7-sheet-tracer R03 — headless CPU sheet tracer (no VC3D, no GPU).
Starting point: the published m7 nnU-Net recto-surface prediction volume (binary, th 0.2) + published umbilicus.
1) Selective read: only the L1 (2x) block of the surface prediction covering the requested (theta,z,r) window (zarr region read over HTTPS).
2) Cylindrical resampling around the umbilicus: S(theta,z,r).
3) Per column (theta,z): sheet crossings = centres of runs of S>0 along r.
4) Seeded region growing on the (theta,z) grid choosing, for each new cell, the crossing nearest to the mean r of assigned neighbours,
   accepted only if |dr| <= tol (winding-jump guard). Height-field r=f(theta,z) => no folds/self-intersections by construction.
5) QA: area (true 3D area from grid cross products), largest 4-connected component, |dr| jump statistics, distance to adjacent sheets.
6) Export tifxyz-like grids x,y,z (L0 voxel units), one cell = 2 L0 voxels, + meta.json.
R03 additions (all optional flags; R03 default = --bridge 0 --relax 30 --neck 0):
  --relax N   local tangent-plane relaxation: per cell, least-squares plane r=a+b*dtheta+c*dz over assigned neighbours in a
              win x win window (centre excluded, >= minsup support); the cell takes the nearest REAL crossing within the guard,
              otherwise it is unassigned. No interpolated cell survives (bridged cells are reset).
  --neck e    winding separation: drop cells touching a jump edge (|dr| > guard, dilated 1 cell); e>0 also cuts necks < 2e cells.
  --split_runs L  split merged thick runs into two face crossings (experimental; mixed results).
  --naive 1   per-column baseline (no continuity).
  Compact crossing storage (CrossArr, padded float32, --kmax) replaces the list-of-lists cache (~6.7x less RAM)."""
import sys, json, time, argparse, heapq, numpy as np, zarr, fsspec, tifffile, os, resource
from scipy import ndimage as ndi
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
ap.add_argument('--relax',type=int,default=0,help='R03: iterations of local-plane (normal) relaxation + real-crossing fill')
ap.add_argument('--win',type=int,default=7,help='R03: plane-fit window (cells)')
ap.add_argument('--minsup',type=int,default=8,help='R03: min supporting neighbours in window to (re)assign a cell')
ap.add_argument('--neck',type=int,default=-1,help='R03: -1 off; >=0 remove jump cells and cut necks narrower than 2*neck cells')
ap.add_argument('--split_runs',type=float,default=0,help='R03: split runs longer than this many r-steps (0=off)')
ap.add_argument('--naive',type=int,default=0,help='baseline: per-column nearest crossing to seed radius, no continuity')
ap.add_argument('--kmax',type=int,default=64,help='max crossings stored per column')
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
nT,nZ,nR=len(th),len(zz),len(rr); rd_bytes=0; blkshape=None
class _Row:
    __slots__=('X','i')
    def __init__(s,X,i): s.X=X; s.i=i
    def __getitem__(s,j): return s.X.C[s.i,j,:s.X.n[s.i,j]].tolist()
class CrossArr:
    # R03 memory: crossings in one padded float32 array (nT,nZ,K) instead of Python lists (~8x less RAM)
    def __init__(s,nT,nZ,K): s.C=np.full((nT,nZ,K),np.nan,np.float32); s.n=np.zeros((nT,nZ),np.int16); s.K=K; s.over=0
    def __getitem__(s,i): return _Row(s,i)
    def add(s,i,j,v):
        k=s.n[i,j]
        if k<s.K: s.C[i,j,k]=v; s.n[i,j]=k+1
        else: s.over+=1
cross=CrossArr(nT,nZ,a.kmax)
SL=96
import pickle
cache=a.out+('/crossings_split%g.pkl'%a.split_runs if a.split_runs else '/crossings.pkl')
RUNL=[]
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
                if len(e1):
                    L_=e1[0]-q+1
                    if a.split_runs and L_>a.split_runs:
                        # R03 winding separation at crossing level: a run thicker than split_runs r-steps is two touching sheets merged
                        # by the prediction -> emit one crossing near each face (half a nominal thickness inside) instead of the centre.
                        t2=a.split_runs/4.0; cross.add(i,j,q+t2); cross.add(i,j,e1[0]-t2)
                    else: cross.add(i,j,(q+e1[0])/2)
                    if (i%16==0) and (j%16==0): RUNL.append(int(L_))
    print('slab',js,'/',nZ,'blk',blk.shape,round(time.time()-t0,1),'s',flush=True)
if not os.path.exists(cache): pickle.dump((cross,rd_bytes,blkshape),open(cache,'wb'))
nper=cross.n.astype(np.int32) if isinstance(cross,CrossArr) else np.array([[len(cross[i][j]) for j in range(nZ)] for i in range(nT)])
print('run length r-steps p10/50/90/99',np.percentile(RUNL,[10,50,90,99]) if RUNL else None)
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
if a.naive:  # BASELINE (no continuity): every column takes the crossing nearest to the seed radius
    seeds=[]; sizes_p=[0]; pid=0
    for i in range(nT):
        for j in range(nZ):
            c=cross[i][j]
            if c: R[i,j]=min(c,key=lambda v:abs(v-target)); PID[i,j]=0; sizes_p[0]+=1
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
# ---- R03 stage: local-normal (tangent-plane) relaxation over REAL crossings only (no interpolation) ----
# For every cell, fit a plane r = a + b*dtheta + c*dz to the currently assigned cells in a win x win window (centre excluded) -> local surface
# normal/continuity prediction; assign the nearest real crossing if within the guard, else unassign. Iterated; cells of the other windings
# (disagreeing with the local plane) are removed, holes are refilled with measured crossings that agree with the local plane.
relax_log=[]
if a.relax:
    t_r=time.time(); K=int(nper.max())
    if isinstance(cross,CrossArr): C=cross.C[:,:,:max(K,1)]
    else:
        C=np.full((nT,nZ,max(K,1)),np.nan,np.float32)
        for i in range(nT):
            for j in range(nZ):
                c=cross[i][j]
                if c: C[i,j,:len(c)]=c
    GAP[:]=0; R[np.isnan(R)]=np.nan
    w=a.win; h=w//2; oi,oj=np.mgrid[-h:h+1,-h:h+1].astype(np.float32)
    def box(A,kern): return ndi.correlate(A,kern,mode='constant',cval=0.0)
    kc=np.ones((w,w),np.float32); kc[h,h]=0
    K1,Ki,Kj,Kii,Kjj,Kij=kc,kc*oi,kc*oj,kc*oi*oi,kc*oj*oj,kc*oi*oj
    for it in range(a.relax):
        m=(~np.isnan(R)).astype(np.float32); Rz=np.nan_to_num(R).astype(np.float32)
        S0,Si,Sj,Sii,Sjj,Sij=[box(m,k_) for k_ in (K1,Ki,Kj,Kii,Kjj,Kij)]
        T0,Ti,Tj=[box(Rz,k_) for k_ in (K1,Ki,Kj)]
        M=np.stack([np.stack([S0,Si,Sj],-1),np.stack([Si,Sii,Sij],-1),np.stack([Sj,Sij,Sjj],-1)],-2)+np.eye(3,dtype=np.float32)*1e-3
        b=np.stack([T0,Ti,Tj],-1)[...,None]; ok=S0>=a.minsup
        coef=np.zeros((nT,nZ,3),np.float32); coef[ok]=np.linalg.solve(M[ok],b[ok])[...,0]
        ref=coef[...,0]
        d=np.abs(C-ref[...,None]); d[np.isnan(d)]=1e9; kidx=d.argmin(-1); dmin=np.take_along_axis(d,kidx[...,None],-1)[...,0]
        newR=np.where(ok&(dmin<=tol),np.take_along_axis(C,kidx[...,None],-1)[...,0],np.nan)
        changed=int(np.sum(~((np.isnan(newR)&np.isnan(R))|(newR==R)))); R=newR
        relax_log.append(dict(it=it,assigned=int((~np.isnan(R)).sum()),changed=changed)); print('relax',relax_log[-1],flush=True)
        if changed==0: break
    relax_log.append(dict(sec=round(time.time()-t_r,1)))
from scipy import ndimage as ndi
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
if a.neck>=0:
    # R03 winding separation: (1) drop every cell touching a winding-jump edge (|dr|>guard), dilated by 1 cell;
    # (2) cut narrow necks (< 2*neck cells wide) through which the growth leaks onto an adjacent winding: erode by neck, keep the
    # largest component, dilate back by neck (non-geodesic, so it cannot re-enter through a neck), intersect with the jump-free mask.
    Rk=np.where(keep,R,np.nan); jm=np.zeros_like(keep)
    for ax_ in (0,1):
        dd_=np.abs(np.diff(Rk,axis=ax_)); j_=np.nan_to_num(dd_,nan=0)>tol
        if ax_==0: jm[:-1]|=j_; jm[1:]|=j_
        else: jm[:,:-1]|=j_; jm[:,1:]|=j_
    free=keep&~ndi.binary_dilation(jm,iterations=1)
    if a.neck>0:
        er=ndi.binary_erosion(free,iterations=a.neck); l2,n2=ndi.label(er)
        if n2: sz2=np.bincount(l2.ravel()); sz2[0]=0; core=ndi.binary_dilation(l2==sz2.argmax(),iterations=a.neck); free=free&core
    l3,n3=ndi.label(free); sz3=np.bincount(l3.ravel()); sz3[0]=0; keep=l3==sz3.argmax()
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
  relax_log=relax_log,peak_rss_mb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,1),args=vars(a),sec=round(time.time()-t0,1),block_L1_shape_last_slab=list(blkshape),bytes_decompressed_read=int(rd_bytes))
for c,A in zip('xyz',[Xs,Ys,Zs]):
    G=np.where(asg,A,-1).astype(np.float32).T  # rows=z, cols=theta
    tifffile.imwrite(f'{a.out}/{c}.tif',G)
json.dump(dict(format='tifxyz',scale=[1/S,1/S],type='seg',uuid=os.path.basename(a.out),bbox=[[float(np.nanmin(np.where(asg,A,np.nan))) for A in (Xs,Ys,Zs)],[float(np.nanmax(np.where(asg,A,np.nan))) for A in (Xs,Ys,Zs)]],
   provenance='m7-sheet-tracer (m7 surface prediction + umbilicus, cylindrical region growing)',qa=qa),open(f'{a.out}/meta.json','w'),indent=1)
print(json.dumps(qa))
