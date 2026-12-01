"""Standalone, tracer-agnostic evaluation of a tifxyz surface (x.tif,y.tif,z.tif; invalid = -1).
Usage: eval_surface.py <dir> --um 8.64 --umb umb.json [--interp interp_mask.npy] [--guard_vox 3.0] [--eps 0.001]
       [--sweep 3,5,7,10]

v2 changes (vs R03 v1):
  * --eps (default 0.001 L0 vox): numerical tolerance on the guard. A step is a jump only if |dr| > guard_vox + eps.
    Without it, steps that sit exactly ON the guard (float32 rounding, e.g. 3.0005) are counted as jumps (threshold ties).
  * --sweep: clean areas at several guards (L0 vox). Jump counts depend on the guard, so always read the table, not one number.
  * adds step statistics (p50/p99/max |dr| in um) and a "ties" count (edges within (guard, guard+eps]).
Metrics:
  area_geom_cm2          true 3D area of all quads whose 4 corners are valid
  jump_edges / frac      4-neighbour edges whose RADIAL step about the umbilicus exceeds guard+eps
  clean_area_cm2         cells not touching a jump edge (dilated by 1 cell), largest 4-connected component
  clean_noint_cm2        same, also without interpolated cells (if a mask is given)
CAUTION: 'clean' means 'no step above the guard'. It does NOT mean 'correct winding / correct sheet':
a surface can drift to the neighbouring winding through many sub-guard steps. Use compare_ref.py (frac_wrong_winding_gt60um)
and an independent sheet-identity check for that."""
import sys,json,argparse,numpy as np,tifffile
from scipy import ndimage as ndi
ap=argparse.ArgumentParser(); ap.add_argument('d'); ap.add_argument('--um',type=float,default=8.64); ap.add_argument('--interp',default=None)
ap.add_argument('--guard_vox',type=float,default=3.0); ap.add_argument('--eps',type=float,default=0.001); ap.add_argument('--umb',required=True)
ap.add_argument('--sweep',default='3,5,7,10')
a=ap.parse_args()
X,Y,Z=[tifffile.imread(f'{a.d}/{c}.tif').astype(np.float64) for c in 'xyz']; v=(X>0)&(Y>0)&(Z>0)
U=json.load(open(a.umb))['control_points']; uz=np.array([p['z'] for p in U]); o=np.argsort(uz)
cx=np.interp(Z,uz[o],np.array([p['x'] for p in U])[o]); cy=np.interp(Z,uz[o],np.array([p['y'] for p in U])[o]); R=np.hypot(X-cx,Y-cy)
P=np.stack([X,Y,Z],-1); du=np.diff(P,axis=1)[:-1]; dv=np.diff(P,axis=0)[:,:-1]; A=np.linalg.norm(np.cross(du,dv),axis=-1)*(a.um/1000)**2/100
def qarea(m): mm=m[:-1,:-1]&m[1:,:-1]&m[:-1,1:]&m[1:,1:]; return float(A[mm].sum())
def largest(m):
    lab,n=ndi.label(m)
    if n==0: return m&False
    sz=np.bincount(lab.ravel()); sz[0]=0; return lab==sz.argmax()
steps=[]; pairs=[]
for ax in (0,1):
    s0=[slice(None)]*2; s1=[slice(None)]*2; s0[ax]=slice(None,-1); s1[ax]=slice(1,None); s0,s1=tuple(s0),tuple(s1)
    both=v[s0]&v[s1]; pairs.append((s0,s1,both)); steps.append(np.abs(R[s0]-R[s1])[both])
st=np.concatenate(steps); nedge=len(st)
def jumpmask(g):
    jm=np.zeros_like(v)
    for s0,s1,both in pairs:
        j=both&(np.abs(R[s0]-R[s1])>g); jm[s0]|=j; jm[s1]|=j
    return jm
interp=np.load(a.interp).astype(bool) if a.interp else np.zeros_like(v)
if interp.shape!=v.shape: interp=interp.T
def clean(g):
    cl=v&~ndi.binary_dilation(jumpmask(g),iterations=1); return largest(cl),largest(cl&~interp)
g=a.guard_vox+a.eps; K,K2=clean(g)
sweep={}
for s in [float(x) for x in a.sweep.split(',') if x]:
    k1,k2=clean(s+a.eps); sweep[f'{s*a.um*0.5*2:.1f}um']=dict(guard_vox=s,jump_edge_frac=round(float((st>s+a.eps).mean()),5),clean_area_cm2=round(qarea(k1),3),clean_noint_cm2=round(qarea(k2),3))
r=dict(dir=a.d,valid_cells=int(v.sum()),interp_cells=int((interp&v).sum()),area_geom_cm2=round(qarea(v),3),
  guard_vox=a.guard_vox,eps=a.eps,jump_edges=int((st>g).sum()),jump_edge_frac=round(float((st>g).mean()),5),
  tie_edges_in_guard_eps=int(((st>a.guard_vox)&(st<=g)).sum()),
  step_um_p50_p99_max=[round(float(np.percentile(st,50))*a.um,2),round(float(np.percentile(st,99))*a.um,2),round(float(st.max())*a.um,2)],
  clean_area_cm2=round(qarea(K),3),clean_noint_cm2=round(qarea(K2),3),sweep=sweep)
print(json.dumps(r))
