"""Distance of a traced tifxyz to a reference tifxyz (e.g. an official VC3D segment), on its overlap footprint.
Reports unsigned and SIGNED radial offset (traced minus reference, + = outward from umbilicus) so systematic convention offsets
(sheet centre vs recto face) are separated from random error. Reference upsampled x10 (official scale 0.05)."""
import sys,json,argparse,numpy as np,tifffile
from scipy.spatial import cKDTree
from scipy.ndimage import zoom
ap=argparse.ArgumentParser(); ap.add_argument('trace'); ap.add_argument('ref'); ap.add_argument('--um',type=float,default=8.64); ap.add_argument('--umb',required=True); ap.add_argument('--step',type=int,default=20)
a=ap.parse_args()
T=[tifffile.imread(f'{a.trace}/{c}.tif').astype(np.float64) for c in 'xyz']; m=T[0]>0; P=np.stack([t[m] for t in T],1)[::a.step]
X,Y,Z=[tifffile.imread(f'{a.ref}/{c}.tif').astype(np.float32) for c in 'xyz']; v=X>0
G=np.stack([X,Y,Z],-1); up=np.stack([zoom(G[...,i],10,order=1) for i in range(3)],-1); vu=zoom(v.astype(np.uint8),10,order=0)>0
Q=up[vu]; d,ix=cKDTree(Q).query(P); du=d*a.um; ov=du<500
U=json.load(open(a.umb))['control_points']; uz=np.array([p['z'] for p in U]); o=np.argsort(uz)
def rad(A): cx=np.interp(A[:,2],uz[o],np.array([p['x'] for p in U])[o]); cy=np.interp(A[:,2],uz[o],np.array([p['y'] for p in U])[o]); return np.hypot(A[:,0]-cx,A[:,1]-cy)
sr=(rad(P)-rad(Q[ix]))*a.um
r=dict(trace=a.trace,ref=a.ref,n=int(len(du)),overlap_frac=round(float(ov.mean()),3))
if ov.any():
    q=du[ov]; s=sr[ov]; r.update(median_um=round(float(np.median(q)),1),frac_lt_20um=round(float((q<20).mean()),3),frac_lt_40um=round(float((q<40).mean()),3),p90_um=round(float(np.percentile(q,90)),1),
      signed_radial_median_um=round(float(np.median(s)),1),signed_radial_p10_p90=[round(float(np.percentile(s,10)),1),round(float(np.percentile(s,90)),1)],
      frac_wrong_winding_gt60um=round(float((q>60).mean()),3))
print(json.dumps(r))
