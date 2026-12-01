"""Before/after map: valid cells, winding-jump cells and the clean no-interpolation component for two tifxyz surfaces (same evaluator rules)."""
import sys,json,numpy as np,tifffile,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import ndimage as ndi
umb,out=sys.argv[1],sys.argv[2]; S=[a.split('=',1) for a in sys.argv[3:]]
U=json.load(open(umb))['control_points']; uz=np.array([p['z'] for p in U]); o=np.argsort(uz)
fig,ax=plt.subplots(1,len(S),figsize=(8*len(S),7))
for a_,(n,d) in zip(np.atleast_1d(ax),S):
    X,Y,Z=[tifffile.imread(f'{d}/{c}.tif').astype(np.float64) for c in 'xyz']; v=X>0
    cx=np.interp(Z,uz[o],np.array([p['x'] for p in U])[o]); cy=np.interp(Z,uz[o],np.array([p['y'] for p in U])[o]); R=np.hypot(X-cx,Y-cy)
    j=np.zeros_like(v)
    for ax_ in (0,1):
        s0=[slice(None)]*2; s1=[slice(None)]*2; s0[ax_]=slice(None,-1); s1[ax_]=slice(1,None); s0,s1=tuple(s0),tuple(s1)
        jj=v[s0]&v[s1]&(np.abs(R[s0]-R[s1])>3); j[s0]|=jj; j[s1]|=jj
    it=np.zeros_like(v)
    try:
        it=np.load(f'{d}/interp_mask.npy').astype(bool); it=it if it.shape==v.shape else it.T
    except Exception: pass
    cl=v&~ndi.binary_dilation(j,iterations=1)&~it; lab,k=ndi.label(cl); sz=np.bincount(lab.ravel()); sz[0]=0; K=lab==sz.argmax()
    img=np.ones(v.shape+(3,)); img[v]=[0.75,0.75,0.75]; img[K]=[0.2,0.6,0.2]; img[it&v]=[0.2,0.4,1]; img[j]=[1,0,0]
    a_.imshow(img,aspect='auto'); a_.set_title(f'{n}\ngreen = clean no-interp component, grey = other valid, red = winding-jump cells, blue = interpolated',fontsize=9); a_.set_xlabel('theta (cells)'); a_.set_ylabel('z (cells)')
plt.tight_layout(); plt.savefig(out,dpi=70); print(out)
