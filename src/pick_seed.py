"""Automatic seed/frame selection for volumes without public segments or umbilicus: candidate points on rings of the papyrus disc
(mid-z, low-res CT), for each the min-run-length ray direction (local_frame.py 'search') at 3 z levels; score = mean run length
x (1 + angular spread of the normals across z in rad). Lowest score = locally layered, height-field-compatible region."""
import sys,os,json,subprocess,numpy as np
V=sys.argv[1]; d=json.load(open('data/gen_seeds.json'))[V]; ZM=d['z_mid']; Rd=d['disc_R_vox']
import zarr,fsspec
from skimage.filters import threshold_otsu
from scipy import ndimage as ndi
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'
g=zarr.open(fsspec.get_mapper(B+d['vol']),'r'); s=g['4'][ZM//16].astype(np.float32)
fg=ndi.binary_fill_holes(ndi.binary_closing(s>threshold_otsu(s[s>0]),iterations=3)); lab,k=ndi.label(fg); sz=np.bincount(lab.ravel()); sz[0]=0; m=lab==sz.argmax()
yy,xx=np.nonzero(m); cy,cx=yy.mean()*16,xx.mean()*16; res=[]
for fr in (0.35,0.55,0.75):
    for ang in range(0,360,45):
        x=cx+fr*Rd*np.cos(np.radians(ang)); y=cy+fr*Rd*np.sin(np.radians(ang))
        if not m[int(y//16),int(x//16)]: continue
        o=subprocess.run([sys.executable,os.path.join(os.path.dirname(os.path.abspath(__file__)),'local_frame.py'),d['pred'],'/tmp/ps.json','--x',str(x),'--y',str(y),'--z0',str(ZM-800),'--z1',str(ZM+800),'--dz','800','--mode','search','--half','600','--lev','1'],capture_output=True,text=True)
        if o.returncode: continue
        inf=json.load(open('/tmp/ps.json'))['info']; ml=np.mean([i['median_run_L2half'] for i in inf])
        t=np.array([np.arctan2(i['normal_xy'][1],i['normal_xy'][0]) for i in inf]); c=np.abs(np.mean(np.exp(2j*t))); spread=np.sqrt(max(0,-2*np.log(max(c,1e-6))))/2
        res.append(dict(x=float(x),y=float(y),ring=fr,angle=ang,mean_run=float(ml),normal_spread_rad=float(spread),score=float(ml*(1+spread))))
        print(res[-1],flush=True)
res.sort(key=lambda r:r['score']); json.dump(dict(volume=V,candidates=res),open(f'data/pick_{V}.json','w'),indent=1); print('BEST',res[0])
