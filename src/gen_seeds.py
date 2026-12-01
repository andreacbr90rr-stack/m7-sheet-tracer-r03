"""Volume facts for generalisation targets (mid-z, papyrus disc radius) from a low-res CT level; writes data/gen_seeds.json.
usage: gen_seeds.py VOL=volume_prefix=prediction_prefix [...]"""
import sys,json,numpy as np,zarr,fsspec
from skimage.filters import threshold_otsu
from scipy import ndimage as ndi
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'; out={}
for arg in sys.argv[1:]:
    n,v,p=arg.split('=')
    g=zarr.open(fsspec.get_mapper(B+v),'r'); Z=g['0'].shape[0]; zm=Z//2; s=g['4'][zm//16].astype(np.float32)
    fg=ndi.binary_fill_holes(ndi.binary_closing(s>threshold_otsu(s[s>0]),iterations=3)); lab,k=ndi.label(fg); sz=np.bincount(lab.ravel()); sz[0]=0; m=lab==sz.argmax()
    out[n]=dict(z_mid=int(zm),shape=list(g['0'].shape),disc_R_vox=float(np.sqrt(m.sum()/np.pi)*16),pred=p,vol=v)
json.dump(out,open('data/gen_seeds.json','w'),indent=1); print(json.dumps(out,indent=1))
