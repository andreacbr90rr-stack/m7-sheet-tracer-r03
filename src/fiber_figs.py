"""Fibre visibility on rendered surface volumes (output of render_tifxyz.py): images + label-free depth profiles.
usage: fiber_figs.py <out_dir> NAME=ZARR:FILLED_MASK:r0,r1,c0,c1 [NAME2=...]
  ZARR         rendered volume [2L+1,H,W] (layer L = traced surface; L=15)
  FILLED_MASK  filled_mask.npy written by fill_for_render.py (cells NOT measured by the tracer; excluded from metrics, shown red)
  r0,r1,c0,c1  the grid window that was rendered (same as render_tifxyz --r0/--c0/--n)
Metrics per layer offset along the normal (measured pixels only):
  coherence_by_layer       structure-tensor coherence (sigma 2 px, window 9 px)  -> NEGATIVE result: does not peak on the surface
  mean_intensity_by_layer  mean CT intensity; on_sheet_contrast = I[surface] - min_k I[k]; intensity_peak_offset = argmax_k I[k] - L
Writes <out_dir>/FIBERS_<NAME>.png, FIBERS_<NAME>_zoom_native.tif and <out_dir>/FIBER_METRICS.json."""
import sys,os,json,numpy as np,zarr,tifffile,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from skimage.feature import structure_tensor
from scipy import ndimage as ndi
def coh(img,m):
    a,b,c=structure_tensor(img.astype(np.float32),sigma=2,order='rc'); a,b,c=[ndi.uniform_filter(x,9) for x in (a,b,c)]
    tr=a+c; d=np.sqrt((a-c)**2+4*b**2); return float((d/(tr+1e-6))[m].mean())
out=sys.argv[1]; os.makedirs(out,exist_ok=True); R={}
for spec in sys.argv[2:]:
    name,rest=spec.split('=',1); zp,fm_path,win=rest.rsplit(':',2); win=[int(v) for v in win.split(',')]
    z=zarr.open(zp,'r')['0'][:]; L=z.shape[0]//2
    fm=np.load(fm_path)[win[0]:win[1],win[2]:win[3]]; fm=np.kron(fm,np.ones((2,2),bool))[:z.shape[1],:z.shape[2]]
    m=~ndi.binary_dilation(fm,iterations=6); m[:32]=m[-32:]=False; m[:,:32]=m[:,-32:]=False
    prof=[coh(z[k],m) for k in range(z.shape[0])]; I=[float(z[k][m].mean()) for k in range(z.shape[0])]
    R[name]=dict(coherence_by_layer=[round(p,4) for p in prof],peak_layer=int(np.argmax(prof)),surface_layer=L,coh_surface=round(prof[L],4),
        coh_off_surface_mean_layers_0_2_28_30=round(float(np.mean([prof[i] for i in (0,1,2,2*L-2,2*L-1,2*L)])),4),measured_px=int(m.sum()),
        mean_intensity_by_layer=[round(v,2) for v in I],on_sheet_contrast=round(I[L]-min(I),2),intensity_peak_offset=int(np.argmax(I))-L)
    surf=z[L-2:L+3].mean(0); show=np.dstack([surf/255]*3); show[fm]=[0.6,0,0]
    fig,ax=plt.subplots(1,3,figsize=(21,7)); ax[0].imshow(show); ax[0].set_title(f'{name}: CT on traced surface (layers -2..+2), red = not measured',fontsize=10)
    c0=surf[700:1100,700:1100]; ax[1].imshow(c0,cmap='gray'); ax[1].set_title('zoom 400x400 px (~3.5 mm): papyrus fibres',fontsize=10)
    ax[2].plot(range(-L,L+1),prof,'o-'); ax[2].axvline(0,color='k',ls='--'); ax[2].set_xlabel('layer offset along normal (voxels)'); ax[2].set_ylabel('mean structure-tensor coherence'); ax[2].set_title('fibre-texture coherence vs depth',fontsize=10)
    for a in ax[:2]: a.axis('off')
    plt.tight_layout(); plt.savefig(f'{out}/FIBERS_{name}.png',dpi=80); plt.close()
    tifffile.imwrite(f'{out}/FIBERS_{name}_zoom_native.tif',c0.astype(np.uint8))
R['note']='coherence alone does not discriminate on-sheet vs off-sheet (neighbouring sheets are papyrus too); depth profiles are periodic with the sheet spacing'
json.dump(R,open(f'{out}/FIBER_METRICS.json','w'),indent=1)
print(json.dumps({k:{kk:v[kk] for kk in ('peak_layer','coh_surface','on_sheet_contrast','intensity_peak_offset')} for k,v in R.items() if k!='note'}))
