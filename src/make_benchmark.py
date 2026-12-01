"""Aggregate the tracer runs produced by scripts/*.sh into runs/BENCHMARK_reproduced.json, using ONE evaluator
(src/eval_surface.py) and ONE reference comparison (src/compare_ref.py, public auto-grown segment PHerc0800/20251028222030).
Runs that do not exist are skipped. Run from the package root."""
import json,os,sys,subprocess
PY=sys.executable
def run(cmd):
    r=subprocess.run(cmd,capture_output=True,text=True)
    return json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode==0 and r.stdout.strip() else {'error':r.stderr[-300:]}
U0='data/umb/PHerc0800.json'; REF='data/ref/PHerc0800_20251028222030'
rows=[]
def add(group,name,d,umb=U0,um=8.64,ref=None,note=''):
    if not os.path.exists(f'{d}/x.tif'): return
    cmd=[PY,'src/eval_surface.py',d,'--umb',umb,'--um',str(um)]
    if os.path.exists(f'{d}/interp_mask.npy'): cmd+=['--interp',f'{d}/interp_mask.npy']
    e=run(cmd); q=json.load(open(f'{d}/meta.json'))['qa']
    r=dict(group=group,name=name,dir=d,note=note,eval=e,tracer_sec=q.get('sec'),peak_rss_mb=q.get('peak_rss_mb'),bytes_decompressed_read=q.get('bytes_decompressed_read'),args=q.get('args'))
    m=d+'.measure.json'
    if os.path.exists(m): r['measured']=json.load(open(m))
    t=(r.get('measured') or {}).get('wall_s') or q.get('sec')
    if t and 'clean_noint_cm2' in e: r['clean_noint_cm2_per_min']=round(e['clean_noint_cm2']/(t/60),3)
    if ref and os.path.exists(f'{ref}/x.tif'): r['vs_reference']=run([PY,'src/compare_ref.py',d,ref,'--umb',U0])
    rows.append(r); print(group,name,e.get('area_geom_cm2'),e.get('clean_noint_cm2'),e.get('jump_edge_frac'),(r.get('vs_reference') or {}).get('median_um'),flush=True)
add('VAL','naive_per_column','runs/val_naive',ref=REF)
add('VAL','R02_baseline','runs/val_r02',ref=REF)
add('VAL','R03_default','runs/val_r03',ref=REF)
add('VAL','R03_precise_neck6','runs/val_r03_precise',ref=REF)
add('MAIN','R02_baseline','runs/main_r02')
add('MAIN','R03_default','runs/main_r03')
add('EXT','R02_algorithm_same_crossings','runs/ext_r02alg')
add('EXT','R03_default','runs/ext_r03')
for V,um in (('PHerc0191',9.362),('PHerc0268',8.64)):
    for tag in ('r03','r02alg'):
        d=f'runs/gen_{V}_{tag}'
        if os.path.exists(f'{d}/meta.json'): add('GEN_'+V,tag,d,umb=json.load(open(f'{d}/meta.json'))['qa']['args']['umb'],um=um)
os.makedirs('runs',exist_ok=True)
json.dump(dict(evaluator='src/eval_surface.py',reference=REF+' (public auto-grown segment, NOT human ground truth)',rows=rows),open('runs/BENCHMARK_reproduced.json','w'),indent=1)
