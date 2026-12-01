"""Download the small public inputs used by the benchmark (anonymous HTTPS, Vesuvius Challenge open data, CC-BY-NC 4.0):
published umbilicus JSON(s) and the reference tifxyz of one public auto-grown segment. Large volumes are NEVER downloaded:
the tracer and renderer read only the zarr chunks they need."""
import os,json,requests
B='https://vesuvius-challenge-open-data.s3.amazonaws.com/'
FILES={'data/umb/PHerc0800.json':'PHerc0800/representations/umbilicus/20250521135224-umbilicus-20260924033751.json'}
SEG='PHerc0800/segments/20251028222030-auto_grown_20251028222030940/mesh/20251028222030-on-20250521135224-8.64um.tifxyz/'
for c in ('x.tif','y.tif','z.tif','meta.json'): FILES[f'data/ref/PHerc0800_20251028222030/{c}']=SEG+c
for dst,src in FILES.items():
    os.makedirs(os.path.dirname(dst),exist_ok=True)
    if os.path.exists(dst): continue
    r=requests.get(B+src,timeout=120); r.raise_for_status(); open(dst,'wb').write(r.content); print(dst,len(r.content))
