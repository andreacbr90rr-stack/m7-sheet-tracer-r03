#!/bin/bash
# VALIDATION window (overlaps the public auto-grown segment). ~1-2 min, ~120 MB decompressed reads, <2 GB RAM.
cd "$(dirname "$0")/.."; source scripts/common.sh
mkdir -p runs/val_r02 runs/val_r03 runs/val_r03_precise runs/val_naive
$PY src/measure.py runs/val_r02.measure.json -- $PY baseline/sheet_tracer_r02.py --out runs/val_r02 $VAL --bridge 3 > runs/val_r02.log 2>&1
$PY src/measure.py runs/val_r03.measure.json -- $PY src/sheet_tracer.py --out runs/val_r03 $VAL $R03 > runs/val_r03.log 2>&1
cp runs/val_r03/crossings.pkl runs/val_r03_precise/ ; cp runs/val_r03/crossings.pkl runs/val_naive/
$PY src/sheet_tracer.py --out runs/val_r03_precise $VAL --bridge 0 --relax 30 --neck 6 > runs/val_r03_precise.log 2>&1
$PY src/sheet_tracer.py --out runs/val_naive $VAL --bridge 0 --extrap 0 --relax 0 --neck -1 --naive 1 > runs/val_naive.log 2>&1
for r in val_r02 val_r03 val_r03_precise val_naive; do echo $r; evals runs/$r; $PY src/compare_ref.py runs/$r data/ref/PHerc0800_20251028222030 --umb data/umb/PHerc0800.json > runs/$r.vsref.json; cat runs/$r.vsref.json; echo; done
