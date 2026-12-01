#!/bin/bash
# EXTENDED window (theta 150+-80 deg, z 10400-13800): R03 vs the R02 algorithm on the SAME cached crossings. ~6 min, ~3 GB RAM.
cd "$(dirname "$0")/.."; source scripts/common.sh
mkdir -p runs/ext_r03 runs/ext_r02alg
$PY src/measure.py runs/ext_r03.measure.json -- $PY src/sheet_tracer.py --out runs/ext_r03 $EXT $R03 > runs/ext_r03.log 2>&1
cp runs/ext_r03/crossings.pkl runs/ext_r02alg/
$PY src/sheet_tracer.py --out runs/ext_r02alg $EXT $R02ALG > runs/ext_r02alg.log 2>&1
for r in ext_r03 ext_r02alg; do echo $r; evals runs/$r; done
