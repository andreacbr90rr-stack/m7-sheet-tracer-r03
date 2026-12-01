#!/bin/bash
# MAIN window (PHerc0800 z 10800-13400, theta 150+-55 deg). R02 baseline needs ~11 GB RAM; R03 ~1.7 GB. ~3 min each.
cd "$(dirname "$0")/.."; source scripts/common.sh
mkdir -p runs/main_r02 runs/main_r03
$PY src/measure.py runs/main_r02.measure.json -- $PY baseline/sheet_tracer_r02.py --out runs/main_r02 $MAIN --bridge 3 > runs/main_r02.log 2>&1
$PY src/measure.py runs/main_r03.measure.json -- $PY src/sheet_tracer.py --out runs/main_r03 $MAIN $R03 > runs/main_r03.log 2>&1
for r in main_r02 main_r03; do echo $r; evals runs/$r; done
