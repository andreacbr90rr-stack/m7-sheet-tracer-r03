#!/bin/bash
# GENERALISATION on PHerc0191 and PHerc0268 (no public segments / umbilicus): automatic seed (pick_seed.py),
# local min-run-length frame (local_frame.py --mode search), then R03 vs R02 algorithm on the same crossings.
cd "$(dirname "$0")/.."; source scripts/common.sh
[ -f data/gen_seeds.json ] || { echo "data/gen_seeds.json missing (shipped with the package; regenerate with src/gen_seeds.py)"; exit 1; }
for V in PHerc0191 PHerc0268; do
 [ "${REPICK:-0}" = 1 ] && $PY src/pick_seed.py $V
 read PR ZM UM <<< $($PY -c "import json;d=json.load(open('data/gen_seeds.json'))['$V'];print(d['pred'],d['z_mid'],9.362 if '9.362' in d['vol'] else 8.64)")
 read X Y <<< $($PY -c "import json;c=json.load(open('data/pick_$V.json'))['candidates'][0];print(c['x'],c['y'])")
 Z0=$((ZM-1000)); Z1=$((ZM+1000))
 $PY src/local_frame.py $PR runs/${V}_frame.json --x $X --y $Y --z0 $Z0 --z1 $Z1 --mode search --half 800 --lev 1 > runs/gen_${V}.frame.json
 read R0 T0 <<< $($PY -c "import json;d=json.load(open('runs/gen_${V}.frame.json'));print(d['r0'],d['theta0'])")
 DTH=$($PY -c "import math;print(math.degrees(1500/$R0))")
 A="--pred $B$PR --umb runs/${V}_frame.json --um $UM --theta0 $T0 --dtheta $DTH --z0 $Z0 --z1 $Z1 --r0 $R0 --dr 250 --seed_r $R0 --tol 1.5 --extrap 1 --nseed 4"
 mkdir -p runs/gen_${V}_r03 runs/gen_${V}_r02alg
 $PY src/measure.py runs/gen_${V}_r03.measure.json -- $PY src/sheet_tracer.py --out runs/gen_${V}_r03 $A $R03 > runs/gen_${V}_r03.log 2>&1
 cp runs/gen_${V}_r03/crossings.pkl runs/gen_${V}_r02alg/
 $PY src/sheet_tracer.py --out runs/gen_${V}_r02alg $A $R02ALG > runs/gen_${V}_r02alg.log 2>&1
 for r in gen_${V}_r03 gen_${V}_r02alg; do echo $r; evals runs/$r runs/${V}_frame.json $UM; done
done
