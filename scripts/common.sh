# shared settings; source from the package root
set -e
PY=${PY:-python}
B=https://vesuvius-challenge-open-data.s3.amazonaws.com/
PRED=${B}PHerc0800/representations/predictions/surfaces/20250521135224-surface-20260413222639-surface-m7-L0-th0.2.zarr
VAL="--pred $PRED --umb data/umb/PHerc0800.json --theta0 150 --dtheta 40 --z0 11500 --z1 12500 --r0 1100 --dr 300 --seed_r 1046.8 --tol 1.5 --extrap 1"
MAIN="--pred $PRED --umb data/umb/PHerc0800.json --theta0 150 --dtheta 110 --z0 10800 --z1 13400 --r0 1300 --dr 250 --tol 1.5 --extrap 1 --nseed 5"
EXT="--pred $PRED --umb data/umb/PHerc0800.json --theta0 150 --dtheta 160 --z0 10400 --z1 13800 --r0 1300 --dr 250 --tol 1.5 --extrap 1 --nseed 6"
R03="--bridge 0 --relax 30 --neck 0"      # R03 default
R02ALG="--bridge 3 --relax 0 --neck -1"   # R02 algorithm inside the R03 code (same crossings)
mkdir -p runs
evals(){ d=$1; umb=${2:-data/umb/PHerc0800.json}; um=${3:-8.64}; I=""; [ -f $d/interp_mask.npy ] && I="--interp $d/interp_mask.npy"; $PY src/eval_surface.py $d --umb $umb --um $um $I > $d.eval.json; cat $d.eval.json; }
