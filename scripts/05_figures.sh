#!/bin/bash
# Figures: CT cross-section with surface curves, before/after jump maps, fibre renders (render downloads ~3 GB of CT chunks for EXT).
cd "$(dirname "$0")/.."; source scripts/common.sh; mkdir -p figs_reproduced
VOL=PHerc0800/volumes/20250521135224-8.640um-1.2m-116keV-masked.zarr/
$PY src/fig_crosssection.py $VOL 12000 figs_reproduced/XSEC_val_z12000.png official_20251028222030=data/ref/PHerc0800_20251028222030 R02=runs/val_r02 R03=runs/val_r03
$PY src/fig_beforeafter.py data/umb/PHerc0800.json figs_reproduced/BEFORE_AFTER_main_window.png R02=runs/main_r02 R03=runs/main_r03
$PY src/fig_beforeafter.py data/umb/PHerc0800.json figs_reproduced/BEFORE_AFTER_ext_window.png R02alg=runs/ext_r02alg R03=runs/ext_r03
if [ "${RENDER:-0}" = 1 ]; then
 $PY src/fill_for_render.py runs/ext_r03 runs/ext_r03_render 1000
 $PY src/render_tifxyz.py runs/ext_r03_render $VOL runs/ext_r03_render.zarr --r0 250 --c0 250 --n 1000 --L 15 --cache chunkcache
 $PY src/fiber_figs.py figs_reproduced R03_ext=runs/ext_r03_render.zarr:runs/ext_r03_render/filled_mask.npy:250,1250,250,1250
fi
