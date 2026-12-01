# Reproduce

Run everything from the package root after following INSTALL.md. Every input is public and read anonymously from
`https://vesuvius-challenge-open-data.s3.amazonaws.com/`. Set `PY=/path/to/python` if `python` is not your venv
interpreter.

```bash
scripts/00_get_inputs.sh      # umbilicus JSON + reference segment PHerc0800/20251028222030 (tifxyz)
scripts/01_val.sh             # VAL window: R02 baseline, R03 default, R03 precise, naive baseline + distance to reference (~2 min)
scripts/02_main.sh            # MAIN window: R02 baseline (needs ~11 GB RAM) and R03 (~6 min total)
scripts/03_ext.sh             # EXT window: R03, plus the R02 algorithm on the same crossings (~7 min)
scripts/04_generalisation.sh  # PHerc0191 / PHerc0268: local frame + R03 vs R02 algorithm (~3 min)
python src/make_benchmark.py  # -> runs/BENCHMARK_reproduced.json (same evaluator as BENCHMARK.json)
scripts/05_figures.sh         # figures -> figs_reproduced/ ; RENDER=1 also renders the EXT surface (~3.3 GB of CT chunks) and the fibre figures
```

Outputs go to `runs/<name>/` (tifxyz plus masks), `runs/<name>.eval.json`, `runs/<name>.vsref.json` and
`runs/<name>.measure.json`. Compare them with the shipped `results/` and `BENCHMARK.json`.

## Exact public inputs
| role | object |
|---|---|
| surface prediction PHerc0800 | `PHerc0800/representations/predictions/surfaces/20250521135224-surface-20260413222639-surface-m7-L0-th0.2.zarr` (level 1) |
| umbilicus PHerc0800 | `PHerc0800/representations/umbilicus/20250521135224-umbilicus-20260924033751.json` |
| reference segment | `PHerc0800/segments/20251028222030-auto_grown_20251028222030940/mesh/20251028222030-on-20250521135224-8.64um.tifxyz/` |
| CT (figures / render only) | `PHerc0800/volumes/20250521135224-8.640um-1.2m-116keV-masked.zarr/` |
| PHerc0191 prediction / CT | `PHerc0191/representations/predictions/surfaces/20250821151635-surface-20260413222639-surface-m7-L0-th0.2.zarr`, `PHerc0191/volumes/20250821151635-9.362um-1.2m-113keV-masked.zarr/` |
| PHerc0268 prediction / CT | `PHerc0268/representations/predictions/surfaces/20251110183117-surface-20260413222639-surface-m7-L0-th0.2.zarr`, `PHerc0268/volumes/20251110183117-8.640um-1.2m-116keV-masked.zarr/` |

## Windows and settings
| name | tracer arguments |
|---|---|
| VAL | `--theta0 150 --dtheta 40 --z0 11500 --z1 12500 --r0 1100 --dr 300 --seed_r 1046.8 --tol 1.5 --extrap 1` |
| MAIN | `--theta0 150 --dtheta 110 --z0 10800 --z1 13400 --r0 1300 --dr 250 --tol 1.5 --extrap 1 --nseed 5` |
| EXT | `--theta0 150 --dtheta 160 --z0 10400 --z1 13800 --r0 1300 --dr 250 --tol 1.5 --extrap 1 --nseed 6` |
| R03 default | `--bridge 0 --relax 30 --neck 0` (precise mode: `--neck 6`) |
| R02 baseline | `baseline/sheet_tracer_r02.py ... --bridge 3` (inside the R03 code: `--bridge 3 --relax 0 --neck -1`) |

The generalisation seeds come from `src/pick_seed.py`, with the chosen candidates shipped in `data/pick_*.json`
(`REPICK=1 scripts/04_generalisation.sh` recomputes them). The frame comes from `src/local_frame.py --mode search`, a ray
direction that minimises the mean run length of the prediction, used with a far virtual centre so the frame is nearly
planar.

## Verified reproduction (clean room)
The package was copied to an empty directory, and the inputs were downloaded fresh from the public bucket. Then
`scripts/00_get_inputs.sh`, `01_val.sh`, `02_main.sh`, `04_generalisation.sh`, `03_ext.sh`, `src/make_benchmark.py` and
`05_figures.sh` (without RENDER) were run. **All 12 runs** (VAL, MAIN, EXT, PHerc0191, PHerc0268; R02 and R03) reproduced
the shipped metrics **exactly**. The record is in `CLEANROOM_REPRO.json` and `results/BENCHMARK_cleanroom_reproduced.json`.
Measured clean-room cost:
- MAIN: R02 166.5 s / 11.16 GB, R03 158.1 s / 1.65 GB;
- EXT, R03: 292.7 s / 3.03 GB.

VAL excerpt:

| run | clean no-interp cm² | jumps | median µm |
|---|---|---|---|
| R02 | 0.566 | 0.01275 | 20.7 |
| R03 default | 0.580 | 0.00157 | 19.8 |
| R03 precise | 0.442 | 0.00143 | 16.1 |
| naive | 0.101 | 0.02809 | 462.7 |

The tracer is deterministic: no random numbers, and a fixed seed grid.

## Evaluator definition (`src/eval_surface.py`)
- **Winding jump:** a 4-neighbour edge whose radial step about the umbilicus (or the local frame centre) is larger than
  3 L0 voxels (25.9 µm at 8.64 µm per voxel). It is computed from coordinates only.
- **clean_area_cm2:** remove the cells touching a jump edge (dilated by 1 cell), keep the largest 4-connected component,
  and measure its true 3D area.
- **clean_noint_cm2 (headline):** the same, after also removing interpolated cells.

`src/compare_ref.py` builds the reference ×10-upsampled point cloud and reports the KD-tree nearest distance on the
overlap footprint (< 500 µm), the signed radial offset, and the fraction of cells more than 60 µm off.

## v2 evaluator
`src/eval_surface.py` now has `--eps` (default 0.001 L0 vox) and `--sweep` (guards 3,5,7,10 L0 vox). Outputs: `results/*.eval_v2.json`.
Re-run: `python3 src/eval_surface.py results/val_r03 --um 8.64 --umb data/umb/PHerc0800.json --interp results/val_r03/interp_mask.npy`.
Read ERRATA_v2.md before quoting any number.
