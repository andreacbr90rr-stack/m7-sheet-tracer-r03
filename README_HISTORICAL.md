# m7-sheet-tracer (R03)

A small, CPU-only, headless sheet tracer for Herculaneum scroll CT. It turns the **public m7 surface predictions** of the
Vesuvius Challenge into **interpolation-free tifxyz surfaces** with **no radial neighbour step above 25.9 µm** by construction. It comes with a
tie-safe **evaluator** (support tool). **See ERRATA_v2.md first: it corrects several v1 headline numbers and wording.**

Status (v2, errata applied): prepared for a possible Vesuvius Challenge Progress Prize entry. Public scientific review version. No prize submission is implied by this release. The proposed MIT code licence awaits a separate explicit grant.

## What it does
1. Reads only the needed chunks of the public m7 surface-prediction zarr over HTTPS (level 1, anonymous).
2. Resamples them in a cylindrical frame around the published umbilicus, so each (theta, z) column gives a set of sheet
   crossings along r.
3. Grows a single-valued height field r = f(theta, z) from several seeds with a winding-jump guard (|dr| <= 25.9 um).
   A height field cannot represent radial fold-backs; this is not a proof of global sheet identity or absence of all 3-D self-intersections.
4. **R03:** local tangent-plane relaxation. A least-squares plane is fitted over neighbouring cells, and each cell takes the
   nearest *real* crossing that agrees with it. Interpolated or bridged cells are discarded.
5. **R03:** optional winding separation (`--neck`): it removes jump cells and cuts narrow leaks onto adjacent windings.
6. Exports tifxyz (`x.tif`, `y.tif`, `z.tif`, `meta.json`; rows = z, cols = theta, 2 L0 voxels per cell, scale 0.5) plus
   `interp_mask.npy` and `seam_mask.npy`.

## Historical v1 results (superseded for threshold-dependent metrics; see ERRATA_v2.md)
One evaluator for all tracers: `src/eval_surface.py`. The reference is the public **auto-grown** segment
PHerc0800/20251028222030, which is **not human ground truth**.

| window | metric | R02 baseline | **R03 default** | R03 precise (`--neck 6`) |
|---|---|---|---|---|
| VAL (overlaps reference) | clean, contiguous, no-interp area | 0.566 cm² | **0.580 cm²** | 0.442 cm² |
| | winding-jump edge fraction | 1.28 % | **0.16 %** | 0.14 % |
| | interpolated cells | 2,736 | **0** | 0 |
| | median distance to reference | 20.7 µm | **19.8 µm** | 16.1 µm |
| | cells > 60 µm off (wrong winding proxy) | 23.7 % | **22.4 %** | 12.7 % |
| | wall time / peak RAM | 24.6 s / 1.57 GB | **20.5 s / 0.35 GB** | 21 s / 0.35 GB |
| MAIN (z 10800–13400, 110°) | clean no-interp area | 3.352 cm² | **3.458 cm²** | — |
| | winding-jump edge fraction | 1.89 % | **0.37 %** | — |
| | interpolated cells | 34,399 | **0** | — |
| | wall time / peak RAM | 182 s / 11.2 GB | **159 s / 1.66 GB** | — |
| EXT (z 10400–13800, 160°) | clean no-interp area | 5.113 cm² | **5.160 cm²** | — |
| | winding-jump edge fraction | 2.53 % | **0.46 %** | — |
| PHerc0191 (no umbilicus) | clean no-interp area / jumps | 0.474 cm² / 7.8 % | 0.450 cm² / **0.34 %** | — |
| PHerc0268 (no umbilicus) | clean no-interp area / jumps | 0.228 cm² / 7.4 % | 0.197 cm² / **0.28 %** | — |

Read honestly, R03 is mostly a **cleaning and robustness** improvement (v1 numbers below are superseded by ERRATA_v2.md):
- R03 has no radial step > 25.9 µm and no interpolated cell by construction (remaining v1 'jumps' were threshold ties);
- the output contains no interpolation;
- RAM drops about 6.7×;
- reference error improves slightly.

The clean area hardly changes in a fixed window. It exceeds 4 cm² only in the larger EXT window, and the R02 algorithm
reaches that there too. Generalisation to other scrolls without an umbilicus is weak (< 0.51 cm²). All negative results
are listed in `RESULT.json` and in `PROGRESS_PRIZE_SUBMISSION.md`.

## Package layout
| path | content |
|---|---|
| `src/sheet_tracer.py` | R03 tracer |
| `baseline/sheet_tracer_r02.py` | the R02 tracer, unchanged, kept for comparison |
| `src/eval_surface.py` | tracer-agnostic evaluator |
| `src/compare_ref.py` | distance to a reference tifxyz |
| `src/local_frame.py`, `src/pick_seed.py`, `src/gen_seeds.py` | frame and seed selection for volumes without an umbilicus |
| `src/render_tifxyz.py`, `src/fill_for_render.py`, `src/fiber_figs.py`, `src/fig_crosssection.py`, `src/fig_beforeafter.py` | rendering and figures |
| `src/estimate_umbilicus*.py` | umbilicus estimators (negative result, kept for transparency) |
| `src/measure.py` | wall-time and peak-RSS wrapper |
| `src/make_benchmark.py` | aggregates re-run results |
| `scripts/00…05_*.sh` | one-command reproduction (see REPRODUCE.md) |
| `results/` | the traced surfaces (tifxyz) and per-run eval / measure / reference-distance JSON behind every number |
| `figs/` | CT cross-section with surface curves, before/after jump maps, fibre renders |
| `BENCHMARK.json` | all 42 executed runs, ablations included |
| `RESULT.json` | summary, targets, negative results, items not executed |
| `CLEANROOM_REPRO.json` | clean-room re-run of all 12 headline runs (all identical) |
| `MANIFEST.sha256` | sha256 of every file in the package |

Start with INSTALL.md, then REPRODUCE.md. Licences are in DEPENDENCIES_LICENSES.md.
