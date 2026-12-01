# Progress Prize submission draft: m7-sheet-tracer R03

> Draft prepared for the owner's review. **Not submitted.** No result below is claimed beyond what the shipped JSON files
> and scripts show.

> **v2 errata (ERRATA_v2.md) supersedes the v1 numbers below.** Key: residual jumps were threshold ties; area comparison depends on the guard; 'clean' is not 'correct sheet' (22.4 % of VAL cells > 60 µm from the reference).

## Summary
This is a reproducible, CPU-only tool that turns the public m7 surface predictions into tifxyz sheet surfaces that contain
**zero interpolated cells** and **no radial neighbour step above 25.9 µm by construction** (R02: steps up to 226 µm on VAL). Clean-area gain over R02 is small and guard-dependent: see ERRATA_v2.md. It uses **~6.7× less RAM**,
and includes a tie-safe evaluator (support tool, not the contribution) with an open benchmark of 42 executed runs, ablations and failures included.
Every number can be regenerated from public data with `scripts/*.sh`.

## Why it may be useful to the community
- **An open, coordinate-only evaluator** (`src/eval_surface.py`): winding-jump fraction, clean contiguous area, and the
  same area without interpolation. It works on any tifxyz, from VC3D or elsewhere.
- **A lightweight baseline** for the m7 predictions. It needs no GPU, no VC3D build and no bulk download (it streams only
  the needed chunks). The MAIN window (3.4 cm² clean) takes ~2.5 min and 1.7 GB RAM.
- **Honest failure catalogue** for frame and umbilicus estimation on scrolls without a published umbilicus.

## Method
See README.md, "What it does". The key R03 change is **local tangent-plane relaxation over real crossings**. A
least-squares plane r = a + b·Δθ + c·Δz is fitted over a 7×7 window (at least 8 supporting cells). The cell keeps or
takes the nearest measured crossing within the 25.9 µm guard, and otherwise it is unassigned. Iterating this removes
cells that sit on a neighbouring winding and refills holes **only with measured crossings**. An optional neck cut
(`--neck e`) also removes jump cells and narrow bridges onto adjacent windings.

**Not used:** the published m7 normal grids (VC3D `.grid` binary files were not parsed). The "local normals" here come
from the plane fit of the traced height field itself.

## Historical v1 results (see corrected v2 table in ERRATA_v2.md)
The full tables are in README.md, BENCHMARK.json (42 rows) and RESULT.json. In short:

- **VAL window** (overlaps the public auto-grown segment 20251028222030, which is *not* human ground truth):
  - median distance: 20.7 → 19.8 µm (default), 16.1 µm (precise);
  - cells more than 60 µm off: 23.7 % → 22.4 % (default), 12.7 % (precise);
  - jump edges: 1.28 % → 0.16 %;
  - clean area: 0.566 → 0.580 cm².
- **MAIN window:**
  - clean no-interp area: 3.352 → 3.458 cm²;
  - jumps: 1.89 % → 0.37 %;
  - interpolated cells: 34,399 → 0;
  - cost: 182 s / 11.2 GB → 159 s / 1.66 GB.
- **EXT window:**
  - clean no-interp area: 5.113 (R02 algorithm) → 5.160 cm² (R03);
  - jumps: 2.53 % → 0.46 %;
  - more than 99 % of both surfaces lies farther than 40 µm from all 6 public PHerc0800 segments checked. This is *new
    coverage*, but its correctness there is not verified against any reference.
- **Generalisation** (PHerc0191, PHerc0268; no umbilicus or segments, automatic seed):
  - R03 keeps jumps at ~0.3 %, against ~7.5 % for the R02 algorithm;
  - clean area is small (0.45 / 0.20 cm²), slightly below the R02 algorithm.
- **Naive per-column baseline:** fails (462.7 µm).

## Figures (`figs/`)
- `XSEC_val_z12000.png`: a CT slice at z = 12000 with the intersection curves of the official segment, R02 and R03.
  R03 follows the official surface where R02 deviates onto another winding.
- `val_dist_map.png`: per-cell distance to the reference.
- `BEFORE_AFTER_main_window.png`, `BEFORE_AFTER_ext_window.png`: valid, jump (red) and clean cells for R02 vs R03.
- `FIBERS_R03_ext.png`, `FIBERS_R02_main.png` (+ `*_zoom_native.tif`): CT rendered on the traced surfaces.
  Papyrus fibres are visible in the zoom. These are qualitative, and the unmeasured (filled) cells are shown in red.

## Negative results (kept on purpose)
1. The clean area barely changes in a fixed window. R03 removes wrong area much more than it finds new correct area.
2. The >4 cm² clean target is reached only in the larger EXT window, where the R02 algorithm also reaches it.
3. The structure-tensor fibre coherence does **not** peak on the traced surface, so it cannot serve as a label-free
   quality metric. The CT intensity depth profile does peak within 2 voxels of the surface (on-sheet contrast 15.0 for R03
   vs 14.8 for R02: essentially no difference, so the fibre renders do not show a measurable quality gain).
4. The CT-based umbilicus estimate (disc centroid) has a median error of 6.98 mm. Structure-tensor variants are also
   inaccurate. The curvature and plane local frames failed (one gave 278 µm error and a wrong winding).
5. Without the published umbilicus (local min-run-length frame), the VAL median error rises from 19.8 to 43.6 µm.
6. Run splitting (`--split_runs`) gave mixed results, and the relaxation oscillates without fully converging.
7. On PHerc0191 the best configuration was relax 0 (0.507 cm²), not the default.

## Not executed (no comparison claimed)
- VC3D (no build was attempted);
- ScrollFiesta;
- villa `neural_tracing` (it needs a trained checkpoint);
- ThaumatoAnakalyptor.

We have also not verified that our tifxyz outputs open in VC3D.

## Reproducibility
- **Clean room:** the package was copied to an empty directory and the inputs were re-downloaded from the public bucket.
  All 12 runs (VAL, MAIN, EXT, PHerc0191, PHerc0268; R02 and R03) reproduced every metric exactly (`CLEANROOM_REPRO.json`).
  The fibre render (`RENDER=1`) was not re-run in the clean room. Its metrics script was re-run on the existing render
  and reproduced `results/FIBER_METRICS.json` exactly.
- **Environment:** Python 3.12, exact package versions in `requirements-tested.txt`, CPU only.
- **Determinism:** the code uses no randomness.

## Licence and data
- **Data:** CC BY-NC 4.0 (Vesuvius Challenge open data). The surfaces and figures here are derivatives and inherit those
  terms.
- **Code:** the proposed licence is MIT, **pending the owner's approval**.
- See DEPENDENCIES_LICENSES.md.

## Limitations
- **Height field:** the surface is a height field in a cylindrical (or nearly planar) frame, so it cannot follow sheets
  that fold back in r within the window.
- **Prediction quality:** it depends entirely on the m7 surface predictions. Where these merge adjacent sheets, crossings
  are lost, which explains the area loss.
- **Reference:** the only reference is an automatically grown segment, so the accuracy numbers measure agreement with
  VC3D auto-grow, not truth.
