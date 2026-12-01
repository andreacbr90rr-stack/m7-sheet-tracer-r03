# ERRATA v2 (supersedes the headline wording of README / SUBMISSION / RESULT v1)

Found by an independent re-computation (evaluator rewritten from scratch, same arithmetic reproduced exactly on all 7 shipped surfaces).

## E1. Residual "jumps" in R03 were threshold ties, not jumps
R03's own constraint is |dr| <= 3 L0 vox; the evaluator's guard is also 3 and tests `> 3.0`. float32 rounding puts steps at
3.0005 L0 vox (25.92 µm), so edges sitting exactly on the guard were counted as jumps.
With `--eps 0.001` (new default) R03 has **0 jump edges in all 7 shipped surfaces** (ties: VAL 553, MAIN 8,988, EXT 16,068,
0191 870, 0268 382). Maximum radial neighbour step in the evaluated R03 surfaces = 25.92 µm; no interpolated cell.
v1 wording "5–25× fewer jumps" should read: "R03 contains no radial neighbour step above 25.9 µm and no interpolated cell, by construction".

## E2. Clean-area numbers (eval v2, eps 0.001, no-interp, largest component), cm²
| surface | v1 reported | v2 |
|---|---|---|
| VAL R03 default | 0.580 | 0.604 |
| VAL R03 precise | 0.442 | 0.460 |
| MAIN R03 | 3.458 | 3.974 |
| EXT R03 | 5.160 | 5.958 |
| PHerc0191 R03 | 0.450 | 0.443 |
| PHerc0268 R03 | 0.197 | 0.219 |
| VAL R02 | 0.566 | 0.590 |
R02 surfaces for MAIN/EXT/generalisation are NOT shipped, so their v1 areas (3.352, 5.113, ...) carry the same tie artefact
and **R02-vs-R03 area comparisons on MAIN/EXT are not like-for-like** until R02 surfaces are re-evaluated. Only VAL is.
The v1 clean-room reproduction (`CLEANROOM_REPRO.json`) reproduces the v1 evaluator, not v2.

## E3. The area comparison depends on the guard (Goodhart)
The evaluator guard equals the tracer's own constraint, so R03 is favoured by construction. VAL, no-interp clean area (cm²) / jump fraction:
| guard | R02 area | R02 jumps | R03 area | R03 jumps |
|---|---|---|---|---|
| 25.9 µm | 0.590 | 1.044 % | 0.604 | 0 |
| 43.2 µm | 0.622 | 0.578 % | 0.604 | 0 |
| 60.5 µm | 0.632 | 0.443 % | 0.604 | 0 |
| 86.4 µm | 0.643 | 0.245 % | 0.604 | 0 |
At winding-scale guards (>= 43 µm) R02 has *more* clean area than R03. R02 max step 226 µm. R03's gain is "no radial steps above 25.9 µm by construction",
not "larger correct area".

## E4. "Clean" is not "correct sheet"
22.4 % of VAL R03 cells lie > 60 µm from the reference (median signed radial offset of those is about one winding spacing outward; see `figs/val_dist_map.png`,
contiguous ~100–120 µm patches inside the clean component). On cells common to R02 and R03, 98.3 % have |ΔR| <= 5 µm: R03 filters R02, it does not change sheet identity.
Gradual drift to the neighbouring winding through many sub-guard steps is invisible to any step-based jump metric.
The reference (auto-grown segment 20251028222030) is not human ground truth and is probably derived from the same m7 predictions, so agreement with it is not independent
verification. The origin of `seed_r=1046.8` for VAL is not documented in the package.

## E5. Evaluator positioning
`src/eval_surface.py` is a support tool (tie-safe, threshold sweep, step statistics), not a claimed contribution. It does not measure sheet identity.

## E6. Not done (unchanged)
No comparison with VC3D grow / spiral fitter / ScrollFiesta; tifxyz not verified to open in VC3D; no independent CT referee for sheet identity.
