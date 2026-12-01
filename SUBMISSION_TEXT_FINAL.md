# m7-sheet-tracer R03 — Progress Prize submission text (v2, errata applied)

**What it is.** A small, CPU-only, headless tracer that turns the public m7 surface predictions into tifxyz sheet surfaces.
It streams only the needed zarr chunks over HTTPS, works in a cylindrical frame around the published umbilicus, grows a single-valued
height field r=f(theta,z) with a radial neighbour-step guard of 25.9 um, then relaxes it over *measured* crossings only.

**What is measured (all reproducible with scripts/*.sh; numbers in ERRATA_v2.md and results/*.eval_v2.json):**
- No interpolated cells, and no radial neighbour step above 25.9 um, by construction (all 7 shipped surfaces; evaluator v2, eps 0.001).
- Resources: MAIN window (3.97 cm2 clean, no-interp) in ~160 s and 1.66 GB RAM (R02 algorithm: 182 s, 11.2 GB; ~6.7x less RAM). VAL: 20 s, 0.35 GB.
- VAL (overlaps public auto-grown segment 20251028222030): median distance to it 19.8 um (R02 20.7). Clean area 0.604 cm2 at 25.9 um guard.
- Open, fully shipped inputs-to-outputs pipeline, clean-room re-run of all headline runs (v1 evaluator), 42-run benchmark with ablations and failures.
- New coverage: EXT window 5.96 cm2 clean; >99% of it is >40 um from the 6 public PHerc0800 segments checked (correctness there NOT verified).

**What is NOT claimed (stated up front):**
- Not a sheet-identity solution. "Clean" means no radial step above the guard, not the correct winding: 22.4% of VAL cells lie >60 um (~one winding) from the reference,
  and on common cells R03 matches R02 to within 5 um in 98.3% of cases. R03 filters R02; it does not change sheet identity.
- At winding-scale guards (>=43 um) R02 has more clean area than R03 on VAL (0.622-0.643 vs 0.604 cm2). The gain is the absence of radial steps above 25.9 um, not more correct area.
- The reference is an automatically grown segment, probably derived from the same predictions: not independent ground truth.
- No comparison with VC3D grow / spiral fitter / ScrollFiesta; not verified to open in VC3D; generalisation to scrolls without an umbilicus is weak (<0.45 cm2).
- Height field: cannot follow folds.

**Negative results kept:** see PROGRESS_PRIZE_SUBMISSION.md (7 items) and ERRATA_v2.md.
**Licence:** code MIT proposed (owner to confirm); data CC BY-NC 4.0 derivatives.
