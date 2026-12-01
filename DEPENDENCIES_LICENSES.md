# Dependencies and licences

## Data (not redistributed, except two small files noted below)
| item | source | licence |
|---|---|---|
| PHerc0800 / PHerc0191 / PHerc0268 CT volumes (OME-zarr) | Vesuvius Challenge open data bucket | CC BY-NC 4.0 (Vesuvius Challenge open-data terms) |
| m7 surface predictions (`representations/predictions/surfaces/*-surface-m7-L0-th0.2.zarr`) | same bucket | CC BY-NC 4.0 |
| PHerc0800 umbilicus JSON (`representations/umbilicus/20250521135224-umbilicus-20260924033751.json`) | same bucket | CC BY-NC 4.0; a copy is included in `data/umb/PHerc0800.json` for convenience (also re-downloaded by `scripts/00_get_inputs.sh`) |
| reference segment PHerc0800/20251028222030 (auto-grown) | same bucket | CC BY-NC 4.0; downloaded by `scripts/00_get_inputs.sh`, not shipped |

The traced surfaces in `results/` and the figures in `figs/` are derived from CC BY-NC 4.0 data and inherit
its non-commercial / attribution terms. Attribution: Vesuvius Challenge, EduceLab / University of Kentucky and the data
contributors listed on the Vesuvius Challenge data pages.

The m7 surface-prediction model is a Vesuvius Challenge community model (code released under MIT according to its
repository); this package only reads its published predictions, it does not run or redistribute the model.

## Python packages (installed by the user, not bundled)
| package | tested version | licence |
|---|---|---|
| numpy | 2.5.4 | BSD-3-Clause |
| scipy | 1.18.1 | BSD-3-Clause |
| zarr | 2.18.7 | MIT |
| numcodecs | 0.15.1 | MIT |
| fsspec | 2026.9.0 | BSD-3-Clause |
| aiohttp | 3.14.5 | Apache-2.0 |
| requests | 2.34.2 | Apache-2.0 |
| tifffile | 2026.11.26 | BSD-3-Clause |
| scikit-image | 0.26.0 | BSD-3-Clause |
| matplotlib | 3.11.2 | Matplotlib licence (PSF-based, BSD-compatible) |

## This package's code
All code in `src/`, `baseline/` and `scripts/` was written for this project and has no copied third-party code.
**Proposed** licence for a public release: MIT. The licence is **pending the owner's approval**; until then the code is
not released and no licence is granted.
