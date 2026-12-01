# m7-sheet-tracer R03 ? scientific review release

CPU-only, headless sheet tracing from public Vesuvius Challenge m7 surface predictions.
The method streams selected chunks, grows a cylindrical height field, relaxes it using measured crossings, rejects interpolated cells and optionally cuts narrow necks. Outputs are tifxyz surfaces.

## Measured result and limitations
- MAIN, historical matched-window runs: reported peak memory 11.2 GB (R02) versus 1.66 GB (R03); reported wall time 182 versus 159 seconds.
- R03 has zero interpolated cells in the supplied evaluated outputs. The radial guard is 3 L0 voxels (25.92 micrometres), with evaluator tolerance 0.001 voxel. Residual v1 violations were numerical threshold ties. This is a radial difference, NOT full 3-D neighbour distance or proof of winding identity.
- Corrected v2 largest non-interpolated component areas: VAL 0.604 cm2, MAIN 3.974 cm2, EXT 5.958 cm2. The R02 MAIN/EXT surfaces are not shipped; their historical v1 areas cannot be compared directly to these corrected values.
- VAL agreement with an automatically grown reference: median 19.8 micrometres (R02 20.7); 22.4% of R03 cells are more than 60 micrometres from it. Reference independence and seed provenance are not established. Clean area does not imply correct sheet identity.
- No ink or letters found or claimed. No head-to-head comparison with VC3D or other public tracers, no verified VC3D import. Generalisation is weak.
- The supplied clean-room replay concerns the v1 evaluator; the v2 evaluator was separately rerun on shipped outputs.

Read [ERRATA_v2.md](ERRATA_v2.md) first, then [SUBMISSION_TEXT_FINAL.md](SUBMISSION_TEXT_FINAL.md), [INSTALL.md](INSTALL.md) and [REPRODUCE.md](REPRODUCE.md). The historical report and benchmark files are retained for transparency. The evaluator is a support tool, not the primary contribution.

## Attribution and licensing
Public data and derivatives: Vesuvius Challenge / EduceLab / University of Kentucky and contributors, CC BY-NC 4.0; see [DEPENDENCIES_LICENSES.md](DEPENDENCIES_LICENSES.md). No source CT volume is redistributed. A permissive MIT licence for the standalone code has been proposed, but is not granted by this review publication; an explicit owner decision is needed. No proprietary AION core or unrelated research is included. This publication is not a prize submission or acceptance of prize terms.
