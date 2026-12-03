# Changelog

## Unreleased

- Public validation, first step (`validation/`): the list of ten candidate GRAVITY nights (`cases.yaml`), a checksummed manifest of the ESO archive products they use (`manifest.json`: archive identifiers, sizes, sha256 sums, release dates and header facts, including the pipeline version and the `gravity_viscal` parameters and calibrators of each ESO-calibrated product), and `fetch.py` with `resolve`, `fetch` and `check`. The files are fetched live from the ESO archive into a cache outside the repository; none is redistributed. There is no comparison with this package's output yet, and CI does not download data. `fetch` pins a file only if its header matches the manifest, and the manifest records for each pair the setup keys (field mode, polarisation, resolution, detector integration times) on which ESO's calibrators differ from the science (`mode_mismatch`). `resolve` refuses to overwrite the manifest when a case fails.

- Night-shared terms (`virgil_vlti.noise.with_night_terms`): a gain per (night, baseline) and a closure-phase offset per (night, triangle) on any virgil `OIData`, with the per-frame telescope, baseline and triangle terms in the same call; and `to_oidata(..., bandwidth=)` passed to `read_oifits`. The night closure-phase offsets need a virgil whose closure modes may span frames (after virgil-astro 0.4.1; expected in 0.4.2); the tests skip on older releases.

## 0.1.0

First public release.

- GRAVITY calibration of V², T3AMP and T3PHI (`virgil-vlti-calibrate`): transfer functions from calibrator or in-field calibrator exposures, interpolated in time, with leave-one-out errors; a port of ESO's `gravity_viscal` (`--match-gravity-viscal`).
- Nuisance modes as `.npz` sidecars (calibrator diameters, transfer function, calibration templates), carrying a schema string (`virgil_vlti.modes/1`) and per-array units; files without them are still read.
- `to_oidata`: calibrated files and sidecars to a virgil `OIData` with gains and closure offsets (needs `virgil-astro>=0.4`).
- Closure-phase-only output for nights without calibrators.
- Calibrator PCA (`virgil-vlti-calpca`) and calibration templates (`virgil-vlti-template`).
- PIONIER pair test (`virgil-vlti-pairs`) and MATISSE header handling; neither is calibrated here.
- Packaging: the `virgil` and `dev` extras require `virgil-astro>=0.4`; releases are published to PyPI by a trusted-publishing workflow gated on the tests passing for the tagged commit.
