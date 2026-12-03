# Public validation of the GRAVITY calibration

This directory holds what is needed to rerun, from public data, the check that `virgil-vlti`'s GRAVITY calibration (`virgil-vlti-calibrate`, a port of the ESO pipeline recipe `gravity_viscal`) agrees with ESO's own calibrated products. **This first step has no comparison code and makes no claim of agreement.** It fixes what the comparison will be made against:

- `cases.yaml`: ten candidate nights (single and dual field, combined and split polarisation, LOW, MEDIUM and HIGH resolution, ATs and UTs, one to four calibrators, four resolved binaries kept for later sign and orientation checks), each with its programme, night, science targets, mode and a `status`.
- `manifest.json`: for each case, the archive identifiers of the three kinds of product it needs, with file sizes, sha256 sums, release dates and the facts read from the file headers.
- `fetch.py`: resolves the cases to archive identifiers, downloads the files, and checks them against the manifest.

## The reference data

The reference is **ESO's own calibrated archive product** for each science exposure (Phase 3 GRAVITY OIFITS, `dataproduct_subtype='calibrated'` in `ivoa.ObsCore`, `PRO CATG` `*_SCI_VIS_CALIBRATED`). Three kinds of file are listed per case:

| role | archive subtype | what it is |
|---|---|---|
| `calibrated` | calibrated | the ESO-calibrated science product: the reference |
| `science` | uncalibrated | the same exposure before calibration: our input |
| `calibrator` | uncalibrated | each calibrator exposure the ESO recipe used: our input |

The calibrators of each pair are the ones named in the `ESO PRO RECi RAWj` and `CALj` cards of the `gravity_viscal` recipe in the calibrated file's header, not a guess from the night's other exposures. The recipe parameters (`ESO PRO RECi PARAMj` name and value), the pipeline version (`ESO PRO RECi PIPE ID`), the calibrator diameters ESO used (`ESO QC TF CAL_* DIAM*`), the resolution, polarisation, field mode and stations are copied from the headers into the manifest, so a later comparison can run with the same settings.

A product counts as public when the release date of **every raw frame behind it**, from `dbo.raw`, is on or before the query date. The `obs_release_date` of `ivoa.ObsCore` is stored alongside (as `obs_release_delta_s`, its difference from the raw date in seconds) but is not relied on.

## Nothing is redistributed

No ESO file is in this repository or in any release, and `*.fits` is git-ignored. `manifest.json` holds only identifiers, sizes, checksums and header facts, which let you confirm that the file you fetched is the file the validation was written for. `fetch.py` downloads each file from the ESO archive by identifier, from `https://dataportal.eso.org/dataPortal/file/<identifier>`, into a cache directory outside the repository.

### Acknowledging ESO

All of the data are public ESO archive data. ESO states how to acknowledge their use, and how files may be redistributed, on these pages (read them before publishing anything based on these data):

- Science Archive publication acknowledgement: <https://archive.eso.org/cms/publication-acknowledgment.html>
- Acknowledgement policies and data access policy: <https://archive.eso.org/cms/eso-data-access-policy.html>
- Publications based on ESO data: <https://www.eso.org/sci/observing/policies/publications.html>

As those pages describe, a publication that uses these files carries ESO's acknowledgement footnote, naming the ESO programme identifier of the observations (for raw data) or the DOI of the archive collection (for processed data); the programme identifiers of the cases are in `cases.yaml` and in the `PROG_ID` header of each file. The policy also asks that credit to ESO as the origin of the data be preserved and the file headers kept intact, which is why `fetch.py` stores the files unmodified, and that downloads from the archive be limited to five at a time (`fetch.py` downloads one file at a time).

## How to run it

`fetch.py` needs only the standard library and `astropy` (which brings PyYAML), so the package's own environment is enough.

```bash
# Offline: verify what is in the cache against the manifest. Passes when the cache is empty;
# add --strict to fail on missing or unpinned files.
python validation/fetch.py check

# Network: download what the manifest lists (resumes; skips files already cached and verified).
python validation/fetch.py fetch --case c05-theta1-ori-c --case c06-lam-vir --case c07-twa-5a

# Network (maintainers): re-resolve cases against the archive and rewrite manifest.json.
python validation/fetch.py resolve --case c07-twa-5a
```

The cache is `~/.cache/virgil-vlti-validation` by default; set `VIRGIL_VLTI_VALIDATION_CACHE` or pass `--cache DIR` to change it. `--case` repeats and restricts any subcommand to some cases. `fetch` pins the sha256 and size of a file the first time it is downloaded; afterwards a changed file is refused (kept as `*.fits.mismatch`) rather than accepted. `check` verifies size, sha256 and that the header facts recomputed from the cached file equal the manifest's.

`resolve` queries the archive's TAP service (`https://archive.eso.org/tap_obs`; override with `--tap-url` or `VIRGIL_VLTI_VALIDATION_TAP_URL`) for the ESO-calibrated products of the case's programme and night, reads each product's primary header from the data portal (a partial download of about 200 kB), follows its `gravity_viscal` cards to the uncalibrated science and calibrator products, takes release dates from `dbo.raw`, and stops with an error if a header disagrees with the case (field, polarisation, resolution, array). It keeps the sha256 sums already pinned. CI never runs `resolve` or `fetch`; the tests in `tests/test_validation.py` use fakes.

## Reading `cases.yaml`

`night` is the Paranal local evening date, so most exposures carry the next UT date. `status` is `verified` when `resolve` found the products, every product is public and the headers match the case; `unverified` and `dropped` are for cases that could not be confirmed. `science_targets` are the ObsCore `target_name` values of the ESO-calibrated products used; other targets observed the same night are not part of the case.

## What is in the manifest

Per file: `id` (archive identifier), `original_name`, `role`, `size`, `sha256`, `release_date` (latest raw frame), `public`, and `headers`. Per case: the programme, night, the calibrator names, and its `pairs`, each linking one ESO-calibrated product to the science product and the calibrators it used, with the `gravity_viscal` parameters and `mode_mismatch` (see below). A `null` size and sha256 mean the case is resolved but not yet downloaded.

## A pair is not always like for like

ESO ran `gravity_viscal` with `force-calib=true` on every product, which lets it calibrate science taken in one mode with a calibrator taken in another. For each pair the manifest lists in `mode_mismatch` the keys (`field`, `polarisation`, `resolution`) on which a calibrator differs from the science exposure; it is empty when they all match. In this set it is not empty for **both** products of `c07-twa-5a`: the science is dual-field, and the calibrators ESO used were observed in single-field mode. So `c07` tests our reproduction of ESO's forced calibration, not a matched dual-field calibration, and a comparison there must apply the same forced pairing. There is no case here in which a dual-field calibrator calibrates dual-field AT science; that needs another night.

## What comes next

The comparison code (our `--match-gravity-viscal` output against ESO's, per observable), its tolerances and a results table are separate steps and are not here.
