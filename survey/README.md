# TESS Explorer survey replay

A repeated eclipse can land almost two TESS pixels away from the catalogued star. This example follows four real targets through the period search, an independent sector search and, where the survey required it, a difference-image check.

## Run offline

From the repository root, use Python 3.11 with NumPy, SciPy and Astropy installed. The reference run used Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1 and Astropy 8.0.3. No archive access, FITS files or credentials are needed for these commands.

```sh
python -m survey --check
python -m survey --tic 311699919 --json
python -m unittest survey.test_survey -v
```

The first command recomputes 144 fields and exits with an error on disagreement with the original survey records. The JSON command shows the individual measurements. The tests also exercise the three-sample event requirement, invalid input handling and the period, phase and score gates. A separate timing check detects a one-second epoch change.

| TIC | Sectors in order | Primary BLS period (d) | Timing offset (h) | What happened |
|---|---|---:|---:|---|
| 311699919 | 13 → 12 | 2.037509 | 0.188 | Difference peak 0.130 pixels from the target |
| 4587519 | 7 → 6 | 2.141979 | 0.331 | Repeats, but the peak is 1.980 pixels away |
| 2763213 | 2 → 29 | 1.633707 | 19.237 | Period agrees within 1% but the phase check fails |
| 24232134 | 1 | 2.898639 | — | Rejected at the primary screening stage |

The examples were chosen after the survey to illustrate different outcomes. They cannot estimate completeness or false-positive rates. The first sector listed is the original survey selection. The repeat can be earlier. The reported BLS periods are coarse screening estimates. They should not be used as orbital solutions. A small pixel offset alone cannot distinguish close neighbours or establish multiplicity.

## What is measured

1. **Prepare the light curves.** [prepare.py](prepare.py) converts local QLP products to the compact inputs in [example](example/). The eclipse branch uses finite cadences satisfying `(QUALITY & 24319) == 0`. It normalizes each flux series by its median and subtracts a running median separately across gaps longer than 0.10 days. The window is at most 37 samples at 30 minutes or 109 at 10 minutes.
2. **Find dips.** [search.py](search.py) clips residuals at 15 robust standard deviations. Astropy Box Least Squares scans 2,301 frequencies spanning 1.35–10.25 days and four durations of 1.5, 2, 3 and 4 hours. It refines the largest signal-to-noise peak locally. The score is the refined S/N above the median grid S/N, divided by 1.4826 times the grid median absolute deviation. The frozen pilot cut is 6.056901320402092. It has no direct false-alarm interpretation.
3. **Screen for recurrence.** A pass requires the score cut and at least two positive local depths. Each event needs at least three in-window samples. The `strong` flag additionally requires S/N ≥ 9 and three depths exceeding 35% of the fitted box depth. An independent SAP search checks period agreement. A separate Lomb–Scargle scan (0.20–23.95 cycles/day) uses quality-zero samples, rejects deviations above 8 × 1.4826 × MAD, removes a linear trend in each half and tests stability and first-half prediction of the second half. That diagnostic does not gate the eclipse branch.
4. **Search another sector.** The repeat BLS search uses the full grid with no primary ephemeris supplied. The selected period must agree within 1%. At the primary ephemeris event nearest the repeat sector midpoint, the nearest repeat event must fall strictly within one hour. The repeat must pass the score and dip cuts. The historical pipeline stored 11 significant digits before comparing sectors. This step preserves that rounding. A long gap can break the timing match even for a real binary.
5. **Locate the varying light.** [pixels.py](pixels.py) combines event-wise 9 × 9 flux differences. For at least five events, it limits per-pixel outliers at four robust standard deviations. It fits a circular Gaussian with a constant background and repeats the peak search in 160 whole-event bootstrap draws. Quality checks use the two time halves, an alternative difference estimator, fit shape, scatter, edge distance and event count. A clean fit within 0.35 pixels and upper bootstrap percentile below 0.55 is `near`. Offsets above 0.60 with lower percentile above 0.40 are `offset`. Other fits are `border` or `uncertain`. These percentiles omit systematic astrometric errors.

## Inputs and replication boundary

[manifest.json](example/manifest.json) records the source observation identifiers, archive URLs and SHA-256 digests of seven QLP FITS files and two TESScut ZIPs. The repository stores only derived measurements.

| File | Contents |
|---|---|
| `*-primary.csv` | BTJD (BJD TDB − 2457000), detrended fractional KSPSAP and SAP residuals, and separately detrended wave residuals in parts per thousand. Empty cells indicate excluded cadences for that branch. |
| `*-repeat.csv` | BTJD and detrended fractional KSPSAP residuals from the comparison sector. |
| `*-maps.json` | Predicted zero-based target (x, y), one background-corrected difference image per bracketed event and one alternative stack. Array indexing is [y, x]. |
| [expected.json](example/expected.json) | Selected reference fields copied from the original scan, repeat and localization results. Only the comparison stage and tests read these values. |

The default run starts after detrending and after individual event images have been formed. It recomputes the period searches, decisions, pixel fits and bootstrap. Categorical fields and counts must match exactly. BLS periods and epochs must agree within 2 × 10⁻⁷ days. Other floating-point tolerances are 2 × 10⁻⁵ relative or 2 × 10⁻⁷ absolute. Numerical libraries can differ near tied peaks.

With the exact archive bytes available locally under the filenames in the manifest, regenerate those intermediate tables and test them. Use a new directory for the output.

```sh
python -m survey.prepare local-inputs rebuilt
python -m survey --data rebuilt --check
```

Preparation validates source hashes and FITS identities. For pixels it aligns relative spacecraft cadences with QLP cadence numbers, checks time agreement, rejects flagged frames and removes the median of the outer ring. Each event image interpolates the left and right out-of-event medians to the in-event time and subtracts the in-event median. Regenerated archive ZIPs can differ at the byte level even when the science data match. The strict replay stops on a digest mismatch.

## Screen another target

[local.py](local.py) accepts a local 1,800 s QLP primary, an optional different sector at 600 or 1,800 s, and an optional primary-sector 9 × 9 TESScut ZIP. These files must use the historical KSPSAP schema. The pixel stage runs only after a strict repeat.

```sh
python -m survey.local first.fits
python -m survey.local first.fits --repeat other.fits --cutout first.zip
```

This is the 30-minute primary branch from the 900,000-target expansion of TESS Explorer v0.5. It omits sample construction, the earlier 100,000-target workflow, 200-second cadence handling, pilot calibration, injection tests, the auxiliary wave vetoes, catalogue matching and later astrophysical modelling. The code adapts the project's original search, scale, periods, inter-sector check and registered-image routines. The four-target replay does not regenerate the million-target census.

## Data credit

The examples use NASA TESS observations archived at MAST, light curves produced by the MIT TESS Science Office Quick-Look Pipeline ([QLP data DOI](https://doi.org/10.17909/t9-r086-e880)) and pixel cutouts from [TESScut](https://archive.stsci.edu/tess/tesscut.html). See the [MAST QLP project page](https://archive.stsci.edu/hlsp/qlp) for the applicable Huang et al. and Kunimoto et al. references, acknowledgements and extended-mission guidance.
