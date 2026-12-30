# Barycentric timing audit for TIC 311699919

The archive already includes a direction-dependent delay. Replacing the reference direction changes the retained timestamps by −40.17 to +42.42 s. The full projected spacecraft delay over these observations spans −195.33 to +295.48 s.

## Replay

Run `python -B clock.py` in this directory with the study's NumPy, SciPy and Astropy environment. The reference run used NumPy 2.4.6, SciPy 1.17.1 and Astropy 8.0.3. No network connection or raw image files are needed. Use `--out another_directory` to preserve the reference tables. The later [cadence comparison](../control/results/late_frames.csv) covers sectors 100–102.

## Inputs and clock convention

* [headers.csv](input/headers.csv) records the SPOC FITS headers and counts for the seven retained [TESScut](https://mast.stsci.edu/tesscut/) sectors. Sector 93 lies outside the science area. Quality-zero rows require finite times, corrections and all 81 pixels. The mid-exposure reference is TDB with BJDREF = 2457000. There is no UTC conversion.
* [frames.npz](input/frames.npz) retains the original days-valued TIME and TIMECORR columns, normalized Gaussian-weighted flux, original corrected coordinates as a regression check, and matching [QLP](https://archive.stsci.edu/hlsp/qlp) time series for sectors 12, 13, 39 and 66. Arrays are indexed by sector suffix. The shared icrf array holds TDB Julian days minus 2457000 and geometric TESS coordinates in km. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) used spacecraft −95 relative to 500@0, ICRF equatorial axes, no aberration correction and 2 h spacing. Each extracted interval has two days of padding.
* [sources.csv](input/sources.csv) lists the original endpoints and SHA-256 digests. The optional command `python -B pack.py /path/to/triples /path/to/study` regenerates these portable inputs from the local raw campaign archive and the TESS Explorer study. It checks the source digests and verifies the photometry against the original extraction. New archive downloads may have different creation dates, versions or hashes.
* [seeds.csv](input/seeds.csv), [events.csv](input/events.csv), [oc.csv](input/oc.csv) and [orbits.csv](input/orbits.csv) come from the study input directory. [rv.csv](input/rv.csv) contains the 35 velocity measurements from `refit/spectra/blind_velocities.csv`.

For the [reference-direction convention](https://outerspace.stsci.edu/plugins/viewsource/viewpagesrc.action?pageId=14563420), see also [Handberg et al.](https://doi.org/10.3847/1538-3881/ac09f1). Define u = TIME − TIMECORR in days and n = (cos δ cos α, cos δ sin α, sin δ) using α = 261.616696884° and δ = −77.8320145966°. With the barycentre-to-spacecraft position r(u), C = r(u) · n / 299792.458 is in seconds. Recomputed BTJD is u + C/86400. The change to TIME in seconds is C − 86400 TIMECORR. This is a geometric plane-wave correction at a fixed sky position.

## Results

[Cadence checks](results/cadences.csv) compare all 48,714 corrected timestamps with the stored reductions. The maximum absolute difference is below 1 microsecond. Increasing the spline grid step to four hours changes the projection by less than 10 microseconds. These are computational checks. Neither validates the absolute spacecraft clock. The largest Earth-centre versus spacecraft difference is 1.060 s.

In sectors 12, 13, 39 and 66 we matched 17,523 unique [QLP](https://tess.mit.edu/qlp/) timestamps within 0.45 cadence by nearest time. Sector medians of QLP minus recomputed time were +1.97940, +1.95935, +1.97883 and +1.95891 s. The common offset is unresolved and small relative to the measured variability. Both reductions use the same spacecraft exposures. The four-sector comparison cannot constrain a common timing error.

For sectors 100, 101 and 102 the [follow-up analysis](../control/late.py) matches frames using interruptions in the cadence sequence before quality filtering. It checks the lag by correlating changes in flux. Across 31,134 matched exposures, the [per-sector median offsets](../control/results/late_frames.csv) of the archived QLP timestamps from the target-corrected SPOC times are −56.53, −182.80 and −108.76 s. The [paired timing experiment](../control/results/qlp_test.csv) adopts the same clocks in the final three sectors to isolate the effect of extracting flux. Both photometric series still use the same spacecraft exposures.

[Seven-epoch model fits](results/templates.csv) use the [median predicted times and raw seed offsets](results/epochs.csv). For each eclipse type separately, fit y = a + bN + kC with equal sector weights. N is the cycle index, b has units of seconds per cycle, and k is unrestricted. Invert the direction correction iteratively at each median BTJD. Sample TIMECORR there by linear interpolation of retained exposures. Earth and Sun positions use the built-in Astropy ephemeris. The heliocentric option projects Earth minus Sun. The Gaia option uses the fixed photocentre delay shape in catalogue TCB, with free scale. Each RMS uses seven residuals with divisor seven.

| Template | Primary RMS (s) | Secondary RMS (s) |
|---|---:|---:|
| Epoch and period only | 127.20 | 130.43 |
| TESS barycentric delay | 92.76 | 71.28 |
| Earth barycentric delay | 92.88 | 71.22 |
| Earth heliocentric delay | 92.92 | 71.21 |
| Archive TIMECORR | 96.16 | 81.56 |
| Target minus archive correction | 117.48 | 121.01 |
| Gaia photocentre shape | 12.46 | 45.97 |

[Repeated photometric fits](results/remeasure.csv) use [eclipse.py](eclipse.py), adapted from the original timing pipeline. Windows and symmetric templates are rebuilt for each clock with fixed seed ephemeris and flux. All 80 original accepted IDs per type remain measurable and pass the cuts in each trial. [Per-sector changes](results/changes.csv) include refitting effects, so their magnitude can exceed the direct timestamp change. The circular test fixes the velocity solution from all 35 spectra for each period, refits a linear ephemeris on the remaining seasons, then takes the square root of the mean of four held-season mean-square errors.

| Clock for the refit | Primary held RMS at 378.29 d (s) | At 365.25 d (s) |
|---|---:|---:|
| Corrected for this target | 47.97 | 262.54 |
| Archive TIME as supplied | 75.85 | 289.39 |
| Earth-centre projection | 47.05 | 261.57 |
| All geometric correction removed | 197.28 | 113.40 |
| Full target delay added twice | 233.71 | 441.26 |

Removing all correction or doubling the delay deliberately imposes a large error. The reversal after complete removal illustrates why the clock convention matters. The seven-epoch fits test a single fixed template with a free coefficient. Neither this comparison nor a shared-data refit excludes evolving seasonal errors. No false-alarm probability or independent detection follows from this audit.
