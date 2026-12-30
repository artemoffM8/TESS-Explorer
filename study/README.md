# TIC 311699919 and its visual neighbour

Can the motion inferred from Gaia velocities predict when a TESS eclipse arrives? This case study tests a proposed hierarchy one orbit at a time. The 2.0378-day eclipsing pair is known. The analysis tests a candidate third star on a roughly 378-day orbit. Whether the resolved neighbour is bound, and whether it is itself a pair, remain open.

| Label | Sky source | Interpretation |
|---|---|---|
| ABC | TIC 311699919 · Gaia DR4 `5776922950917344640` | A and B eclipse. C is the proposed third component. The broad spectral lines are provisionally assigned to C. |
| D | TIC 311699918 · Gaia DR4 `5776922950918241664` | Resolved neighbour 3.672 arcsec away. Its image shape varies with scan angle. |

In paired image tables, `A` or `abc_id` refers to the entire ABC source. In the spectral model, A is one star. B's own radial velocity has no secure detection. Keep Gaia source and transit identifiers as strings or exact integers.

[Data and provenance](SOURCES.md) · [Independent checks](review/REVIEW.md) · [Current tests](../docs/REPRODUCING.md) · [Survey examples](../survey/README.md)

## Reproduce the analysis

Run from the root of a writable source checkout. The command-line package installed by pip omits the study data. The first command checks the supplied results with the Python standard library. The reference environment uses Python 3.11.

```sh
python3 -B study/reproduce.py --mode check
```

For recomputation, use a Python environment with the packages in [requirements.txt](requirements.txt). The installation step may require network access. All three analysis modes work offline.

```sh
python3 -m pip install -r study/requirements.txt
python3 -B study/reproduce.py --mode timing
python3 -B study/reproduce.py --mode full
```

- **check** verifies selected record counts, fitted parameters and diagnostics. It does not rerun fits or authenticate every input.
- **timing** recalculates both velocity-to-timing comparisons from stored velocities and eclipse summaries. It writes [independent.csv](results/independent.csv), [pred.csv](results/pred.csv) [circular.csv](results/circular.csv) and [seed_test.csv](results/seed_test.csv), then runs the checks.
- **full** includes timing. It also recomputes spectral, stellar, astrometric, dynamical and image diagnostics. It runs multiple worker processes and requires a C99 compiler available as `cc` on macOS or Linux. [nbody.py](nbody.py) builds a local `integrator.so` from [integrator.c](integrator.c) when needed. Start from a clean source checkout when changing platforms.

The last two modes replace derived tables in place. Small numerical differences can arise from linear algebra libraries and nearly tied model fits. The inputs here begin with selected measurements and earlier reductions. The runner does not repeat the survey selection, download mission files, extract the original TESS images or refit the historical ground-based and infrared light curves.

## Read the timing result first

The seven usable TESS sectors provide 80 accepted primary and 80 accepted secondary eclipse measurements. Filter [events.csv](input/events.csv) on `good=1` to reproduce those counts. [Sector summaries](input/oc.csv) give one timing point per eclipse type per sector. Gaps longer than 110 days split the seven sectors into **four observing seasons**. Each validation fold holds out an entire season. The reported score is the square root of the mean of the four season-level mean squared errors, which weights seasons equally.

[The circular comparison](refit/circular.py) fits the same number of coefficients to the same velocity sample at each trial period. The input velocities come from [Gaia Radial Velocity Spectrometer (RVS) profiles](refit/spectra/blind_velocities.csv). The two fixed periods are one year and the Gaia astrometric period converted to TDB. The fitted velocity is integrated to predict a light-travel delay. Only a constant and a linear correction to the eclipse ephemeris are fitted to the remaining TESS seasons. Lower numbers mean better predictions.

| Fixed period | Primary RMS, 35 spectra | Primary RMS, 22 clean spectra | Secondary RMS, 35 spectra | Secondary RMS, 22 clean spectra |
|---|---:|---:|---:|---:|
| 365.25 d | 262.5 s | 275.3 s | 247.6 s | 258.7 s |
| 378.2866 d | 48.0 s | 23.6 s | 70.5 s | 52.8 s |

See [circular.csv](results/circular.csv) for the individual season scores. The [eccentric comparison](refit/timing.py) uses the Gaia orbital shape and phase with a velocity scale estimated from the spectra. Its primary score is 27.7 s for all spectra. The two comparisons reuse data. The 378.2866-day input in these checks is fixed independently of the 378.003-day period estimated in the joint fit. The short ephemeris, the target and the catalogue period were known before these tests. The result is a conditional prediction check, and a flexible annual systematic remains a concern. For example, in [independent.csv](results/independent.csv) the annual model with drift has only two full-rank test folds. Its missing aggregate score should stay blank. A parabola predicts the secondary timings better than the eccentric velocity transfer.

## Follow the evidence

| Question | Where to look | Interpretation |
|---|---|---|
| Does the velocity modulation survive a search over period? | [Blind scan](refit/spectra/blind_peaks.csv), [annual null](refit/spectra/annual_null.csv) | The velocity extraction uses the short ephemeris and omits the long orbit. The annual-null test repeats a 30–2,000 day search after block sign changes. With leave-one-block-out residuals the fraction of simulations reaching the observed score changes from 0.9% to 15.9% under the strict quality cut. |
| Could parameter bounds explain the poor annual fit? | [Wider bounds](results/widen.csv) | The fixed-year joint fit is repeated from three starts after widening the orientation, parallax and photocentre bounds. The clean fit can run into the new lower parallax limit. |
| How well do the spectra constrain the orbit? | [Joint fits](results/profile.csv), [dropped line windows](results/rv_windows.csv), [SB1 checks](results/sb1_tests.csv) | The free fit gives about 378.003 d. Dropping one spectral interval at a time changes the ABC velocity zero point enough to matter for binding. The Gaia SB1 solution uses a single-lined model. |
| Are the inferred stars physically plausible? | [Grid minima](results/summary.csv), [examples](results/example.csv), [light curves](results/light.csv) | The illustrative four-star solution assumes common age, composition, distance and extinction. It lies at the upper metallicity limit and requires a larger C velocity amplitude than the free fit. Compare Q only for comparable data and weights. |
| Is the visual pair bound? | [Alternative velocities](results/velocities.csv), [depth grid](results/wide.csv), [sensitivity](results/sensitivity.csv) | At the projected separation of 1,661 au the example escape speed is at most 2.60 km/s. The profile and catalogue choices give 1.29 and 3.32 km/s respectively. The line-of-sight separation is unknown. Conditional simulation fractions are not binding probabilities. |
| Could D bias that comparison? | [Paired widths](dcheck/image_axis.csv), [mixed image moments](review/detector.csv), [photocentre scales](review/scales.csv), [RV tests](dcheck/rv_summary.csv) | The image tests reuse Gaia exposures. Their angular dependence survives several controls. The 39 velocities are consistent with a constant. A possible unresolved pair could bias the measured proper motion. |
| Can D drive the observed eclipse delays? | [Orientation grid](results/dynamics.csv), [massless controls](results/controls.csv), [convergence](results/convergence.csv) | The integrations test timing over the observed baseline. They do not determine the wide orbit or demonstrate long-term stability. |

For current observing windows see [the four visits](../analysis/schedule/visits.csv). The [earlier forecast](results/forecast.csv) evaluates five models at the same 439 candidate epochs. The [compact schedule](results/windows.csv) is a stored, rounded view of the `best` model. Full runs recompute the forecast at those fixed epochs and leave the compact schedule unchanged. Blank B velocities in `free` and `year` indicate missing predictions. Visibility, model differences and scheduling uncertainty matter more than the displayed timestamp precision.

## Dependence on the upstream ephemeris

The original velocity extraction uses no long-period velocity or light-time term during template fitting. The linear short ephemeris used to start those fits came from an earlier timing fit that included a catalogue-shaped delay. [seed_test.py](refit/spectra/seed_test.py) therefore repeats extraction with the original seed from four TESS sectors. It also trains profiles on strictly retained spectra only for the cut comparison. In [seed_test.csv](results/seed_test.csv) the four-season primary errors at 378.29 and 365.25 days are 47.9 and 262.5 seconds for all spectra, and 23.8 and 280.7 seconds after the cut. The comparison shares upstream target selection and TESS templates.

## Conventions

- `btjd` is BJD on the TDB scale minus 2,457,000 days. Periods are in days, `*_s` timing offsets in seconds. The primary and secondary series are 0 and 1.
- Positive radial velocity means recession. Positive light-travel delay means later arrival. Angles on the sky run east of north. In the east, north, positive-away basis the visual inclination uses the negative line-of-sight component of the unit orbital angular momentum.
- Speeds are in km/s, angular residuals in milliarcseconds (mas), second moments in mas² and proper motions in mas/yr. Masses and radii are in solar units. A catalogue photocentre can move differently from a centre of mass.
