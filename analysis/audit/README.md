# Independent checks of cohort selection and phase calibration

From the repository root, run these offline commands with Python and NumPy.

    python -B tools/legacy/review.py
    python -B analysis/audit/phase_audit.py analysis/control/data
    python -B analysis/audit/omit_screen.py analysis/control/data

The last two scripts overwrite their own result tables. An optional second argument specifies a separate output directory. Neither imports the main phase-testing implementation.

## Which phase entered the original selection?

The million-target search retained 5,649 TIC targets whose second sector passed the signal threshold and reproduced the short period to within 1% and the predicted eclipse time to within one hour. In those data, 1,443 had a difference-image peak classified as near the catalogued target. Separately, 520 had a nonempty Gaia NSS type other than an eclipsing-binary solution and an NSS period greater than both 30 days and ten times the box-search period.

| Sequential condition | Remaining targets |
|---|---:|
| Intersection of near and long-period subsets | 151 |
| Gaia NSS type Orbital | 111 |
| Angular separation below 1 arcsec | 110 |
| Fractional period uncertainty below 0.20 | 109 |
| Both eclipse features accepted in each of two sectors | 53 |
| Same unambiguous deeper feature in both sectors | 20 |
| Difference between second-feature phases below 0.05 short cycles | 20 |

The short-cycle phase refers to the second dip within a binary orbit. The filter uses neither Gaia periastron epoch nor the agreement with later eclipse timing residuals. The final short-cycle requirement removed no further targets. The two sectors used for selection remain part of the full analysis, and that reuse can matter.

The script tools/legacy/review.py checks the archived repeats and recomputes the selection using the two-sector measurements. It does not derive the pixel flags from images. The historical source files assemble.py, shortlist.py, extra/check.py, registered.py and unclip/measure.py describe the upstream steps. The list screen_sectors.csv keeps the two sector identifiers for each of the 20 selected targets, as recorded in results/review.csv of the original survey. These values match the review rows in tess_explorer/data/repeats.json.gz.

## A continuous comparison of sine phases

The script phase_audit.py solves Kepler's equation by bisection and draws on the measured primary timing bins in timing.csv and the orbital elements in orbits.csv. It retains the catalogue eccentricity and argument of periastron. The nominal shape and 8,192 midpoint shifts of mean anomaly are evaluated on each target's time grid. The sine and Keplerian models use the same TDB periods here. The main discrete implementation preserves the survey period column in the comparator sine, with a negligible TCB–TDB difference.

The calculation integrates the comparator phase analytically. After removal of the linear ephemeris, let y denote the measured offsets, z a proposed orbit and B two columns of sine and cosine at the catalogue period. The gain for the signed-amplitude orbit is g = (z′y)² / (z′z). A unit vector u = (cos a, sin a) selects a sine of phase a. The sine matches or improves the orbit if

    u′ Q u ≥ 0,     Q = (B′y)(B′y)′ − g B′B.

This quadratic form is constant plus a sine and cosine at twice the angle. Its nonnegative arc has an analytic length on a circle of circumference π because the amplitude is signed. The far-phase comparison intersects this arc with the interval from 0.3π to 0.7π relative to the sine fitted to z. The full comparison uses the entire circle. Each trial recomputes the reference sine, the signed amplitude and the out-of-season prediction. The latter refits the ephemeris and scale for each training subset. Season mean squared errors receive equal weight.

In continuous_by_tic.csv the suffix _cv adds the condition that the out-of-season RMS improve on the linear ephemeris. Each _expectation is a fraction of trial phases. In continuous_summary.csv the expectations sum those fractions across retained systems. The continuous test reproduces every original far-phase pass decision. It gives 15 of 20 against an expectation of 5.69, compared with 5.68 on the discrete grid. No claim of survey-wide significance follows. Selection, catalogue uncertainties, templates, and retrospective choices remain fixed.

## Previously flagged systems

The sensitivity subset excludes the following seven systems based on the saved literature review. The evidence ranges from a published architecture to a provisional or marginal signal. The other 13 are not certified new or free of prior searches.

| TIC | Reason for the sensitivity exclusion |
|---|---|
| 278956474 | [Rowden et al.](https://doi.org/10.3847/1538-3881/ab9d20) reported two eclipsing pairs in a 2+2 configuration. Only pair A is counted in this analysis. |
| 45523745 | [Nilsson](https://doi.org/10.5281/zenodo.25645229) examined the long-period timing signal and nearby light. |
| 260503860 | Retained by [Badul](https://doi.org/10.5281/zenodo.25307447) and included in [Boubée](https://doi.org/10.5281/zenodo.25597508). |
| 355702950 | Downgraded to marginal by [Badul](https://doi.org/10.5281/zenodo.25307447). |
| 152319433 and 260608573 | Both are in the [Roberts compendium](https://doi.org/10.5281/zenodo.25623996) and overlap earlier work by the same author. |
| 180946587 | Source 4801646963027564032 in [Bashi & Tokovinin](https://arxiv.org/abs/2411.17819) meets the radial-velocity excess criterion. |

Excluding those seven leaves 8 passes in 13 systems against 3.59 expected under the continuous far-phase and prediction rule. Excluding instead the two systems with period-dependent intrasector binning gives 13 passes in 18 against 5.06. Both are retrospective sensitivity checks.

## Removing the survey sectors

The script omit_screen.py drops primary timing bins from the original two search sectors. It retains the original season labels and requires at least three seasons and at least three training bins in every fold, matching the three fitted coefficients. Fourteen targets meet that criterion. The exclusions file identifies the six failures, including TIC 311699919. The same 14 targets give 12 passes before removal and 10 after, with continuous far-phase and prediction expectations of 4.39 and 3.91. The corresponding full-phase counts are seven and four. The data reduction and template construction are shared with the initial analysis. This is a timing-bin omission exercise and cannot serve as independent follow-up.
