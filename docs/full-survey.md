# From one million TESS targets to 20 systems for review

TESS Explorer v0.5 screened one primary sector per TIC. The unit of analysis is a **catalogue target**. Two targets can contain light from the same source. The 20 objects are a follow-up list based on repeated photometric signals and catalogue astrometry. Establishing a bound hierarchical system requires additional evidence.

The [reproduction guide](REPRODUCING.md) continues from this list to the 20-system timing and spectral checks. The [independent audit](../analysis/audit/README.md) repeats the phase analysis after removing both original screening sectors.

## What you can reproduce

Run these commands from the repository root. None of the scripts below accesses the network.

```sh
python tools/legacy/review.py
python -m survey --check
```

* [review.py](../tools/legacy/review.py) uses the standard library. Starting from the [5,649 strict repeats](../tess_explorer/data/repeats.json.gz), it checks the stored periods and timing offsets, recomputes the long-period cut, joins 302 sector measurements for 151 targets and derives the review decisions. It then compares individual TIC IDs with the archived selection. It uses the archived pixel classification and Gaia associations.
* The [four-target replay](../survey/README.md) recomputes the earlier searches and two localizations from derived data. It requires NumPy, SciPy and Astropy. It can also read local QLP and TESScut files.
* [census.json](../tools/legacy/census.json) contains the independently recounted stage totals by cohort. The million-row parent table, complete search grid results, original archive listings, complete parent-survey FITS collection and per-cadence pixel cubes are outside this repository. Selected spectra and QLP products used in the follow-up are listed in [the data guide](DATA.md). A checkout alone cannot rebuild the parent sample or rerun the million light curves.

### Optional checks with external files

[inputs.csv](../tools/legacy/inputs.csv) gives a public URL, SHA-256, cadence, flux column and frozen blind ephemeris for every sector of the 151-object subset. With copies of those files in one directory, named by the last component of each URL, run either command below. The first requires just the two observations of TIC 311699919. The second checks all 302 files. Use the same environment as the four-target replay.

```sh
python tools/legacy/minima.py local-qlp --tic 311699919
python tools/legacy/minima.py local-qlp
```

[minima.py](../tools/legacy/minima.py) checks file identity, repeats the two-minimum measurements at fixed periods and compares them against [minima.csv](../tools/legacy/minima.csv). All 302 sector measurements were checked against the original FITS. The check stops on a changed digest. It does not refit the BLS periods.

If a complete local v0.5 results tree is available, the following commands recheck the census, re-evaluate the selection and export a fresh projection of the two-minimum measurements. Replace `v0.5` with that directory. The scripts use Python 3.11 and the standard library.

```sh
python tools/legacy/census.py v0.5/results/stars.csv
python tools/legacy/review.py --original v0.5
python tools/legacy/review.py --original v0.5 --extract > rebuilt-minima.csv
```

[census.py](../tools/legacy/census.py) reads the parent table once and checks TIC uniqueness, threshold decisions, repeat gates, aggregate counts and strict-repeat identities. It trusts the input photometric measurements. The original-table option in `review.py` reads `results/repeats.csv` and `unclip/sectors_1m.csv` while keeping the packed strict catalogue as the reference. [pack_catalog.py](../tools/pack_catalog.py) describes construction of the compact catalogue from the original results directory.

## Population and sampling

| Frozen split | Primary sectors | Sample cadence | TICs | Strong | Second sector in census | Strict | Near | Near and long |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| train | 94–96 | 200 s | 30 | 0 | 0 | 0 | 0 | 0 |
| test | 94–96 | 200 s | 70 | 0 | 0 | 0 | 0 | 0 |
| validation | 90–93, 97–98 | 200 s | 900 | 40 | 0 | 0 | 0 | 0 |
| expansion | 82–90 | 200 s | 9,000 | 333 | 331 | 98 | 34 | 2 |
| scale | 1–13 | 1,800 s | 90,000 | 1,650 | 1,569 | 434 | 112 | 17 |
| million | 1–13 | 1,800 s | 900,000 | 18,942 | 17,996 | 5,117 | 1,297 | 132 |
| **Total** | | | **1,000,000** | **20,965** | **19,896** | **5,649** | **1,443** | **151** |

The earlier 100,000 rows were carried forward. The pilot used sector, brightness and background-flag information to balance the sample. The 200 s cohorts required at least 4,000 finite time/SAP pairs surviving the hard mask. The 30-minute cohorts required at least 400 such pairs and at least 400 finite time/SAP/KSPSAP triples with quality zero. The hard mask rejects `QUALITY & 1073766143 != 0`. These counts measure coverage, not continuity.

The largest cohort used [MAST QLP](https://archive.stsci.edu/hlsp/qlp) v01 listings from the public S3 mirror. The draw assigned 69,231 targets each to sectors 1–10 and 69,230 each to 11–13. For sector s and zero-based page index i, Python's random generator used seed `938271041 + 43*i + s`. For i below 150, the starting TIC was drawn uniformly from a three-million-wide interval indexed by `(67*i) % 150`, beginning at TIC 1. Subsequent starts used 1–450,000,000. Starting positions controlled where the listing began. Pages could cross interval boundaries. Each request took up to 1,000 keys and shuffled the matching v01 IDs with that generator. The ingest rotated among sectors, skipped reserved IDs and replaced rejected observations. The audit recorded 100,622 initially excluded IDs, 6,928 listing pages and 6,453 rejected draws. The earlier 90,000-target cohort reserved up to 48 available IDs per page.

A seed cannot recover an evolving archive listing. The original audit verified 1,000,000 unique TICs and primary file digests, spanning 82,625,532,480 bytes. It also found 88,219 targets with another sampled TIC within 21 arcsec. Page sampling, sky coverage, brightness, crowding and the cadence cuts affect inclusion probabilities. The cohort yields should not be used as population occurrence rates.

## Photometric selection

1. **Preparation.** The 200 s branch used DET flux, excluded the hard mask and background bit 29, and grouped by integer cadence number divided by three. Groups needed two or three samples, with the mean of two or median of three. The 1,800 s branch used KSPSAP and `(QUALITY & 24319) == 0`. Each series was divided by its median and shifted by one. A running median was subtracted in segments split at gaps greater than 0.10 days. Window caps were 109 samples at effective 600 s and 37 at 1,800 s. The BLS input was clipped at ±15 times the robust scatter, defined as 1.4826 times the median absolute deviation.
2. **Blind primary search.** The [search code](../survey/search.py) scans 2,301 frequencies between 1/10.25 and 1/1.35 cycles per day, with durations of 1.5, 2, 3 and 4 hours. It refines the highest S/N peak over up to 25 frequencies at one tenth of the coarse spacing. The score is the refined S/N minus the coarse-grid median, divided by the coarse-grid robust scatter. A pass requires score ≥ 6.056901320402092 and at least two positive local dips. Events need three in-window samples. The baseline uses the median at 0.75–1.6 durations from the center if at least four samples exist, otherwise zero. **40,490** passed.
3. **Strong.** S/N ≥ 9 and at least three event depths exceeding 35% of the fitted box depth retained **20,965**. Agreement with the SAP period and the separate Lomb–Scargle stability flag were descriptive. The latter was true for 52,981 targets across the full sample.
4. **Second sector.** The historical follow-up searched sectors 1–98, requiring a predicted camera center within 20°. It tried smaller sector-number differences first and lower sector numbers first on ties. The first eligible different sector needed the equivalent of at least four days in each flux series. A second measurement is present for **19,896** targets. The 40 strong validation rows have no attached repeat in this census because the subsequent 10,000-target follow-up selected only the expansion cohort. Missing results cannot all be interpreted as absence of observations.
5. **Strict repeat.** The second BLS search received no preferred period or phase. **17,260** satisfy `abs(P2/P1 - 1) < 0.01`, of which **15,415** also pass the original score and two-dip cuts in the second sector. The second sector need not independently qualify as strong. Propagate the first ephemeris to its event nearest the second sector midpoint. Require an absolute distance below one hour to the nearest event of the second ephemeris. This gives **5,649**. Long gaps, aliases and which minimum the clipped search picks can change this result.

The pilot threshold came from sign flips in 12-hour residual blocks, six trials each for 30 training targets. Nine of 180 training controls and 17 of 420 test controls passed. These controls can preserve real structure. Their trigger rate does not estimate the catalogue false-discovery rate.

## Pixel and catalogue checks

The [box localization](../survey/pixels.py) uses out-of-event minus in-event flux on a 9 × 9 TESScut grid. A Gaussian fit locates the dominant peak. Whole-event bootstrap resampling uses 160 draws. A map is uncertain if it has fewer than four usable events, nonpositive amplitude, amplitude/scatter below 5, 95th-percentile bootstrap spread above 0.5 pixels, half-sample displacement above 0.65, alternate-estimator displacement above 0.6, Gaussian width outside 0.42–1.5, relative fit residual above 0.24 or an edge distance below 1.1 pixels. Other maps are near if the distance is at most 0.35 pixels and its 97.5th percentile is below 0.55. They are offset if the distance exceeds 0.6 and its 2.5th percentile exceeds 0.4. The remainder are border cases.

The strict repeat set contains 1,443 near, 2,828 offset, 136 border, 1,237 uncertain and 5 missing maps. Six classifications use the second sector. These diagnostics cannot resolve every close blend. A 21-arcsec or TIC match in 13 local catalogues and, for selected objects, five more VizieR lists provided context. Such a match was never a veto for the 20-object selection.

### Gaia and the review list

The archived Gaia DR4 query chose the nearest catalogue position within 4 arcsec, with a match for 5,636 strict repeats. The implementation uses a local tangent-plane approximation and stores separations rounded to four decimal places in arcseconds. Check source identity separately for close neighbours or appreciable proper motion. The four Gaia tables were `vari_classifier_result`, `vari_eclipsing_binary`, `vari_rotation_modulation` and `nss_two_body_orbit`. When several non-single-star solutions existed, the selection put exact `EclipsingBinary` last and preferred types containing `Orbital` within the other group, preserving response order for ties.

The table shows cumulative counts in the displayed order. The extra review conditions were developed **after examining some signals**. They prioritize follow-up and do not supply a significance level.

| Condition | Retained |
|---|---:|
| Strict repeats | 5,649 |
| Nonempty NSS type excluding strings containing `EclipsingBinary`, with P(NSS) > max(30 days, 10 × P1) | 520 |
| Also classified near | 151 |
| NSS type exactly `Orbital` | 111 |
| Gaia separation < 1 arcsec | 110 |
| Reported period uncertainty divided by NSS period < 0.20 | 109 |
| Both A and B pass the minimum tests in each sector | 53 |
| Same distinctly deeper minimum in both sectors | 20 |
| Absolute difference of B phases < 0.05 cycles | 20 |

The last comparison uses the unwrapped absolute difference of the two stored phase values. It removed no additional target in this snapshot. Nineteen objects had A deeper twice and one had B deeper twice. The count of 520 long-period rows is unrelated to the size of the [Roberts candidate list](https://doi.org/10.5281/zenodo.25149326). Neither that list nor the [compiled systems table](https://doi.org/10.5281/zenodo.25623996) was used to exclude candidates. An absent identifier does not establish priority.

### Minimum measurements behind the last three gates

The two sectors retain their own blind periods, epochs and durations. Let w be the fitted duration and P the period in the same units. Use the detrended series **before clipping**. A circular running median of width 0.5w is evaluated on `ceil(8P/w)` trial phases. A is the deepest local value within 0.45w of the blind epoch. B is searched farther than max(1.7w/P, 0.08) cycles from that epoch. These labels denote search windows. They do not assign stellar identities.

* Each event uses a core within 0.25w and shoulders from beyond 0.85w through 1.6w. Both sides must be covered with at least three shoulder samples in total. The local depth is median shoulder flux minus median core flux on the normalized, unfiltered light curve. D is the median local depth. H is the median of the negated detrended core medians.
* For n usable events let V be the median of `1/Ncore + 1/Nshoulder`. With robust scatter S of event depths and robust residual scatter σ, the error proxy is `1.2533 × max(S, 1.2533 × σ × sqrt(V)) / sqrt(n)`. Depth, H and their errors are archived in parts per thousand. The proxy does not include correlated-noise modelling.
* A minimum requires n ≥ 3, at least max(3, 0.65n) events with depth above 0.35 × max(D, 0), D ≥ 5 times its error proxy and H ≥ 0.4D.
* The deeper minimum must exceed the other's D by a factor above 1.3, its H by a factor above 1.2 and its D by more than three times the quadrature sum of both errors. The deeper label must be identical across the sectors.

The earlier clipped search remains fixed. Re-examining the two minima cannot bring a missed primary or a rejected repeat back into this selection.

## Sensitivity check and limits

A separate paired injection experiment used ten hash-selected TICs from each of the first 100 batches of the 900,000-target expansion. It applied an empirical TIC 355307957 template to the processed KSPSAP light curves, including a 2.4176-day period, secondary phase 0.503 and secondary-to-primary depth ratio 11/78. Each target retained the same seeded phase at all three depths. The 30-minute integration used 15 substeps. A success required a strong trigger, period agreement within 1% and primary timing within 90 minutes near mid-sector. This differs from the one-hour repeat test.

| Injected primary depth | Successes per 1,000 |
|---|---:|
| 7.8% | 974 |
| 1.0% | 875 |
| 0.3% | 449 |

Eighteen unchanged controls triggered the strong filter. None also satisfied the assigned period and phase. The experiment tested one shape at one period and stopped at the primary stage. It cannot measure sensitivity to the full binary population, later selection losses or the reliability of the 20-object list. The original injection arrays are outside this compact release.
