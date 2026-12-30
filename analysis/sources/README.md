# Reference and catalogue audit for TIC 311699919

Checked 30 December 2026 UTC.

## Bibliographic records for the original case study

[The reference table](references.csv) records 26 citations retained from an earlier 27-entry case-study bibliography. Its index refers to that source audit only. All 27 DOI metadata requests returned HTTP 200 from Crossref (14) or DataCite (13). We compared the registered DOI, normalized title, first author or collaboration and year, plus journal, volume and page or article identifier where applicable. These checks cover registry metadata. They do not establish priority, confirm the scientific claims or test access to every full text.

* The [520-system record](https://doi.org/10.5281/zenodo.25149326) and [Roberts v6](https://doi.org/10.5281/zenodo.25668010) both carry the DataCite relation IsVersionOf to [one concept](https://doi.org/10.5281/zenodo.25131254). Cite v6 once and identify the earlier release when discussing its sample.
* [Holden 1974](https://api.crossref.org/works/10.1086/129696) is PASP 86, 907. This supersedes an earlier metadata search that returned a similarly titled 1978 paper. The compiled citation was already correct.
* [Ricker et al.](https://experts.azregents.edu/en/publications/transiting-exoplanet-survey-satellite/) is cited by its 2015 issue, volume 1, article 014003. [Crossref](https://api.crossref.org/works/10.1117/1.jatis.1.1.014003) lists the earlier publication date of 24 October 2014 and pages 1–10.

## Gaia catalogue

A fresh [ESA TAP](https://gea.esac.esa.int/tap-server/tap/sync) POST returned [both rows and 13 requested columns](esa_latest.csv). All values match the archived response, including empty cells. The broad query intermittently returned HTTP 503. The successful restricted query used ADQL with CSV output.

```sql
SELECT source_id, solution_id, solution_type, period, period_error,
       eccentricity, arg_periastron, inclination, t_periastron,
       pos_ascending_node, semi_major_axis, center_of_mass_velocity,
       semi_amplitude_primary
FROM gaiadr4.nss_two_body_orbit
WHERE source_id = 5776922950917344640
```

[Selected parameters and formal errors](orbits.csv) come from the original response in `analysis/control/data/raw/nss_two_body_orbit_0.gz`, requested at 2026-12-29T21:33:36Z. The decompressed 50,942 bytes reproduce the recorded SHA-256 `691740808a05820e25333b8a858528aec2b76a9171a2e040fa484a49afdcb3d8`. Every populated field in those two catalogue rows matches its counterpart in `study/input/nss_inner.csv` or `study/input/orbits.csv`. Import source and solution IDs as text to preserve their digits.

| Catalogue solution | Period (TCB days) | Formal error (days) | Eccentricity |
|---|---:|---:|---:|
| SB1 | 2.037848663629055 | 0.000039858398 | 0.043589 |
| Orbital | 378.2865922811688 | 1.0511698 | 0.159793 |

Both rows use source ID `5776922950917344640` and solution ID `4329405996008423489`. The latter identifies the catalogue processing solution. The two rows describe separate fits, so the shared IDs alone cannot demonstrate physical association. The orbital period used for the TDB timing test is 378.2865864157604 days after scaling by 1 − 1.550519768 × 10⁻⁸. Angular elements are in degrees, astrometric scales in mas and velocities in km/s. The catalogue periastron times are offsets in days from JD 2457936.875 TCB.


## Two denominators in Roberts

The numerical statements were checked against the three files below. The Zenodo file checksums matched the downloaded documents. Page references count from the first PDF page.

| Release | Where to check | Denominator and interpretation |
|---|---|---|
| [Version 2](https://doi.org/10.5281/zenodo.25149326) | Abstract and Section 4.2, pp. 1 and 10 | Shifted phases passed 1,055 of 33,102 trials (3.19%). Mismatched orbits passed 2,242 of 55,170 (4.06%). Applying these rates to the 1,839 testable objects gives approximately 59–75 chance selections among 520 candidates (11–14%). For the 115 stability-screened candidates the estimate was 6–10 (5–9%). |
| [Version 6, main paper](https://zenodo.org/records/25668010/files/Triples_merged_1_main_paper.pdf?download=1) | p. 4, TESS row | The revised list contains 545 candidates. About 22 chance matches are expected, an estimated 4.1% with a 95% resampling range of 3.0–5.3%. The synthetic light curve checks suggest closer to 6%. |
| [Version 6, technical supplement](https://zenodo.org/records/25668010/files/Triples_merged_2_technical_supplement.pdf?download=1) | pp. 2 and 16 | In the approximate selection, 22.6 expected matches relative to 554 passing at the Gaia phase yields 4.1%. This rate applied to the final list gives about 22 of 545. A wider range of control phases yields a different estimate. |

The old control pass fractions and the revised catalogue share use different denominators. These figures cannot be used as posterior probabilities for TIC 311699919. Our own thresholds, selection, timing data and test statistics differ from those releases.
