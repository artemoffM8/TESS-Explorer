# TESS Explorer

**Do Gaia orbits predict when TESS eclipses arrive?** Inspect 5,649 repeated dimming signals, reproduce a comparison of 20 selected systems, and examine why two different periods can predict the eclipses of TIC 311699919.

[Research paper](manuscript/preprint.pdf) · [Русская статья](manuscript/article.ru.html) · [Руководство на русском](README.ru.md) · [Data and credits](docs/DATA.md)

![Primary eclipse prediction error and radial velocity residuals for TIC 311699919](docs/periods.png)

At 681.2 days the eclipse prediction error is small, but the radial velocities have much larger residuals than at the Gaia period of 378.29 days. The two measurements answer different questions.

## Explore the observations

Download the source tree and open [docs/atlas.html](docs/atlas.html) in a browser. The English and Russian atlas works offline. Search by TIC number, compare dimming events across sectors, inspect the difference image and export individual targets or a filtered table.

The Python 3.11+ standard library is enough for the following commands at the repository root.

~~~sh
python3 -B reproduce.py --check
python3 -B -m tess_explorer show 311699919
python3 -B -m tess_explorer export --group review > review.csv
python3 -B -m tess_explorer atlas atlas.html
~~~

## Read the results

| Comparison | Observed | Mean after rotating the Gaia phase |
|---|---:|---:|
| Distant sinusoidal phases plus a better seasonal forecast | 15 of 20 | 5.68 |
| All sinusoidal phases plus a better seasonal forecast | 9 of 20 | 1.22 |
| Distant phases after omitting the two search sectors in eligible targets, continuous comparison | 10 of 14 | 3.91 |

The first two rows use 32,768 rotations per target. A separate test shifts the full eccentric orbit and compares predictions for withheld seasons. Five of 20 targets meet its 5% threshold and improve on a linear ephemeris. These checks condition on previously selected targets and shared timing templates. They do not measure the false-discovery rate of the million-target search.

For TIC 311699919, 35 Gaia epoch spectra predict the primary eclipse times with a seasonal RMS of 48.0 s at 378.29 days and 262.5 s at 365.25 days for circular models. The difference shrinks to 44.0 versus 48.5 s without the final season. Line assignment and timing remain material limitations. The third component is a candidate.

| Resource | What it contains |
|---|---|
| [Supplementary tables](docs/tables.md) | Data dictionary for 24 tables and a [script](tools/supplement.py) to package them |
| [Twenty-system comparison](analysis/control/results/comparison.csv) | One row per system, timing and velocity tests |
| [Phase calibration](analysis/control/results/calibration.csv) | Phase ranges, actual yields and expectations |
| [Checks on sample selection](analysis/audit/README.md) | Continuous phases, previously reported systems and omitted sectors |
| [QLP and TESScut comparison](analysis/control/results/qlp_test.csv) | Primary timings for 62 shared eclipses |
| [Spectroscopic forecasts](analysis/schedule/README.md) | Prospective dates, velocities and observing assumptions |
| [Survey selection](docs/full-survey.md) | How the original search led to this list |
| [LaTeX source](manuscript/main.tex) | English manuscript and [build notes](manuscript/README.md) |

## Reproduce the analysis

Use a fresh writable copy. The calculations update local result tables. After installing the pinned packages, the analyses run offline.

~~~sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -B -m unittest discover -s tests -v
python -B reproduce.py
~~~

Use `python -B reproduce.py --spectra` to re-extract velocities from the 779 Gaia spectra. The [reproduction guide](docs/REPRODUCING.md) explains the input manifests and optional case-study analyses. The archive includes the repeat catalogue and derived eclipse measurements. A full rerun from one million raw TESS light curves is outside this distribution.

## Citation and reuse

**artemoffM8 (2026).** *Testing Gaia orbital phases with TESS eclipse timings in 20 selected systems*. Research preprint and TESS Explorer 0.6.0. See [CITATION.cff](CITATION.cff) for software citation metadata.

The original software is under [MIT](LICENSE). The manuscript, original illustrations and the author's derived scientific contributions use [CC BY 4.0](LICENSE-content.md). Preserve the [archive and third-party credits](docs/DATA.md). OpenAI Codex assisted with scripts, calculations, graphics and drafting. This preprint has not been peer reviewed.
