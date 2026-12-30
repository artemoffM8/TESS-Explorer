# Reproducing a result or proposing a change

For a discrepant signal include the TIC as an integer string, both sectors, the data product and release, the command, and the measured and expected values with units. Give the Python version and numerical package versions. A small public archive URL and digest are preferable to an entire FITS archive. Keep credentials and signed archive links out of reports.

For changes to the reader run `python -S -m unittest discover -s tests -v` and `python tools/legacy/review.py`. Check the atlas in English and Russian, including missing maps. Changes to the numerical code should also pass `python -m unittest -v survey.test_survey`, `python -m survey --check` and `python study/reproduce.py --mode timing` in the reference environment. Explain changes to selection counts and quantitative expectations. Keep reference data separate from fitted inputs.

The survey is exploratory. A candidate report should distinguish published catalogue entries, new measurements, assumptions and unresolved alternatives. Include the effects of blending and sampling. A prediction on future observations should be dated and tied to a specific ephemeris. Avoid assigning a discovery or a bound orbit from a catalogue crossmatch alone.

Run `python reproduce.py` for changes to the population analysis and `python reproduce.py --spectra` for updates to per-epoch velocities. Report the observed counts and the changes to the expected counts separately.

The original code uses the [MIT license](LICENSE). Original content, figures and derived tables use [CC BY 4.0](LICENSE-content.md). Keep [the upstream credits](docs/DATA.md) intact and identify third-party material in proposed changes.
