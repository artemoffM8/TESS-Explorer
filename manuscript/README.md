# Manuscript and interactive companion

**artemoffM8 (2026).** *Testing Gaia orbital phases with TESS eclipse timings in 20 selected systems*. Preprint version 1.0, accompanying TESS Explorer 0.6.0.

Read [the English manuscript](preprint.pdf) or open the [Russian companion](article.ru.html) locally. The Russian text is an interactive adaptation of the study. Use the English manuscript for table and section numbers.

## Build the English paper

The LaTeX source includes the vector plots, two generated tabular inputs and the bibliography. From the repository root, run

~~~sh
tectonic -X compile manuscript/main.tex
~~~

Tectonic 0.17.0 was used. The first compilation may download TeX packages. The output is `manuscript/main.pdf`. The two tabular inputs must be present in their source directory along with `refs.bib` and `figures/`. The standalone source bundle can also be compiled by running `tectonic -X compile main.tex` beside these files.

## Regenerate the graphics and the 20-row tables

Use a working copy of the full software distribution. From its root, after the [scientific replay](../docs/REPRODUCING.md), run

~~~sh
python -m pip install reportlab==4.4.10
python -B manuscript/figures.py
tectonic -X compile manuscript/main.tex
~~~

| Output | Source under the analysis directory |
|---|---|
| Figure 1 | control/results/calibration.csv |
| Figure 2 | control/data/phase/TESS-20-OC.csv and control/results/timing20.csv |
| Figure 3 and measurements for Table 5 | tests/results/sectors.csv |
| Figure 4 | control/results/scan.csv and periods.csv |
| Figure 5 | control/results/late_frames.csv |
| Tables 2 and 4 | control/results/timing20.csv and full20.csv |

The other small tables and text are typeset directly in [main.tex](main.tex). Changes to the analysis require editorial checks of these values and the separate HTML companion. The [data credits](../docs/DATA.md) and [rights statement](../LICENSE-content.md) apply.
