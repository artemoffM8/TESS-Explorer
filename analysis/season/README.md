# TIC 311699919 · seasonal sensitivity of the timing test

With NumPy installed, run the following check in this directory.

    python -B season_check.py > rerun.csv

Compare rerun.csv with seasons.csv. The script reads only oc.csv, blind_velocities.csv and orbits.csv in ../tests/input. It checks full-sample scores for both types of minima.

Within each eclipse series, the first row for each RV sample uses all four seasons. Each subsequent row removes one entire season and repeats leave-one-season-out prediction on the three that remain. The circular light-time curves are inferred from the same velocities at both trial periods. Only a linear timing ephemeris is fitted within each training fold. We average the mean squared errors of the held-out seasons with equal weights and report the square root in seconds. Columns rms_catalogue_s and rms_year_s refer to 378.29 days (rounded) and 365.25 days. The two velocity samples use all 35 spectra and the 22 retained by the stricter cut.

Most of the contrast between periods disappears without sectors 100–102. Four sector medians then remain, and the smallest training fold contains only two points for two ephemeris parameters. This retrospective diagnostic keeps the existing templates and extracted measurements fixed. It cannot verify spacecraft time stamps, quantify detection significance or establish a triple system.
