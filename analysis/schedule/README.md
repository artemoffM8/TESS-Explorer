# Spectroscopic windows for TIC 311699919

These are predictions. The design has two separate goals. Opposite inner quadratures make the faint secondary easier to track. Returning to the same inner phase isolates the slower variation of the line separation between A and the candidate C. The latter test depends on identifying the same two line systems on every visit.

## Geometry

We searched all 358 inner quadratures in 2027 for a site at Siding Spring in New South Wales, Australia. Coordinates are from the [NASA PDS entry](https://pds.nasa.gov/ds-view/pds/viewContext.jsp?identifier=urn%3Anasa%3Apds%3Acontext%3Atelescope%3Asiding_spring.aat_3m9&version=1.1) with a representative site height of [1,164 m from ANU](https://rsaa.anu.edu.au/observatories/siding-spring-observatory). Astropy converts the free-fit quadrature times to UTC by iterating the system light-time delay and the observatory-to-barycentre correction separately. The source direction is fixed at the Gaia position. All calculations for the four proposed visits use the displayed UTC minute.

The visibility screen samples a 30-minute interval at five-minute spacing in vacuum. We keep a minimum target altitude of 30 degrees and a maximum solar altitude of −18 degrees. Sixty-eight quadratures pass. Only 2–7 October pass in October. The four examples below keep the star above 37 degrees at the sampled times, the Sun below −24 degrees and the absolute hour angle below 3.72 hours. Site geometry alone does not guarantee access, weather, pointing clearance, an adequate signal-to-noise ratio or separation from D. Recheck the ephemeris and Earth orientation before observing. The future 2028 comparison can trigger Astropy's fallback for polar motion beyond its local prediction table. The schedule does not depend on observing in 2028.

| UTC in 2027 | Short phase | Minimum altitude | Maximum solar altitude | A | Candidate C | A − C |
|---|---:|---:|---:|---:|---:|---:|
| 2 May 13:29 | 0.2500 | 37.7° | −70.9° | −63.0 | −0.4 | −62.6 |
| 3 May 13:56 | 0.7500 | 39.0° | −73.8° | +111.2 | −0.8 | +112.0 |
| 1 July 16:19 | 0.7500 | 37.8° | −56.6° | +122.5 | −13.0 | +135.5 |
| 3 October 10:15 | 0.7501 | 37.5° | −24.4° | +92.6 | +19.4 | +73.1 |

Velocities are barycentric in km/s, positive for recession. The table uses the free joint fit with a shared systemic velocity. The separate coeval illustration in `visits.csv` also gives a predicted velocity for B. There is no secure measurement of B here.

## Predicted change in A − C

Each entry is the second value minus the first in km/s, evaluated at the same two UTC instants for all models.

| Pair | Free joint orbit | Bounded annual orbit | Coeval illustration | Free minus annual, absolute |
|---|---:|---:|---:|---:|
| 3 May to 1 July 2027 | +23.51 | −34.84 | +26.25 | 58.35 |
| 1 July to 3 October 2027 | −62.32 | −13.89 | −70.31 | 48.43 |
| 11 September 2027 to 9 September 2028 | +12.43 | −0.03 | +13.73 | 12.45 |

The model predicts a large July-to-October excursion. The sign of the May-to-July change better separates the two specific predictions. The earlier September pair can still probe repeatability at nearly the same date a year later. The previous timing uses [La Silla](https://www.eso.org/sci/facilities/lasilla/site/aboutls.html) and [Sutherland](https://www.saao.ac.za/astronomers/sutherland/) as illustrative sites. A second geometric example at Sutherland on 7 July and 23 October 2027 yields −75.55 km/s in the free fit and −4.33 km/s in the annual fit. Those South African times do not belong to the Australian schedule.

Moving each midpoint independently on a one-minute grid within ±15 minutes gives a May-to-July range of +23.46 to +23.56 km/s for the free orbit and −34.91 to −34.79 for the annual fit. The July-to-October ranges are −62.37 to −62.27 and −14.02 to −13.77. These ranges address placement of the exposures alone. They exclude orbital parameter errors, line blending and extraction systematics.

The annual fit reached a bound in its original joint fit. We therefore also regress the previously extracted Gaia velocity differences against a constant and sine/cosine pairs at the short period and either 378.28659 or 365.25 days. The two fixed periods predict May-to-July changes of +14.99 and −41.22 km/s using all 35 spectra, and +15.14 and −43.24 using the 22 retained spectra. July to October gives −52.48 and −5.20 for all spectra, and −57.65 and −3.09 for the retained spectra. These sensitivity checks reuse Gaia velocities. They supply no new observational confirmation. A small number of new spectra can test the extrapolations but cannot distinguish every annual systematic with an adjustable phase or amplitude.

## Reproduction

Run `python schedule.py` with NumPy 2.4.6 and Astropy 8.0.3. The reference run used astropy-iers-data 0.2026.12.28.0.32.20. No network request is needed. The supplied `models.json` contains the target direction, the short ephemeris and selected parameters of the profile fits. The supplied `velocities.csv` contains the existing 35 paired velocity estimates. To regenerate these two files from the original study, run `python extract.py /path/to/TESS-Explorer/study`.

- `visible.csv` lists all qualifying Siding Spring midpoints, including alternatives for weather losses.
- `visits.csv` gives the four proposed Siding Spring visits.
- `comparison.csv` gives the reference times and the separate Sutherland illustration.
- `jitter.csv` gives the independent midpoint-shift ranges.
- `changes.csv` compares the predicted shifts. The suffix `ac` means A minus C. The name `best` denotes the illustrative coeval model, `free` the joint fit and `year` the original bounded 365.25-day joint fit. The prefix `clean` specifies the stricter data selection. The `sine` columns are the harmonic sensitivity checks.

All dates are UTC. BTJD is BJD on the TDB scale minus 2,457,000. Differences are evaluated before display rounding.
