# Data provenance for TIC 311699919

The reduced case study uses public observations of two resolved Gaia sources. The archive snapshots for the analysis were collected on **29–30 December 2026 UTC**. The dates describe retrieval. The observations span earlier epochs. The [source notes](../docs/DATA.md) extend coverage to the 20-system analysis.

| Label | TIC | Gaia DR4 source ID | 2MASS designation |
|---|---:|---|---|
| ABC | 311699919 | `5776922950917344640` | J17262797−7749552 |
| D | 311699918 | `5776922950918241664` | J17262888−7749529 |

The visual pair is HLN 42, WDS 17264−7750. ABC is also CPD−77 1246 and TYC 9448-1702-1. The short-period eclipsing binary was reported by [Kahraman Aliçavuş et al. (2023)](https://doi.org/10.1093/mnras/stad1898). Gaia DR4 lists separate spectroscopic and astrometric solutions for ABC.

## What the calculation reads

| Source | Local starting point | Selection or limitation |
|---|---|---|
| NASA TESS, MAST | [Coverage](input/coverage.csv), [seed](input/seeds.csv), [events](input/events.csv), [sector timings](input/oc.csv), [folded light curve](input/fold.csv) | Seven usable sectors, four seasons. The timing fits start after aperture extraction and eclipse measurement. |
| ESA Gaia DR4, DPAC | [Catalogue pair](input/pair.csv), [orbits](input/orbits.csv), [along-scan transits](refit/input/al_transits.csv), [velocity geometry](refit/input/rvs_geometry.csv) | 81 ABC transits in the non-single-star astrometric fit. D has its own 91-transit series. Resolved-pair fits can impose a common parallax. |
| Gaia DR4 RVS | `refit/spectra/observations.npz`, `dcheck/observations.npz` | 35 ABC and 39 D spectra with epoch metadata. The catalogued velocities and fitted line profiles share data. |
| Gaia DR4 image windows | `dcheck/images.npz`, `review/windows.npz` | Along-scan projections and matched two-dimensional CCD samples. The two diagnostics reuse exposures. |
| IRSA 2MASS and MIST | [2MASS rows](input/twomass.csv), `input/mist.npz`, `input/bessell.npz`, [initial fits](input/isochrones.csv) | Both 2MASS rows carry `cc_flg=ccc`. Stellar fits also depend on a common distance, age, abundance and extinction. |
| Earlier reductions | [Joint solution](input/joint.csv), `input/joint.npz`, [parameter summary](input/joint_params.csv), [candidate epochs](input/quadratures.csv) | Stored starting values, covariance and observing times. The grid calculation uses the saved covariance. The observing times are predictions. |
| Historical catalogues and photometry | [Hwang row](input/hwang.tsv), `input/field/`, `south/raw/`, [external tables](external/) | Context and sensitivity checks. Several older surveys blend the pair. |

The [spectral archive](../analysis/control/data/raw/) contains Gaia FITS data for the 20 targets. The original TESS pixel cubes, complete mission archives, full stellar-model tarball and historical photometric streams are outside this replay. Data-use and attribution conditions follow each provider.

## TESS measurements

[MAST](https://archive.stsci.edu/missions-and-data/tess) hosts the NASA TESS observations. The MIT [Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) light curves ([dataset DOI](https://doi.org/10.17909/t9-r086-e880)) provided the initial period and timing cross-checks in sectors 12, 13, 39 and 66. The [extended check](../analysis/control/late.py) adds sectors 100, 101 and 102. The [survey example](../survey/README.md) shows the earlier two-sector search. Its coarse period differs from the later fit.

The eclipse measurements use 9 × 9 pixel full-frame image cutouts from [TESScut](https://mast.stsci.edu/tesscut/) ([Brasseur et al. 2019](https://ui.adsabs.harvard.edu/abs/2019ascl.soft05007B/abstract)). The [sector 12 request](https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=261.616696884&dec=-77.8320145966&y=9&x=9&units=px&sector=12) shows the extraction centre and dimensions. Change the sector number to 13, 39, 66, 100, 101 or 102 for the other usable visits. Sector 93 was off the active CCD. Summing `n` only for rows with `status=ok` in coverage.csv gives 48,714 cadences.

The upstream extraction kept finite, quality-zero samples. A median background outside 4.1 pixels was subtracted before measuring Gaussian-weighted flux and two comparison apertures. The time correction replaced the reference-direction correction with one computed from [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) TESS vectors, target −95, centre 500@0, two-hour spacing in the ICRF. Symmetric eclipse templates with an exposure-duration correction produced 161 candidate timing measurements. The single rejected row is secondary cycle 868 in sector 102. Its depth-to-scatter ratio was 3.23, below the 3.5 cut. The 160 accepted shifts were summarised by sector and eclipse type. In [oc.csv](input/oc.csv), `delta_s` is the median shift from the seed ephemeris and `oc_s` is the residual after linear detrending. For timing, use the stored BTJD values on the TDB scale. Applying the barycentric correction again would double count it.

## Gaia data products

The [Gaia Archive](https://gea.esac.esa.int/archive/) provides the catalogue and epoch products. The working tables use `gaiadr4.gaia_source`, [nss_two_body_orbit](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html) and [nss_resolved_pair](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_resolved_pair.html). The original query strings and SHA-256 values for the [orbit query](input/gaia/nss_two_body_orbit_0.json) and [pair query](input/gaia/nss_resolved_pair_0.json) include other targets from the upstream candidate sample. Use the exact source identifiers above to select this system.

- **Astrometry.** [EPOCH_ASTROMETRY](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), EPOCH_FLAGS_NSS and EPOCH_PHOTOMETRY supply positions, quality masks and flux checks. The D request is recorded in [neighbor.json](dcheck/neighbor.json). Catalogue orbital times in TCB and fitted epochs in BTJD require different conventions.
- **Spectroscopy.** [RVS epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html) were matched to EPOCH_PARAMETERS_RVS_SINGLE by transit ID. [ABC metadata](refit/spectra/parameters.json) and [D metadata](dcheck/parameters.json) include retrieval URLs and checksums. The strict ABC sample has 22 exposures after screening flags and requiring a projected cross-scan separation above 1.77 arcsec. A flags-only cut in the single-lined test retains 23. The D flags-only subset has 28.
- **Image shape.** [EPOCH_IMAGE](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) provided paired AF2–AF9 windows. [Source hashes](review/sources.json) refer to the public CSV responses before selection. The principal comparison uses 604 paired CCD widths in 77 transits. D and ABC have different colours and exposure modes.
- **Earlier releases.** The field comparisons use CDS VizieR [DR1](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/337), [DR2](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/345) and [DR3](https://cdsarc.cds.unistra.fr/viz-bin/cat/I/355) cones of radius 8 arcsec around 261.6166862°, −77.8320737°. The DR3 control field uses the same centre, a 1° radius and G < 15. Release epochs overlap. The field count has no direct false-alarm interpretation.

## Stellar models and resolved-pair measurements

[MIST v1.2](https://mist.science/model_grids.html) supplied the rotating solar-scaled [UBVRIplus grid](https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.4_UBVRIplus.txz) with initial rotation fraction 0.4. The retained grid contains 59,971 rows at 63 ages and five [Fe/H] values from −0.75 to +0.25 in 0.25 dex steps. [mist_sources.csv](input/mist_sources.csv) records the archive and member hashes. [extend.py](extend.py) documents the column selection and cuts. Given a local copy at `study/downloads/MIST.txz`, it checks the first 15 columns against the existing grid and regenerates the Bessell I column. This optional step is separate from the offline replay. See the [MIST references](https://mist.science/references.html), including [Dotter (2016)](https://doi.org/10.3847/0067-0049/222/1/8) and [Choi et al. (2016)](https://doi.org/10.3847/0004-637X/823/2/102).

[IRSA 2MASS](https://irsa.ipac.caltech.edu/Missions/2mass.html) Point Source Catalog `fp_psc` supplied J, H and Kₛ in a 9 arcsec cone. The [WDS record](https://vizier.cfa.harvard.edu/viz-bin/VizieR-5?-source=B/wds/wds&WDS=17264-7750) and [Hwang et al. catalogue](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/512/3383) record the visual pair. Hwang row 1694343 uses EDR3 and gives a different projected separation from the DR4 calculation. [Tokovinin et al. (2022), Table 2](https://doi.org/10.3847/1538-3881/ac78e7) gives an I-band contrast at one epoch, with a flag for measurement from the long-exposure image. The [SOAR query](south/raw/soar_2021.json) records the VizieR selection.

## Historical checks retained as summaries

The [profile](external/profile.csv) and [period scan](external/scan.csv) tables preserve earlier timing comparisons. Rows labelled `external` combine the three streams below. Combined rows also use TESS. These comparisons borrow eclipse shapes and an initial short-period ephemeris from earlier work. The upstream analysis did not obtain a robust independent choice between an annual signal and the candidate outer period.

- [ASAS-3 V](https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?172628-7749.9,asas3) used 539 selected measurements from the principal field. The two nearby archive names returned duplicate data. The HJD time scale was treated as UTC before conversion.
- [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/docs/citation.html) used public star ID 120521302 and local comparison stars. Camera zero points and common-frame offsets were removed. See [Shappee et al. (2014)](https://doi.org/10.1088/0004-637X/788/1/48) and [Kochanek et al. (2017)](https://doi.org/10.1088/1538-3873/aa80d9).
- [IRSA WISE and NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_1c.html) used W1 and W2 single exposures from `allsky_4band_p1bs_psd`, `allsky_3band_p1bs_psd` and `neowiser_p1bs_psd` with [epoch corrections](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/faq.html).

The other files in `external/` preserve earlier TESS aperture and Gaia astrometric controls. The [CfA echelle query](https://oirsa.cfa.harvard.edu/echelle/echelle_public.ssap.q/ssa/ssap.xml?REQUEST=queryData&POS=261.6166862,-77.8320737&SIZE=0.02) is an archive coverage check. It contributes no independent velocity measurement.
