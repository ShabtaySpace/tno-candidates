# A resonant 3:2 trans-Neptunian object candidate from public DECam images: ESF-002

**Ori Shabtay**, independent researcher. Version 1.0 (1 January 2027).

**Names:** `ESF-002` is our own internal label, not an official Minor Planet Center designation.

Result of an independent archival search of public CTIO Blanco 4 m Dark Energy Camera (DECam, MPC code `W84`) images. **ESF-002 is an unsubmitted archival candidate. It has not yet been submitted to the Minor Planet Center, carries no provisional IAU designation, and this record has not been peer reviewed.**

![Three-opposition DECam ON-OFF verification](figures/fig1_ESF002_3opp_on_off.png)

| Parameter | ESF-002 (Nominal 17-exposure `DE440` fit) |
|---|---|
| Arc / oppositions | 1895.02 days (5.19 years), 3 oppositions (2014–2019) |
| Astrometric residuals (2D / 1D RMS) | 0.1082" / 0.0765" (0.0636" on 16 unblended exposures) |
| Epoch (TDB) | MJD 57353.806053 (2015-11-27.81) |
| Semimajor axis $a$ (barycentric) | 39.3498 ± 0.0027 au ($\sigma_a / a = 0.0069\%$) |
| Eccentricity $e$ | 0.240716 ± 0.000040 |
| Inclination $i$ (J2000 ecliptic) | 17.662281° ± 0.000075° |
| Ascending node $\Omega$ | 236.681754° ± 0.000051° |
| Argument of perihelion $\omega$ | 5.409° ± 0.015° |
| Mean anomaly $M$ | 3.1354° ± 0.0092° |
| Perihelion / aphelion ($q$ / $Q$) | 29.87767 ± 0.00053 au / 48.8219 ± 0.0049 au |
| Barycentric orbital period $P$ | 246.674 ± 0.025 sidereal yr (246.678 ± 0.025 Julian yr) |
| 10 Myr dynamical class (`DE440`, 51 clones) | 3:2 Plutino, non-Kozai (51/51 clones resonant, 100%) |
| Libration amplitude $A_\phi$ | 39.22° nominal (clones 16–50–84%: 37.22° / 38.64° / 40.05°; timestep spread ±1.8°) |
| Minimum Neptune distance (10 Myr) | 18.19 au nominal (17.96 au across all clones) |
| Absolute visual magnitude $H_V$ | 7.70 ± 0.25 mag (no Galactic extinction applied) |
| Quasi-simultaneous surface color | $g - i = +1.66 \pm 0.17$ mag (24.2 hr `g, i, g` sequence; 3.6 hr `i–g` pair) |
| Estimated diameter (typical Plutino albedo 8–12%) | ~110–135 km (111–136 km) |
| Full diameter range (albedo 4–20%) | 86–192 km |
| Temperature at perihelion ($q = 29.88$ au) | ≈ 52 K equilibrium, ≈ 70 K subsolar ($\eta = 1.2$) |

## What it may be

ESF-002 sits in Neptune's 3:2 mean-motion resonance (a Plutino), near perihelion at $r = 30.78$ au in January 2027. Its low libration amplitude ($A_\phi \approx 39^\circ$) places it in the low-amplitude tail of the Plutino population, which constrains smooth versus grainy Neptune migration models. Its red surface color ($g - i = +1.66 \pm 0.17$ mag) is typical of irradiated outer Solar System ices. At ~110–135 km, it lies well below the ~400 km icy roundness limit, so it is expected to be an irregular, non-spherical body. No cometary coma or activity is seen in the DECam point-spread functions.

## What was tested

- **Raw-pixel `ON − OFF` static-sky cancellation across all three oppositions:** Moving point sources of $+13.7\sigma$ (2014 May 8), $+40.8\sigma$ (2015 June 23), and $+16.7\sigma$ (2019 May 13 local / May 14 UTC) appear against blank off-epoch skies ($+0.7\sigma$, $-2.1\sigma$, and $-1.9\sigma$).
- **Clean-exposure sensitivity check:** One 2015 exposure (MJD 57195.18886) sits near a faint field star wing (residual 0.34"). Removing it drops the 2D RMS from 0.1082" to 0.0636" and shifts $a$ by only 0.0027 au ($1.0\sigma$).
- **Leave-one-opposition-out (LOO) blind tests:** Fitting solely to two oppositions and predicting the held-out third opposition blindly across 1–4 year gaps lands within $0.18\sigma$–$2.14\sigma$ of formal covariance uncertainties (2019 held out: 13.70" along-track = $1.80\sigma$, 0.45" cross-track = $1.82\sigma$; 2014 held out: 1.08" / 0.145" = $1.28\sigma / 1.50\sigma$; 2015 held out: 0.10" / 0.074" = $0.18\sigma / 2.14\sigma$).
- **10 Myr `JPL DE440` symplectic integration (51 clones) + timestep sensitivity:** All 51/51 clones remain locked in 3:2 resonance around $180.12^\circ$ with $T_{\mathrm{lib}} \approx 23.2$ kyr and circulating $\omega$ (non-Kozai). Independent 1 Myr runs at $\Delta t = 0.05, 0.10, 0.20, 0.30$ yr stay 7/7 resonant at every step size ($A_\phi = 39.30^\circ$–$42.86^\circ$).
- **Exhaustive 1995–2026 multi-observatory sweep:** Queried CADC SSOIS (842 rows returned), Subaru SMOKA (2000–2025, validated with a 26-frame COSMOS positive control), ESO, MAST (HST/JWST), SkyMapper DR4, Euclid Q1, and Pan-STARRS1 DR1. No clean additional opposition outside 2014–2019 was found.

## Main doubts and limitations

- **Unsubmitted candidate:** ESF-002 has not yet been submitted to the Minor Planet Center and has not undergone formal MPC/ITF cross-matching.
- **Unmeasured rotational light curve:** Only one 24.2 hr quasi-simultaneous `g, i, g` sequence exists (3.6 hr minimum `i–g` separation). The two-exposure 2014 March 29 $r$-band night ($H_r = 7.72$) likely reflects an unmeasured rotational phase offset.
- **Unknown albedo and shape:** Without thermal-infrared or stellar occultation measurements, diameter scales inversely with $\sqrt{p_V}$ (86–192 km for $p_V = 0.04$–$0.20$). The illustrations show a plausible single irregular cratered body, not a measured shape.
- **Excluded marginal archival frames:** Eight DECam 2021 exposures (crowded stars / CCD edges / faint $z$ band) and 41 Pan-STARRS1 2010–2013 single-epoch warps (individual frames below visual detection threshold; linear shift-and-stack only $+5.2\sigma$) were visually audited and intentionally excluded so the orbit rests 100% on visually unambiguous $\ge +13.7\sigma$ detections.

## What is new (checked 1 January 2027)

To our knowledge, there is no earlier public report of ESF-002. Searches conducted on **1 January 2027 UTC** found zero matches in:
- JPL SBDB (live, 10,292 distant TNOs; nearest neighbor differs by $\Delta\Omega \ge 3.59^\circ$)
- IMCCE SkyBoT (live, 120" cones at 2014, 2015, and 2019 epochs)
- Lowell ASTORB (2026-12-26, 9,430 distant TNOs)
- Cerati (2026, `arXiv:2611.14330v6`, 407 orbits) and Giorgi (2026, Zenodo `25157200`, 2,230 orbits)
- Public Zenodo TNO records (83 recent deposits including `25476979`), arXiv `astro-ph.EP`, and GitHub (`skydex`, `OrbitSift`, `Atheon42`)

**Limits of the check:** The direct `minorplanetcenter.net` web endpoint timed out on 1 January 2027; one access-restricted Zenodo record (`25667590`, 26 December 2026) intentionally omits coordinates and designations from its public metadata and could not be checked; private or pending MPC queues cannot be checked.

## Next predicted oppositions (2027–2032)

| Year | Opposition date (UTC) | R.A. (ICRS) | Decl. (ICRS) | $\Delta$ (au) | $1\sigma$ sky error |
|---|---|---|---|---|---|
| 2027 | 2027-06-24 | 273.8191° | $-12.1572°$ | 29.841 | 1.50" |
| 2028 | 2028-06-26 | 276.0756° | $-11.5119°$ | 29.985 | 1.78" |
| 2029 | 2029-06-28 | 278.3283° | $-10.8565°$ | 30.137 | 2.09" |
| 2030 | 2030-07-02 | 280.4971° | $-10.1920°$ | 30.297 | 2.44" |
| 2031 | 2031-07-04 | 282.6875° | $-9.5194°$ | 30.464 | 2.79" |
| 2032 | 2032-07-06 | 284.8199° | $-8.8413°$ | 30.637 | 3.15" |

## Files in this Zenodo record

`README.md`, `candidate.csv`, `id-card-ESF002.png`, `fig1-ESF002-decam-detections.png`, and `illustration-ESF002.png` can be opened directly. `data-and-figures.zip` holds the full data, figures, ADES astrometry, and cryptographic date stamp.

| File | Content |
|---|---|
| `README.md` | This summary |
| `candidate.csv` | Machine-readable table of all orbital, dynamical, and physical parameters |
| `id-card-ESF002.png` | One-page mission-control summary card (includes both the artist's illustration and the real 2014/2015/2019 DECam `ON − OFF` telescope detections) |
| `fig1-ESF002-decam-detections.png` | Full three-opposition raw DECam FITS `ON`, `OFF`, `ON − OFF`, and normalized residual verification grid (2014, 2015, 2019) |
| `illustration-ESF002.png` | Widescreen NASA-style artist's illustration with minimal telemetry overlay (`ILLUSTRATION, NOT A PHOTOGRAPH`) |
| `data-and-figures.zip` | Contains `astrometry/` (17-exposure `W84` ADES PSV & JSON), `fits/` (`DE440` orbit + 6×6 covariance + 10 Myr dynamics + photometry JSONs), `figures/` (Figures 1–4, PDF ID card, clean & labeled illustrations), and `date-stamp/` (`STATEMENT.txt`, OpenTimestamps `.ots` proof, `SHA256SUMS.txt`) |

*Note: A separate draft manuscript is being reviewed privately by the author and is intentionally excluded from this v1.0 data deposit; its SHA-256 fingerprint is recorded inside `date-stamp/STATEMENT.txt`.*

## Use of AI tools

This study was carried out by the author (Ori Shabtay) with AI tools (Gemini, Google). The AI tools wrote and executed archival query, orbit-fitting, symplectic integration, and plotting scripts, cross-checked numerical tables, and drafted text and figures. The author directed the study, defined the verification criteria, visually inspected raw `ON − OFF` cutouts across all oppositions and marginal archives, decided to exclude the noisy Pan-STARRS1 2010–2013 and DECam 2021 epochs, questioned the shape illustration, and takes full responsibility for what is reported. All measurements come from public archival observations.

## Data sources and licence

Archival observations come from the Dark Energy Camera (DECam) on the CTIO Blanco 4 m telescope (NSF NOIRLab Astro Data Archive & NSC DR2, proposals `2014A-0412`, `2014A-0035`, `2013B-0536`, `2015A-0610`, and `2019A-0305`), Pan-STARRS1 DR1, CADC SSOIS, Subaru SMOKA, IMCCE SkyBoT, JPL Solar System Dynamics (`DE440` and SBDB), Lowell ASTORB, and ESA *Gaia*.

The text, tables, and figures in this record are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
