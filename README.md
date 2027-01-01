# A resonant 3:2 trans-Neptunian object candidate from public DECam images: ESF-002

**Ori Shabtay**, independent researcher. **Version 1.1** (1 January 2027; supersedes v1.0 [`doi:10.5281/zenodo.25869186`](https://doi.org/10.5281/zenodo.25869186); concept DOI [`doi:10.5281/zenodo.25869185`](https://doi.org/10.5281/zenodo.25869185)).

**Names:** `ESF-002` is the author's internal label, not an official Minor Planet Center designation.

Result of an independent archival search of public CTIO Blanco 4 m Dark Energy Camera (DECam, MPC code `W84`) images. **ESF-002 is an unsubmitted archival candidate. It has not yet been submitted to the Minor Planet Center, carries no provisional IAU designation, and this record has not undergone external journal peer review.**

## Key Verified Parameters (Version 1.1 — Uniform UTC Exposure Midpoints, JPL DE440)

| Parameter | ESF-002 (Nominal 17-exposure DE440 fit) |
|---|---|
| Arc / oppositions | 1895.02 days (5.19 yr), 3 oppositions (2014-03-29 to 2019-06-06 UTC) |
| Astrometric residuals (2D / 1D RMS) | `0.1046"` / `0.0740"` (`0.0602"` 2D RMS excluding low-throughput row 12) |
| Out-of-fit validation frame (2015-06-24 UTC) | `0.085"` offset (`-0.016"`, `+0.083"`; `±0.012"` formal centroid error) |
| Leave-one-opposition-out (`D²/dof`) | `0.47–1.28` across complete seasons (`0.25` in 2015 excluding row 12) |
| Common reference epoch (UTC / TDB) | MJD `57353.806424` UTC / MJD `57353.807213` TDB |
| Semimajor axis `a` (barycentric) | `39.3489 ± 0.0027 au` |
| Eccentricity `e` | `0.240700 ± 0.000039` |
| Inclination `i` (J2000 ecliptic) | `17.662272° ± 0.000076°` |
| Ascending node `Ω` | `236.681759° ± 0.000052°` |
| Argument of perihelion `ω` | `5.411° ± 0.015°` |
| Mean anomaly `M` | `3.1344° ± 0.0092°` |
| Perihelion `q` / Aphelion `Q` | `29.87758 ± 0.00052 au` / `48.8202 ± 0.0048 au` |
| Osculating barycentric Keplerian period `P` | `246.665 ± 0.025` sidereal yr (`246.670` Julian yr) |
| 10-Myr dynamics (1 nom. + 50 draws, DE440) | `51/51` locked in Neptune's 3:2 resonance; sampled `A_dev = 41.23°` (`39.8°–42.5°` 16–84%), sampled `min d_Nep = 18.08 au` (`17.89 au` all 51) |
| 30-Myr secular check (1 nom. + 4 draws) | `5/5` resonant; all 5 circulate retrograde in continuously unwrapped `ω` (`-5.60` to `-2.92` turns; non-Kozai over 30 Myr) |
| Short-baseline optical color (24.2 hr, 2019) | `g − i = +1.66 ± 0.20 mag` (`±0.13` formal + `±0.15` rotational allowance) |
| Absolute magnitude `H_V` (two scenarios) | `8.00 ± 0.23 mag` (Lupton/Jester `g, r` transform) · `7.70 ± 0.25 mag` (illustrative `g, i / VR`) |
| Conditional equivalent diameter (`p_V = 8–12%`) | `87–131 km` (`H_V = 8.00 ± 0.23`) · `111–136 km` fixed / `99–152 km` (`H_V = 7.70 ± 0.25`); broad `p_V = 4–20%`: `67–215 km` |
| Next opposition (CTIO, 2027-06-24 00:00 UTC) | RA `273.81924°`, Dec `-12.15713°`, unit-Mahalanobis (`39.35%`) ellipse `1.75" × 0.135"`, `68.3%` contour `2.65" × 0.205"` (`PA = 73.5°`) |

## What Changed from Version 1.0 to Version 1.1

Version 1.1 incorporates five rounds of author-commissioned AI-assisted technical review (`Codex/Astra`) and primary-source NOIRLab/MPC audits:
- **Uniform UTC exposure midpoints:** Shifted all 13 NSC DR2 rows from shutter start (`MJD-OBS`) to verified UTC exposure midpoints (and corrected rows 8–9 duration from 90 s to 40 s), reducing 17-exposure 2D RMS from `0.1082"` to `0.1046"` (`0.0602"` excluding low-throughput row 12) and improving every held-out LOO season.
- **Common-epoch orbit comparison & covariances:** Propagated both the 17-exposure fit and 16-exposure sensitivity refit (excluding row 12) to the exact same epoch (`MJD 57353.806424 UTC / 57353.807213 TDB`), closing the earlier v1.0 epoch-difference discrepancy.
- **MPC-compliant multi-block ADES (`XML` & `PSV`, `XSD_PASS`):** Grouped observations into 7 `obsBlock` contexts carrying verified human observers from all 17 archived `HDU0` parent FITS headers, set `astCat = Gaia2` (13 NSC DR2) and `UNK` (4 DAD DR2 `PLVER=V3.7` whose parent headers omit an astrometric catalog keyword), retained non-deprecated `VR` on rows 8–9, and omitted optional `mag`/`band` on the 11 DECam natural `g, r, i` rows (deprecated in the `2026-12-16` MPC table) and 4 aggregate DAD rows.
- **Galilean COM-consistent 10-Myr & 30-Myr dynamics:** Applied the reduced 5-body center-of-mass shift consistently to massive bodies and test particles, bundled `symplectic_10myr.c` plus 10-Myr and 30-Myr NPZ arrays, and verified fourth-order energy scaling (log–log slope `3.94`).
- **Calibrated pixel audit & traceable photometry:** Added Figure 2 auditing row 12 (`MAGZERO=30.19`, `~14.4%` throughput, blank OFF sky `-0.2σ`, weakening an earlier blend hypothesis) and out-of-fit validation row 19 (`0.085"` offset), propagated real NSC DR2 `magerr_auto` uncertainties (`g − i = +1.66 ± 0.20`), and separated Lupton/Jester `(g, r) → V` (`8.00 ± 0.23`) from illustrative `(g, i)/VR` (`7.70 ± 0.25`).
- **Portable output-verification suite:** Bundled `verify_release.py` and `SHA256SUMS_zip_contents.txt` inside `data-and-figures.zip` (8/8 checks passing standalone).

## Main Doubts and Limitations

- **Unsubmitted to MPC / Formal Novelty Pending:** ESF-002 has not yet been submitted to the Minor Planet Center, so private pending queues and the MPC Isolated Tracklet File have not been checked externally. Five-element orbital screening (`a, e, i, Ω, ω`) in JPL SBDB and Lowell ASTORB plus `120"` IMCCE SkyBoT cones returned zero matches on 1 January 2027, while `minorplanetcenter.net` timed out and access-restricted Zenodo records (`25667590`, `25760538`) withhold public coordinates.
- **Physical properties unmeasured:** Rotational light curve, geometric albedo, and physical shape remain unmeasured; diameter envelopes are conditional on assumed Plutino albedos (`8–12%` typical; `4–20%` broad).
- **Pipeline completeness & excluded epochs:** Exploratory search tile denominators were not archived, so no calibrated survey completeness or empirical false-linkage probability is claimed. Marginal archival frames from DECam 2021 and Pan-STARRS1 2010–2013 remain visually audited and excluded.

## Files in This Record

- `README.md` — this summary and change log.
- `candidate.csv` — single-row machine-readable parameter table (Version 1.1).
- `ESF002_Identity_Card.png` — mission-control summary card (artist's illustration clearly labeled + real DECam detections + updated v1.1 orbital/dynamical/photometric telemetry).
- `ESF002_NASA_Illustration_labeled.png` — artist's illustration with updated v1.1 telemetry (explicitly marked `ILLUSTRATION, NOT A PHOTOGRAPH`).
- `fig1-ESF002-decam-detections.png` — UTC-standardized three-opposition calibrated DECam `ON − OFF` verification grid.
- `data-and-figures.zip` — standalone verifiable research archive containing `verify_release.py`, `SHA256SUMS_zip_contents.txt`, multi-block ADES XML/PSV (`XML SHA-256: 2df2e392f0de6df5b4c5bed22065ef14d03aaf8c86d917629ad96e0a7b1feefa`), `submit.xsd`, 20-row exposure manifest, all 24 archived parent FITS headers, FITS cutouts, orbit/LOO/GLS/photometry/dynamics JSONs, `symplectic_10myr.c`, 10/30-Myr NPZ arrays, novelty logs, all publication figures, and a fresh v1.1 OpenTimestamps Bitcoin date-stamp (`STATEMENT_v1p1.txt` + `.ots`).

## Use of AI Tools

The human author (Ori Shabtay) directed the project, defined verification criteria, visually inspected all raw cutouts and marginal frames, commissioned five rounds of AI-assisted technical checks (`Codex/Astra`), decided what is excluded and reported, and takes full responsibility for all content. AI tools (`Gemini`, Google) wrote and executed archival query, orbit-fitting, symplectic integration, validation, and plotting scripts and assisted in drafting. Author-commissioned AI checks do not constitute external journal peer review or MPC validation. All observations come from public archives.

## Data Sources and Licence

Based on public archival observations from DECam on the CTIO Blanco 4 m telescope, NSF NOIRLab (programs `2014A-0412`, `2014A-0035`, `2013B-0536`, `2015A-0610`, and `2019A-0305`), retrieved via the NOIRLab Astro Data Archive, NSC DR2, and DAD DR2, plus Pan-STARRS1 DR1, CADC SSOIS, Subaru SMOKA, IMCCE SkyBoT, JPL DE440 & SBDB, Lowell ASTORB, and ESA Gaia. Text, tables, and figures are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
