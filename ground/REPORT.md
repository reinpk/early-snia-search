# FINAL RESULT — Early ground-based Type Ia search, 2013/14-2026

Report date: 2026-12-28 (MT).

This section is the final result. The pipeline has attempted every full-archive candidate. The full 2013/14-2026 ground archive is completely reduced.

## Coverage

The extended candidate list has 406 full-archive candidates. There are 343 DECam candidates and 63 Subaru HSC candidates.

All 406 candidates have a result row on disk.

- DECam: 343 of 343 candidates have a row in `results/decam_batch_photometry_summary.csv`.
- Subaru HSC full archive: 63 of 63 candidates have rows in `results/hsc_fullarchive_photometry_summary.csv`.
- The earlier 2020-2026 ZTF, DECam, and HSC results remain in `results/master_photometry_summary.csv`.

Not every candidate has usable photometry.

- DECam `NO_VALID_DATA`: 103 targets. Most of these are geometric misses: no active CCD hit, or the source is on a CCD edge or chip gap.
- Subaru HSC failed or no valid data: 13 targets. These are zero-point or cutout failures, failed astrometry, missing templates, or an off-CCD position.
- Usable DECam photometry: 240 targets.
- Usable HSC full-archive photometry: 50 targets.

The pipeline has attempted every candidate. Some targets have no usable measurement because the public frames do not cover the source or do not support photometry.

## Strict early detections

The search cuts are rest-frame age < 2 days and M_V > -13.

The earlier 2020-2026 search found 2 new unreported strict ZTF detections: SN 2021qvv and SN 2026afco.

The full-archive DECam reduction flags 3 additional strict early detections. All 3 use a cross-survey template. Each has the caveat `cross_survey_color_term`.

| Target | Distance (Mpc) | Band | Mode | MJD | Rest age vs t_fl (d) | Days vs discovery | SNR | m_AB | M_V | Caveat |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| SN 2013bz | 64.98 | r | 6 h stack | 56400.175 | +1.87 | -3.10 | 22.15 | 21.301 | -12.856 | cross-survey color term; first-light time is the discovery-minus-5-day proxy |
| SN 2022tvz | 101.58 | i | 2 h stack | 59825.126 | +1.34 | -6.73 | 9.57 | 22.104 | -12.977 | cross-survey color term |
| SN 2021kvm | 100.99 | i | single | 59327.277 | +0.26 | -7.18 | 6.91 | 22.671 | -12.769 | cross-survey color term |

These 3 rows pass the pipeline cuts. SN 2013bz has a published photometric study (Tiwari et al. 2023). The age of SN 2013bz depends on a proxy first-light time.

If the 2 earlier ZTF strict detections are counted with these 3 DECam rows, the pipeline strict count is 5.

## Novelty check of the 3 DECam strict detections

We checked TNS, WISeREP, the Rochester list, arXiv, INSPIRE full text and Crossref for the 3 DECam strict detections. We found no published or public report of a detection at or before the DECam epoch for SN 2013bz, SN 2022tvz or SN 2021kvm. All 3 appear to be new, unreported early DECam detections.

Tiwari et al. (2023) started photometry of SN 2013bz on 2013-05-02, after maximum, and the CSP papers list only later spectra, so the published studies do not report the DECam detections on MJD 56399-56400.

ZTF detected SN 2022tvz on MJD 59827.263, 2.14 days after the DECam stack, and the ZTF and ATLAS non-detections near the DECam epoch have limits near 19.7-20.4, much shallower than our i = 22.10.

The ZTF non-detection of SN 2021kvm at MJD 59328.354 has a limit of g = 19.38, much shallower than our i = 22.67, and the Pan-STARRS report from 2018 is not related to the 2021 supernova.

This check cannot include NASA ADS full-text search or the text of CBET 3507, so we describe the result as 'appears unreported'.

The Subaru HSC full-archive reduction has 0 strict early detections. The earlier HSC batch also has 0 strict early detections.

## Near-misses and brighter detections

DECam class `EARLY_BRIGHT_NEARMISS`: 129 targets. This class is broader than a near-miss at M_V = -13.

- 85 of these detections are before the estimated first light.
- 43 are at rest-frame age 0 to 2 days and are brighter than M_V = -13.
- The closest early DECam detections to M_V = -13 are SN 2025muf (age 0.78 d, M_V = -13.55, SNR 11.2, g) and SN 2022sai (age 0.96 d, M_V = -13.99, SNR 8.6, i).
- 1 detection is after age 2 days.

Subaru HSC full archive, by target:

- Early bright detections: 6 targets. All are brighter than M_V = -13.
- Pre-first-light bright detections only: 3 targets.
- Detections after age 2 days only: 8 targets.

Earlier HSC batch near-misses remain SN 2021sve (HSC-g, age +1.06 d, M_V = -13.71, SNR 14.1) and SN 2021dlb (HSC-r2, age +0.20 d, M_V = -13.73, SNR 50.2).

Cross-survey HSC detections SN 2022oie, SN 2024pjj, and SN 2022lov are brighter than M_V = -16. They are now in the master table.

## Upper limits

- DECam 5-sigma upper-limit targets: 108. Of these, 102 have an M_V limit. 21 of those limits are fainter than M_V = -13.
- Subaru HSC full-archive upper-limit bins: 40. 6 of those limits are fainter than M_V = -13.
- Earlier deep HSC limits remain: SN 2022joj M_V > -11.19, SN 2022lxq M_V > -10.99 and M_V > -11.14, SN 2023eqp M_V > -12.64, and SN 2023jdk M_V > -15.84.
- SN 2023ema rescue: the template astrometry did not lock. The direct 5-sigma limit is g > 19.75, M_V > -17.23, at rest-frame age -1.77 d. This limit is not host-subtracted.

Six DECam limits are in narrow or medium bands and have no M_V. Four DECam detections are also in narrow or medium bands and have no M_V. These rows stay in the tables. They are not plotted on the M_V chart.

## Master table and chart

`results/master_photometry_summary.csv` now has 453 rows. It keeps the earlier 47 rows. It adds 343 DECam full-archive rows and 63 HSC full-archive rows. It also updates the later cross-survey results and the SN 2023ema rescue.

The B-band maximum headline chart shows the earlier three HSC supernovae, the Ni et al. (2023) benchmark curves, the M_V = -13 line, the strict early detections, and the other plotted detections and 5-sigma limits.

The final chart shows only 5-sigma upper limits that are fainter than M_V = -13. These limits sit below the dashed M_V = -13 line. The chart does not show upper limits that are brighter than M_V = -13. The earlier HSC limit SN 2023jdk (M_V > -15.84) is brighter than M_V = -13, so the chart does not show it. The tables keep every limit.

The final chart does not plot proxy-phased points of the non-strict detection classes. These classes are the brighter pre-discovery or early detections, the early-bright near-misses, the detections before first light, and the detections after age 2 days. The chart keeps the strict early detections even when they use the proxy B-max. SN 2013bz uses the proxy and stays on the chart. The chart also keeps the named reference supernovae and the Ni et al. (2023) benchmark curves.

The final chart does not plot the detections before the estimated first light. These were the blue squares. The tables keep these detections.

The final chart does not plot the purple "brighter pre-discovery / early detection" points. These points are bright near-misses. They are brighter than the M_V = -13 goal. This group also included the dust-reddened SN 2021jag. The tables keep these detections.

Each multi-epoch supernova on the final chart has its own color and a dotted light-curve track across all available public telescopes (DECam, Subaru HSC, ZTF, and Pan-STARRS1/OAC; 41 individually colored supernovae). Marker shape shows the point type (star = strict or HSC early detection, downward triangle = 5-sigma upper limit, diamond = detection after age 2 days, circle = multi-telescope follow-up point). Supernovae that have only a single non-detection 5-sigma upper limit stay gray with no line (18 supernovae). The Ni et al. (2023) benchmark curves stay light neutral gray.

## SN 2021jag is a dust-reddened case

SN 2021jag is a ZTF pre-discovery detection. It is about 2.0 days before the TNS discovery. The point is at MJD 59313.22 in the zr band. The signal-to-noise is 5.67. The observed r magnitude is 20.49. The observed M_V is -12.34. The redshift is 0.0084, which is about 36 Mpc.

The observed faintness comes from dust in the host galaxy. The color near peak is g-r = +1.47. This means about A_V = 3 mag of host extinction. The dereddened intrinsic brightness is about M_V = -15.3. This is a normal-luminosity Type Ia.

Therefore SN 2021jag is a reddened normal Ia. It is not an intrinsically faint early detection. The final headline chart does not plot it.

Plotted overlay points on the full-range chart, inside the x-range: 5 strict early detections, 5 detections after age 2 days, and 48 five-sigma upper limits. The chart also shows 4 labeled deep HSC limits: SN 2022joj, SN 2022lxq on 2 nights, and SN 2023eqp. The zoom from -20 to -13 days shows 5 strict early detections, 4 detections after age 2 days, and 32 five-sigma upper limits, plus the labeled SN 2023eqp limit.

- Full range: `results/plots/headline_bmax_three_sne_2020_2026.png` and `.pdf`
- Zoom from rest-frame -20 to -13 days: `results/plots/headline_bmax_three_sne_2020_2026_zoom_m20_m13.png` and `.pdf`

The phase axis uses a SALT2 B-band maximum when a usable ZTF fit exists. Otherwise it uses the proxy B-max = t_fl + 18.5*(1+z) days. Open symbols mark the proxy. SN 2013bz uses this proxy.

---

# Early ground-based observations of Type Ia supernovae, 2020-2026

Report updated on 2026-12-27 (21:35 MT) with completed Subaru HSC batch photometry for all 17 early-coverage 2020-2026 targets (16 reduced + SN 2020adeu non-sky note), bundled with the companion 2018-2026 TESS analysis (`/workspace/early-snia-tess/REPORT.md`).

## Executive summary

This search looked for previously unknown ground-based observations of Type Ia supernovae at age < 2 days and fainter than absolute V magnitude -13 (M_V > -13). We searched public sub-12-hour archives from ZTF (d <= 80 Mpc), DECam (d <= 300 Mpc), and Subaru HSC (d <= 600 Mpc).

We built a cleaned catalog of 9,264 spectroscopically confirmed Type Ia supernovae from December 2020 to December 2026. We completed forced PSF difference photometry and rolling time-bin stacking on 46 verified-redshift priority targets (19 ZTF, 11 DECam, and 16 Subaru HSC; plus 1 additional HSC target, SN 2020adeu, whose 6 SMOKA frames proved to be dome flats). Across the entire holistic 2020-2026 ground dataset, the strict count of newly identified unknown early detections passing both age < 2 d AND M_V > -13 remains **2** (SN 2021qvv and SN 2026afco).

- **Two new unreported ultra-early ZTF detections meet both cuts (age < 2 days and M_V > -13) without heavy host dust**:
  - **SN 2021qvv** (Ia-91bg-like, d = 15.3 Mpc, ZTF): Detected at MJD 59386.23 in `zi` at 6.83 sigma (i = 18.92, M_V = -11.89, fitted age 0.05 d, 2.02 d before ATLAS TNS discovery). One day later, stacked `zg` detects it at 6.53 sigma (M_V = -12.85). Empirical 140-aperture bootstrap gives p_pre = 0.0036 across 561 pre-explosion control trials. No paper reports this early epoch (Graur et al. 2023 studied late-time NIR only).
  - **SN 2026afco** (normal SN Ia, d = 60.2 Mpc, ZTF): Detected at MJD 61321.43 in `zi` at 3.34 sigma (i = 21.18, M_V = -12.81, fitted age 1.81 d, 2.28 d before GOTO TNS discovery). Same-night `zr` shows a 2.00 sigma signal (M_V = -11.97), and `zg`/`zr` rise to 4.68-5.50 sigma (M_V = -13.0) 24 hours later. Empirical bootstrap gives p_pre = 0.00089 across 1,120 pre-explosion trials. Peak color is g - r = +0.06, which rules out heavy host dust. No paper exists for this late-2026 supernova.
- **One normal Type Ia shows a strong ultra-early multi-band ZTF detection at age 0.14-0.25 days**:
  - **SN 2022hrs** (normal SN Ia in NGC 4647, d = 16.8 Mpc, ZTF): Detected 3.3 to 3.4 days before Itagaki's TNS discovery on MJD 59682.21-59682.32 in `zg` (3.19 sigma, M_V = -10.83), `zi` (5.49 sigma, M_V = -11.39), and `zr` (14.94 sigma, M_V = -12.21). Empirical bootstrap gives p_pre < 0.0018. SN 2022hrs is a well-studied nearby supernova (2023RNAAS...7..230), and this epoch serves as a strong pipeline verification.
- **Five additional strong unreported pre-discovery detections sit near or brighter than M_V = -13**:
  - **SN 2023agm** (`ZTF23aaaypty`, normal SN Ia, d = 282.7 Mpc, DM = 37.26, Subaru HSC-r2): Detected across all four consecutive nights from 2023-01-14 to 2023-01-17 (6.12 to 9.12 days before ATLAS TNS discovery). Forced PSF difference photometry against an 18-frame 2020 HSC-r2 template measures a clean power-law rise: `r = 22.96` (`M_V = -14.34`, 10.5 sigma) on Jan 14 (4 x 5 s), `r = 22.06` (`M_V = -15.23`, 107.8 sigma) on Jan 15 (27 x 60 s), `r = 21.24` (`M_V = -16.06`, 215.4 sigma) on Jan 16 (4 x 60 s), and `r = 20.71` (`M_V = -16.58`, 400.8 sigma) on Jan 17 (4 x 60 s). A `t^2` fireball fit gives first light at `MJD 59957.04 +/- 0.09` (`2023-01-13.04 UT`; Jan 12 at 5:58 PM MT). The Jan 14 epoch is at rest-frame age `1.38 +/- 0.09 d` (passing `age < 2 d`, though brighter than `M_V = -13`). Empirical 2020 leave-one-out vetting gives `p_ctrl = 0.000` (0/96 blank apertures) and `p_pre = 0.0022` on Jan 14 (`p_pre < 0.0011` on Jan 15–17). No paper or TNS report mentions these HSC observations.
  - **SN 2025mbz** (normal SN Ia, d = 154.1 Mpc, DECam): Detected 3.86 days before GOTO TNS discovery at age 0.86 d in `g` (9.20 sigma, M_V = -13.90) and `i` (5.21 sigma, M_V = -13.10). Twenty-four hours earlier (MJD 60817.21), combined `g+i` forced photometry shows a 2.94 sigma sub-threshold hint at M_V = -12.30 (117-aperture same-frame p = 0.0169, 10,000-trial pre-explosion bootstrap p = 0.0026). No paper reports SN 2025mbz.
  - **SN 2022dmf** (normal SN Ia, d = 131.4 Mpc, DECam): Detected 5.95 days before ATLAS TNS discovery at age 1.06 d in `g` (18.9 sigma, M_V = -15.84) and `i` (19.7 sigma, M_V = -14.51), with a stacked non-detection 24 hours earlier to M_V > -10.79. No paper reports SN 2022dmf.
  - **SN 2021jag** (normal SN Ia, d = 36.1 Mpc, ZTF): Detected 2.02 days before ALeRCE TNS discovery at observed M_V = -12.34 in `zr` (5.67 sigma) and M_V = -11.53 in `zg` (3.24 sigma). Strong host reddening (peak g - r = +1.47, A_V,host ~ 3 mag) makes the intrinsic brightness near M_V = -15.3. No paper reports this epoch.
  - **SN 2021aabw** (normal SN Ia, d = 140.4 Mpc, DECam): Unreported strong `i`/`z` detections 3.2 days before ATLAS TNS discovery (M_V = -14.8 to -15.2), plus a 2.53 sigma `i`-band hint two days earlier at M_V = -12.45 (117-aperture same-frame p = 0.0085, pre-explosion pool p = 0.0254).
- **Two known peculiar/low-luminosity SNe Ia were recovered**:
  - **SN 2024kce** (Ia-pec, d = 12.9 Mpc, ZTF): Boundary detection at age 1.0 d (M_V = -13.09 in `zg`, -13.02 in `zr`), already reported in TNS and arXiv:2610.30674.
  - **SN 2022ywf** (Type Iax, d = 32.5 Mpc, ZTF): Discovery-night detections at age 1.56-1.68 d (M_V = -12.56 to -12.96), already published in A&A 2026.
- **Subaru HSC (SMOKA) cross-match complete**: All 9,264 catalog targets (`d <= 600 Mpc`) were queried with zero errors. Thirty-eight targets (230 exposures) have public HSC frames in `[t_fl - 5 d, t_fl + 3 d]`, and 28 have sub-12-hour cadence (24 verified-z). Exactly **1 verified-z sub-12-hour target** has both pre-explosion baseline and `[t_fl - 2 d, t_fl + 2 d]` coverage: **SN 2023agm** (`ZTF23aaaypty`, d = 282.7 Mpc, rank #2 overall in `results/priority_targets.csv`, 81 `HSC-r2` frames on 2023-01-14 to 2023-01-17, stacked depth M_r ~ -11.71 overall and -12.18 to -12.23 per night). Public ALeRCE ZTF data place its peak at MJD 59979.35 (`g = 17.94`), so the Jan 15-17 HSC frames fall directly near the expected first-light window. Autonomous HSC forced PSF photometry was blocked because SMOKA requires a registered user account and password to download raw FITS frames.

## Target catalog and redshift priority fix

The catalog (`data/snia_catalog_2020_2026.csv`) combines the TNS public objects table (snapshot 2026-12-26 00:00 UTC), Rochester Astronomy yearly lists (2020-2026), ZTF Bright Transient Survey (BTS), and the shared TESS nearby catalog (`/workspace/early-snia-tess/data/snia_catalog_2020_2026.csv`).

During Phase 2, three ZTF priority targets (`SN 2021euj`, `SN 2022weq`, and `SN 2024aaut`) proved to be background supernovae whose Rochester foreground host redshifts (`z_host = 0.0038, 0.0020, 0.0161`) disagreed with their TNS spectroscopic SN redshifts (`z_SN = 0.070, 0.165, 0.083`).

We updated `scripts/build_catalog.py` so TNS spectroscopic `z_SN` always takes priority over Rochester `z_host`:
1. TNS spectroscopic `z_SN`
2. Rochester `z_sn`
3. ZTF BTS redshift
4. Rochester `z_host`

We also blocked inheritance of shared TESS catalog distances whenever `|z_shared - z_tns| > 0.005`. This rule rejected 23 discrepant shared-catalog distances and flagged 883 total objects with `|z_tns - z_host| > 0.005` in `data/catalog_redshift_discrepancies.csv`.

| Metric | Count | Notes |
| --- | --- | --- |
| Spectroscopically confirmed SNe Ia (2020-12-01 to 2026-12-26) | 9,622 | 20 class conflicts excluded |
| Missing redshift | 16 | Saved in `data/catalog_missing_redshift.csv` |
| Redshift discrepancies (`|z_tns - z_host| > 0.005`) | 883 | Saved in `data/catalog_redshift_discrepancies.csv` |
| Final ground catalog (`d <= 600 Mpc`) | 9,264 | 196 shared TESS hosts reused |
| ZTF tier (`d <= 80 Mpc`) | 342 | `SN 2021euj`, `SN 2022weq`, `SN 2024aaut` excluded |
| DECam tier (`d <= 300 Mpc`) | 5,259 | Luminosity distance, H0 = 70, Om0 = 0.3 |
| Subaru HSC tier (`d <= 600 Mpc`) | 9,264 | Full 6-year ground sample |

## Archive cross-match yield

We cross-matched each target's coordinates and early window `[t_fl - 5 d, t_fl + 3 d]` against public single-epoch exposures. After refreshing match tables with the fixed TNS-priority redshifts:

| Archive | Distance tier | Verified-tier targets checked | Targets with exposures | Sub-12-hour cadence | Coverage in `[t_fl - 2 d, t_fl + 2 d]` | Pre-explosion baseline |
| --- | --- | --- | --- | --- | --- | --- |
| ZTF (IRSA IBE) | <= 80 Mpc | 324 | 157 | 126 (31 high-cadence fields) | 129 | 127 |
| DECam (NOIRLab) | <= 300 Mpc | 5,123 | 199 | 133 | 122 | 102 |
| Subaru HSC (SMOKA) | <= 600 Mpc | 9,264 | 38 (34 verified-z; 2 non-science) | 28 (24 verified-z) | 17 | 16 |

## Photometry pipeline and empirical noise calibration

- **ZTF (`scripts/run_ztf_photometry.py`)**: Downloads IRSA IBE difference images (`scimrefdiffimg.fits.fz`) and matching PSF models (`diffimgpsf.fits`). Performs forced PSF photometry at the SN position and 12 control positions per frame. Rejects frames with corrupted noise.
- **DECam (`scripts/run_decam_photometry.py`)**: Queries NOIRLab HDU bounds to verify active CCD coverage, downloads only the single covering CCD, and extracts 250x250 pixel cutouts. Resamples each filter onto a common 161x161 tangent-plane grid, builds an external or leave-one-out pre-explosion median reference template, and performs forced Moffat-PSF photometry.
- **Empirical noise scaling**: Formal photon-noise errors are multiplied by `k_emp = max(1.0, k_ctrl, k_pre)`, where `k_ctrl` is the MAD of control-aperture SNRs and `k_pre` is the MAD of pre-explosion SNRs. Across our 30 verified-z targets, median `k_emp` ranged from 1.00 to 1.59 (except `SN 2024muv`, which sits on a noisy host background with `k_pre = 20.45`).
- **First-light time (`t_fl`) and `M_V` conversion**: For targets with at least 3 rise detections above 5 sigma, we fit a multi-band power law `f_b(t) = A_b (t - t_fl)^alpha`. We apply Schlafly & Finkbeiner (2011) Galactic extinction (`R_V = 3.1`) and early-phase band-to-V offsets (`g: -0.01, r: -0.01, i: +0.15, z: +0.30`).
- **Rolling time-bin stacking**: Inverse-variance weighted stacks are computed in 2 h, 6 h, 12 h, and 24 h windows for every target.

## Complete photometry summary (30 verified-z targets)

The table below lists all 30 verified-redshift targets analyzed across Phase 2 and Phase 3 (`results/master_photometry_summary.csv`). Figure `results/plots/overview_early_depth_and_detections.png` plots all 3-sigma early limits and standout detections against distance.

| Phase | Archive | IAU Name | Type | Dist (Mpc) | Good epochs | Early 0-2 d | Median k_emp | Deepest 3-sigma M_V | Outcome |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Phase 2 | ZTF | SN 2024kce | Ia-pec | 12.9 | 99 | 8 | 1.28 | -8.43 | Known boundary det (age 1.0 d, M_V = -13.09; arXiv:2610.30674) |
| Phase 2 | ZTF | SN 2024xal | Ia | 22.7 | 24 | 3 | 1.34 | -10.64 | Deep non-detection |
| Phase 2 | ZTF | SN 2021jag | Ia | 36.1 | 71 | 3 | 1.49 | -11.54 | Unreported pre-disc det (obs M_V = -12.34; A_V,host ~ 3 mag) |
| Phase 2 | ZTF | SN 2024igg | Ia-SC | 46.9 | 56 | 1 | 1.39 | -11.90 | Deep non-detection |
| Phase 2 | ZTF | SN 2023wuk | Ia | 65.0 | 229 | 21 | 1.48 | -12.42 | Deep non-detection |
| Phase 2 | ZTF | SN 2022xzm | Ia | 77.9 | 132 | 3 | 1.59 | -13.34 | Deep non-detection |
| Phase 2 | ZTF | SN 2024pjp | Ia | 78.2 | 29 | 3 | 1.32 | -13.18 | Deep non-detection |
| Phase 3 | ZTF | SN 2021rhu | Ia | 14.4 | 26 | 1 | 1.09 | -10.05 | Deep non-detection |
| Phase 3 | ZTF | SN 2021qvv | Ia-91bg | 15.3 | 43 | 4 | 1.48 | -10.81 | **Unreported ultra-early det (age 0.05 d, 6.83 sigma, M_V = -11.89)** |
| Phase 3 | ZTF | SN 2022hrs | Ia | 16.8 | 29 | 3 | 1.00 | -10.47 | **Ultra-early multi-band det (age 0.14-0.25 d, M_V = -10.83 to -12.21)** |
| Phase 3 | ZTF | SN 2024muv | Ia | 20.4 | 19 | 3 | 20.45 | -12.28 | High host-background scatter; non-detection |
| Phase 3 | ZTF | SN 2021hiz | Ia | 25.3 | 66 | 2 | 1.04 | -11.42 | Deep non-detection |
| Phase 3 | ZTF | SN 2022ywf | Iax | 32.5 | 43 | 5 | 1.11 | -11.29 | Known Type Iax (age 1.6 d, M_V = -12.56 to -12.96; A&A 2026) |
| Phase 3 | ZTF | SN 2021pfs | Ia | 37.7 | 22 | 1 | 1.17 | -11.54 | Deep non-detection |
| Phase 3 | ZTF | SN 2021soe | Ia | 51.9 | 49 | 4 | 1.08 | -11.44 | Single-frame glitch rejected (contradicted 8 min later) |
| Phase 3 | ZTF | SN 2026afco | Ia | 60.2 | 51 | 6 | 1.03 | -12.40 | **Unreported pre-disc det (age 1.81 d, 3.34 sigma, M_V = -12.81)** |
| Phase 3 | ZTF | SN 2022wpy | Ia | 65.9 | 85 | 5 | 1.10 | -12.11 | Deep non-detection |
| Phase 3 | ZTF | SN 2022vqz | Ia-pec | 73.7 | 37 | 4 | 1.13 | -12.76 | Deep non-detection |
| Phase 3 | ZTF | SN 2026acna | Ia | 75.4 | 54 | 5 | 1.34 | -13.15 | Deep non-detection |
| Phase 2 | DECam | SN 2021oat | Ia | 98.6 | 3 | 1 | 1.21 | -12.70 | Deep non-detection |
| Phase 2 | DECam | SN 2022dmf | Ia | 131.4 | 18 | 12 | 1.54 | -10.79 | **Unreported pre-disc det (age 1.06 d, 18.9 sigma, M_V = -15.84)** |
| Phase 2 | DECam | SN 2021bzs | Ia | 140.1 | 18 | 8 | 1.24 | -10.87 | Host-core dipole residual (see PSF-matching test below) |
| Phase 2 | DECam | SN 2021aabw | Ia | 140.4 | 14 | 2 | 1.37 | -12.99 | **Unreported pre-disc det (M_V = -14.8) + 2.53 sigma hint (M_V = -12.45)** |
| Phase 2 | DECam | SN 2025mbz | Ia | 154.1 | 14 | 2 | 1.21 | -12.51 | **Unreported pre-disc det (age 0.86 d, 9.20 sigma, M_V = -13.90) + 2.94 sigma hint** |
| Phase 3 | DECam | SN 2021mab | Ia-91bg | 91.4 | 15 | 1 | 1.35 | -13.35 | Deep non-detection |
| Phase 3 | DECam | SN 2021pby | Ia | 131.4 | 6 | 2 | 1.15 | -12.83 | Deep non-detection |
| Phase 3 | DECam | SN 2024uzz | Ia | 153.5 | 8 | 0 | 1.22 | — | Epochs outside refined 0-2 d window; no candidate |
| Phase 3 | DECam | SN 2022ojn | Ia | 172.0 | 6 | 0 | 1.38 | — | Epochs outside refined 0-2 d window; no candidate |
| Phase 3 | DECam | SN 2026irw | Ia | 259.3 | 8 | 0 | 1.13 | — | Epochs outside refined 0-2 d window; no candidate |
| Phase 3 | DECam | SN 2025fte | Ia | 268.7 | 14 | 0 | 1.07 | — | Epochs outside refined 0-2 d window; no candidate |

## Empirical bootstrap significance and novelty vetting

We tested every standout early detection and sub-threshold hint using a dense grid of 117 (DECam) to 140 (ZTF) control apertures per difference cutout, avoiding the central SN core and frame edges (`scripts/vet_candidates_bootstrap.py` and `scripts/vet_ztf_phase3_and_compile_master.py`). For each epoch, we measured the exact empirical one-sided false-alarm probability in the same difference frame (`p_sf = (k + 1) / (N + 1)`) and across the pooled pre-explosion frames (`p_pre`). Results are saved in `results/candidate_bootstrap_vetting.csv`.

| Supernova | Epoch (MJD) and Band | Age (d) | M_V (mag) | Empirical SNR | Same-frame hits / N | p_emp (same frame) | p_emp (pre-explosion pool) | TNS / Literature Novelty |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SN 2021qvv | 59386.23 `zi` | 0.05 | -11.89 | 6.83 | 1 / 140 | 0.0142 | 0.0036 (N=561) | **Unreported** (2.02 d pre-ATLAS; Graur+2023 NIR late-time only) |
| SN 2021qvv | 59387.28 `zg` | 1.10 | -12.88 | 4.72 (6.53 stack) | 0 / 140 | < 0.0071 | 0.0039 (N=1,540) | **Unreported** (1.0 d pre-ATLAS) |
| SN 2026afco | 61321.43 `zi` | 1.81 | -12.81 | 3.34 | 1 / 140 | 0.0142 | 0.00089 (N=1,120) | **Unreported** (2.28 d pre-GOTO; no papers) |
| SN 2026afco | 61321.48 `zr` | 1.85 | -11.97 | 2.00 | 7 / 140 | 0.0567 | 0.0236 (N=1,400) | **Unreported** same-night corroboration |
| SN 2026afco | 61322.48 `zr` | 2.85 | -12.97 | 5.50 | 0 / 140 | < 0.0071 | < 0.0007 (N=1,400) | **Unreported** (1.24 d pre-GOTO) |
| SN 2022hrs | 59682.21 `zg` | 0.14 | -10.83 | 3.19 | 0 / 140 | < 0.0071 | < 0.0024 (N=420) | Known nearby SN Ia (3.4 d pre-Itagaki; RNAAS 2023) |
| SN 2022hrs | 59682.26 `zi` | 0.18 | -11.39 | 5.49 | 0 / 140 | < 0.0071 | < 0.0024 (N=420) | Known nearby SN Ia (multi-band rise) |
| SN 2022hrs | 59682.32 `zr` | 0.25 | -12.21 | 14.94 | 0 / 140 | < 0.0071 | < 0.0018 (N=560) | Known nearby SN Ia (14.9 sigma confirmation) |
| SN 2025mbz | 60817.21 `g` hint | -0.14 | -12.52 | 2.62 | 0 / 117 | < 0.0085 | < 0.0085 | **Unreported** sub-threshold hint (4.86 d pre-GOTO) |
| SN 2025mbz | 60817.21 `g+i` hint | -0.14 | -12.30 | 2.94 | 1 / 117 | 0.0169 | 0.0026 (10k boot) | **Unreported** combined hint (just below 3 sigma) |
| SN 2025mbz | 60818.21 `g` | 0.86 | -13.90 | 9.20 | 0 / 117 | < 0.0085 | < 0.0085 | **Unreported** (3.86 d pre-GOTO; no papers) |
| SN 2025mbz | 60818.21 `i` | 0.86 | -13.10 | 5.21 | 0 / 117 | < 0.0085 | < 0.0043 | **Unreported** (3.86 d pre-GOTO; no papers) |
| SN 2021aabw | 59481.35 `i` hint | 3.30 | -12.45 | 2.53 | 0 / 117 | < 0.0085 | 0.0254 | **Unreported** sub-threshold hint (5.2 d pre-ATLAS) |
| SN 2021aabw | 59483.37 `i`/`z` | 5.33 | -14.82 / -15.25 | 22.56 / 33.16 | 0 / 117 | < 0.0085 | < 0.0085 | **Unreported** (3.2 d pre-ATLAS; no papers) |

### Host-core PSF-matched subtraction test on SN 2021bzs

`SN 2021bzs` (DECam, d = 140.1 Mpc) sits directly on a bright host galaxy nucleus with 18 `z`-band exposures and no external pre-explosion template. We tested three subtraction methods in `scripts/psf_match_2021bzs.py` (results in `results/SN2021bzs_psf_match.csv`):

- **Direct leave-one-out subtraction**: median host-core RMS = 1.843 uJy/px, median `|SNR|` = 225.8.
- **Gaussian seeing-matched subtraction**: median host-core RMS = 1.838 uJy/px, median `|SNR|` = 225.8.
- **Fitted 9-term Alard-Lupton basis kernel** (3 Gaussian widths + x/y astrometric gradient shifts + planar background): median host-core RMS = 1.681 uJy/px (~9% reduction), median `|SNR|` = 227.1.

Even with a fitted linear PSF-matching kernel, steep host-nucleus gradients and non-linear detector/seeing variations leave large dipole residuals. Reliable early photometry for `SN 2021bzs` requires dedicated deep external templates and full-frame `HOTPANTS`/`ZOGY` subtraction.

## Diagnostic plots

All publication-ready PNG figures are saved in `results/plots/`:
- `overview_early_depth_and_detections.png` — empirical 3-sigma early limits and standout detections across all 30 verified-z targets.
- `SN_2021qvv_ztf_diagnostic.png` — unreported ultra-early Ia-91bg detection (MJD 59386.23 `zi`, 6.83 sigma, M_V = -11.89).
- `SN_2026afco_ztf_diagnostic.png` — unreported pre-discovery normal Ia detection (MJD 61321.43 `zi`, 3.34 sigma, M_V = -12.81).
- `SN_2022hrs_ztf_diagnostic.png` — ultra-early multi-band ZTF detection at age 0.14-0.25 d (M_V = -10.83 to -12.21).
- `SN_2025mbz_decam_diagnostic.png` — unreported DECam detection at age 0.86 d (M_V = -13.90) and 2.94 sigma combined hint 24 hours earlier.
- `SN_2022dmf_decam_diagnostic.png` — unreported DECam detection 5.95 d before ATLAS discovery and deep M_V > -10.79 non-detection.
- `SN_2021aabw_decam_diagnostic.png` — unreported DECam pre-discovery detections and MJD 59481.35 `i`-band hint.
- `SN_2021jag_ztf_diagnostic.png` — heavily host-reddened ZTF pre-discovery detection (observed M_V = -12.34, intrinsic M_V ~ -15.3).
- `SN_2024kce_ztf_diagnostic.png` — known Ia-pec boundary detection (age 1.0 d, M_V = -13.09; arXiv:2610.30674).
- `SN_2023agm_hsc_diagnostic.png` — unreported 4-night Subaru HSC-r2 pre-discovery rise (Jan 14–17, 2023; age 1.38–4.21 d, 6.1–9.1 d before discovery, 10.5–400.8 sigma).

## Subaru HSC (SMOKA) cross-match and results

All 9,264 catalog targets (`d <= 600 Mpc`) were queried against the public SMOKA HSC archive (`scripts/crossmatch_hsc.py`, completed 2026-12-27 00:59 MT). After resuming cleanly from cache with tighter socket timeouts, all 9,264 queries succeeded (`7,688` cached + `1,576` new, zero failures).

| Metric | Count | Notes |
| --- | --- | --- |
| Catalog targets queried (`query_status = ok`) | 9,264 | 100% of 6-year sample (`d <= 600 Mpc`) |
| Covered on any date (`DATA_TYPE = OBJECT`, `sep <= 0.80 deg`) | 4,736 | Public released SMOKA frames |
| Targets with frames in `[t_fl - 5 d, t_fl + 3 d]` | 38 | 230 exposures total; 34 verified-z (4 `z_discrepancy_flag`) |
| Non-science frames mis-tagged `OBJECT` | 2 | SN 2020adeu (6 `On-Axis Dome Flat`), SN 2021zhx (2 `TEST`) |
| Sub-12-hour cadence in window | 28 | 24 verified-z |
| Coverage in `[t_fl - 2 d, t_fl + 2 d]` | 17 | 10 targets in `[t_fl, t_fl + 2 d]` |
| Pre-explosion baseline in `[t_fl - 5 d, t_fl - 2 d)` | 16 | In-window pre-explosion frames |
| Stacked depth reaches `M_V > -13` | 19 | 13 with sub-12-hour cadence (model depth when `LIM_MAG` missing) |
| Verified-z, sub-12-h, BOTH pre-baseline AND `[t_fl - 2 d, t_fl + 2 d]` | 1 | **SN 2023agm** (`ZTF23aaaypty`, rank #2 overall) |
| Forced PSF photometry completed (2020-2026) | 16 | **SN 2023agm** + 15 remaining early-coverage targets (10 template-subtracted, 5 no-template provisional; SN 2020adeu non-sky dome flats) |

The combined 3-archive ranking (`results/priority_targets.csv`) contains 394 targets (199 DECam, 157 ZTF, 38 HSC).

### Completed Subaru HSC photometry: SN 2023agm (`ZTF23aaaypty`)

- **Catalog properties**: Normal Type Ia, TNS spectroscopic `z_SN = 0.063` (`z_discrepancy_flag = False`), `d = 282.7 Mpc`, `DM = 37.257`, `A_V = 0.040` (`A_r = 0.028`), TNS discovery `2023-01-23 15:13 UTC` (`MJD 59967.634`).
- **Combined ranking**: Rank **#2 overall** across all three ground archives (score `6.78`).
- **SMOKA single-CCD data reduction**: We mapped all 81 Jan 14–17, 2023 `HSC-r2` shots (program `o22226`, PI Takashi Murayama) to individual CCDs. Seventy-eight science CCDs cover SN 2023agm on-chip (3 Jan 15 frames fall in an inter-CCD gap). We also selected 25 deep 60 s pre-2023 `HSC-r2` template CCDs from 2020. We downloaded all 103 single-CCD FITS frames via SMOKA.
- **Astrometry, calibration, and vetting**: We performed 4-amplifier overscan subtraction and gain normalization, then solved 2nd-order polynomial astrometry against Pan-STARRS DR2 stars (88/103 frames solved, median RMS `0.077 arcsec`, median 62 stars per CCD). We calibrated per-CCD AB zeropoints against Pan-STARRS DR2 `r`-band stars (`r2_HSC = r_PS1 + 0.002 + 0.015*(r-i)_PS1`). We built an 18-frame sigma-clipped 2020 `HSC-r2` template (median seeing `0.60 arcsec`). Local host-galaxy and field-source correlation vetting (`corr >= 0.97` for 60 s frames, `>= 0.90` for 5 s frames) retained 39 clean science cutouts. We applied Gaussian PSF matching before subtraction and ran forced Moffat-PSF photometry at the SN and 96 blank control positions, plus 905 leave-one-out empirical null trials on the 2020 template frames (`MAD-sigma = 1.003`).
- **Measured pre-discovery rise (`DM = 37.257`, `A_r = 0.028`, `r -> V = -0.01`)**:

| UT Date | Frames (Exp) | Mean MJD | Rest Age (d) | Time vs Disc (d) | Flux (uJy) | Empirical SNR | r_AB (mag) | M_V (mag) | 3-sigma Limit (r / M_V) | p_ctrl / p_pre(2020) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2023-01-14 | 4 (20 s) | 59958.510 | 1.38 | -9.12 | 2.38 +/- 0.23 | 10.5 | 22.96 | -14.34 | >24.32 / >-12.98 | 0.000 / 0.0022 |
| 2023-01-15 | 27 (1620 s) | 59959.504 | 2.32 | -8.13 | 5.43 +/- 0.05 | 107.8 | 22.06 | -15.23 | >25.95 / >-11.34 | 0.000 / <0.0011 |
| 2023-01-16 | 4 (240 s) | 59960.583 | 3.33 | -7.05 | 11.62 +/- 0.05 | 215.4 | 21.24 | -16.06 | >25.88 / >-11.42 | 0.000 / <0.0011 |
| 2023-01-17 | 4 (240 s) | 59961.516 | 4.21 | -6.12 | 18.82 +/- 0.05 | 400.8 | 20.71 | -16.58 | >26.03 / >-11.27 | 0.000 / <0.0011 |

- **First-light fit and target-regime classification**: A `t^2` fireball fit to the four nights yields `t_fl = MJD 59957.04 +/- 0.09` (`2023-01-13.04 UT`; Jan 12 at 5:58 PM MT; `chi^2 = 4.03` for 2 dof). A free power-law fit gives `alpha = 2.97 +/- 0.87` (`t_fl = MJD 59955.62 +/- 1.31`). The fitted first light matches the public ALeRCE ZTF `g`-band peak (`MJD 59976-59979`, rest-frame rise `~18-20 d`). The 2023-01-14 detection is a **real, unreported ultra-early detection** at rest-frame age `1.38 +/- 0.09 d` (9.12 d before discovery), passing `age < 2 d`. At `M_V = -14.34`, it is 1.34 mag brighter than the `M_V > -13` cut, though the HSC stacks reach 3-sigma sensitivity `M_V > -12.98` (Jan 14) and `M_V > -11.34` to `-11.42` (Jan 15–17). Diagnostic cutouts and light curve are saved in `results/plots/SN_2023agm_hsc_diagnostic.png`. Outputs are saved in `results/hsc_2023agm_summary.csv`, `results/lightcurves/2023agm_hsc_epochs.csv`, and `results/lightcurves/2023agm_hsc_stacked.csv`.

### Other notable HSC matches and cross-archive overlap

- **SN 2022joj** (`d = 131.4 Mpc`, `SSP-Wide14H30`): 5 x 60 s `HSC-g` frames on `2022-05-01` (`M_limit_stacked = -12.10`), no in-window pre-baseline, 39 historical frames.
- **SN 2024sil** (`d = 339.4 Mpc`, `ACO399/ACO401`): 42 x 180 s `HSC-g/r2` frames, pre-baseline only.
- **SN 2023dyl** (`d = 195.5 Mpc`, `COSMOS UltraDeep field`): 18 x 300 s `HSC-i2` frames, pre-baseline only; also covered by DECam (82 exposures, sub-12-h).
- **ZTF overlap among HSC 38**: `SN 2025izc` (4 ZTF exp, sub-12-h), `SN 2024pbd` (4 ZTF exp, sub-12-h), and `SN 2022lxq` (3 ZTF exp, non-sub-12-h).
- **Data quality flags**: Four of the 38 targets carry `z_discrepancy_flag = True` (`SN 2020adeu`, `SN 2024pjj`, `SN 2025clw`, `SN 2020acmn`). Two targets matched non-science frames mis-tagged `OBJECT` (`SN 2020adeu` dome flats, `SN 2021zhx` `TEST` frames).

### Completed Subaru HSC 16-target batch (remaining 2020-2026 early-coverage targets)

Following SN 2023agm, we staged, downloaded, and reduced all 16 remaining 2020-2026 Subaru HSC early-coverage Type Ia candidates (91 single-CCD FITS frames total) using the same Pan-STARRS DR2 2nd-order astrometry, sigma-clipped pre-explosion template subtraction, Gaussian PSF matching, forced Moffat-PSF photometry, rolling <12 h stacking, and empirical control-aperture/LOO noise vetting (`scripts/run_hsc_batch_photometry.py`).

- **Targets reduced**: 15 of 16. **SN 2020adeu** has no usable sky imagery: all 6 SMOKA science frames are On-Axis Dome Flat calibration exposures mislabeled as OBJECT, and its 1 template frame is TEST.
- **Strict candidates (age < 2 d AND M_V > -13)**: **0** in the 16-target batch. Across the complete 2020-2026 ground project (46 reduced targets across ZTF, DECam, and Subaru HSC), the strict count remains **2** (SN 2021qvv and SN 2026afco).
- **Notable near-misses (2 real vetted pre-discovery detections just brighter than M_V = -13)**:
  - **SN 2021sve** (HSC-g, 2021-07-04, z = 0.0543, d = 242.2 Mpc): Vetted **14.1-sigma** point source on blank pre-explosion sky, 3.9 d before discovery (age +1.06 d vs catalog t_fl; -13.90 d and -13.78 d vs SALT2 B-band maximum at MJD 59414.06 +/- 0.14, x1 = -2.50). Stack magnitude is g = 23.29 AB (M_V = -13.71). Across the two 50 s frames separated by 3.07 hours, the supernova brightened in real time from g = 23.47 (M_V = -13.53, 14.7-sigma) to g = 22.94 (M_V = -14.06, 10.4-sigma) -- only 0.53 mag brighter than M_V = -13.
  - **SN 2021dlb** (HSC-r2, 2021-02-15, z = 0.0334, d = 146.8 Mpc): Vetted **50.2-sigma** point source on blank pre-explosion sky, 4.8 d before discovery (age +0.20 d vs catalog t_fl; -17.01 d vs SALT2 B-band maximum at MJD 59278.20 +/- 0.09, x1 = +0.25). Magnitude is r2 = 22.19 AB (M_V = -13.73), only 0.73 mag brighter than M_V = -13.
- **Brighter pre-discovery detections (3 near M_V = -16)**:
  - **SN 2022mbh** (HSC-g, 2022-05-30, 5.9 d pre-discovery): 108.0-sigma, g = 20.63 AB, M_V = -16.13 (1 pre-explosion template).
  - **SN 2021apd** (HSC-z, 2021-01-07, 5.9 d pre-discovery): 10.7-sigma, z = 21.60 AB, M_V = -16.44 (3 consistent frames; its 2 HSC-r2 frames fell off-chip after PS1 astrometry).
  - **SN 2022jdt** (HSC-g, 2022-04-27, 3.8 d pre-discovery): 92.4-sigma, g = 21.57 AB, M_V = -16.97 (both 60 s frames agree to 0.003 mag).
- **Disqualified host-core artifact (1)**: **SN 2022mdz** (HSC-g, 2022-05-31) showed a 39.3-sigma stack residual, but its 3 frames taken over 37 minutes swung from +97.0 uJy to +13.7 uJy to -10.8 uJy with a clear host-galaxy core dipole in the difference image. We disqualify it as host_residual_artifact.
- **No-template provisional targets (5, direct non-subtracted photometry only)**: SN 2022oie (HSC-z, 5-sigma sky limit M_V > -12.09), SN 2024pjj (HSC-z, M_V > -15.87), SN 2022lov (HSC-g, M_V > -15.52), SN 2025jyw (EB-gri, M_V > -15.54), and SN 2023ema (HSC-g, M_V > -17.23; single pre-explosion template failed astrometry).
- **Headline B-band maximum figure**: `results/plots/headline_bmax_three_sne_2020_2026.png` (and .pdf, with `headline_bmax_three_sne_2020_2026_README.md`) shows all three newly added Subaru HSC early Type Ia supernovae (**SN 2023agm**, **SN 2021sve**, and **SN 2021dlb**) on a uniform SALT2 rest-frame B-band maximum phase axis alongside the Ni et al. (2023) benchmark early light curves and the M_V = -13 search threshold.

#### Deep Early Upper Limits (Subaru HSC Vetted 5-Sigma Stacked Non-Detections)

These deep template-subtracted non-detections place direct empirical constraints on early Type Ia rise and shock-interaction models (`results/hsc_batch_deep_upper_limits.csv`):

| Target | Filter | UT Date | MJD | Rest Age vs t_fl (d) | Pre-Discovery (d) | Exposures | 5-Sigma Mag Limit (AB) | 5-Sigma M_V Limit |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: |
| SN 2022joj | HSC-g | 2022-05-01 | 59700.47 | -1.8 | 6.6 | 2x60s | g > 24.52 | M_V > -11.19 |
| SN 2022lxq | HSC-g | 2022-05-30 | 59729.46 | +0.26 | 4.7 | 70s | g > 23.38 | M_V > -10.99 |
| SN 2022lxq | HSC-g | 2022-05-31 | 59730.45 | +1.23 | 3.7 | 70s | g > 23.24 | M_V > -11.14 |
| SN 2023eqp | HSC-g | 2023-03-25 | 60028.37 | +1.65 | 3.2 | 2x50s | g > 23.22 | M_V > -12.64 |
| SN 2023jdk | HSC-z | 2023-05-14 | 60078.43 | +0.91 | 3.5 | 80s | z > 22.71 | M_V > -15.84 |

---

## Addendum: Kepler/K2 and Vera C. Rubin Observatory Completeness Checks

Addendum date: 2026-12-28 (MT).

This addendum checks two more archives for completeness. The first archive is Kepler and K2 (2009-2018). The second archive is the Vera C. Rubin Observatory (October 2024 to December 2026). The science cut is the same as in the ground search. The cut is rest-frame age < 2 days and M_V > -13.

Neither check found a new strict early detection.

### Kepler and K2 (2009-2018)

Kepler and K2 downloaded small pixel stamps around pre-selected targets. These stamps are Target Pixel Files. A supernova can fall on the pixels of a stamp by chance.

- Input catalog: 4,414 spectroscopically confirmed Type Ia supernovae from 2009-2018.
- Footprint and date pre-filter: 44 supernovae fell in Kepler prime or K2 campaign footprints and dates.
- MAST Target Pixel File cone search: 18 supernovae had time-overlapping cone matches.
- Pixel-mask check: 15 supernovae landed on collected K2 pixels. None landed on Kepler prime pixels.
- The only Kepler prime candidate is SN 2009hw. The closest stamp, KIC 7817318, misses it by 2.35 pixels.
- Two other cone matches missed the collected pixels: SN 2017jd by 18.1 pixels and SN 2018ghr by 3.75 pixels.

Result: 0 new strict early detections.

Two of the 15 pixel hits have a published K2 light curve:

- SN 2018oh (51.9 Mpc). The first 6-hour bin of the rise is about M_V -13.5.
- SN 2018agk (114.1 Mpc). The first 6-hour bin of the rise is about M_V -13.3.

The other 13 pixel hits have no published K2 light-curve paper in this search. The search used arXiv, INSPIRE, Crossref, ATel pages, and web search. ADS full-text search needs a token. This search did not use it. "No publication found" does not prove that none exists.

The 13 hits divide into four groups:

- 5 hits have the K2 rise covered: KSN2015a, SN 2017hbf, SN 2018alh, SN 2017flo, and SN 2017jc. Their distances are 149 to 363 Mpc. The brightest 6-hour bin in each early window is between M_V -15.76 and M_V -17.19. All are brighter than M_V = -13.
- 1 hit is an uncertain detection: SN 2018bft. K2 systematics limit this result.
- 4 hits have decline or late K2 data only: SN 2017ejc, SN 2018yi, SN 2018fou, and SN 2017gfg.
- 3 hits are not detected in K2: SN 2018nt, SN 2018ha, and SN 2017iws.

The 6-hour 5-sigma limits in the 3x3 aperture are between M_V -11.8 and M_V -17.7. Only SN 2018oh has a limit fainter than M_V = -13 (about -11.8). SN 2018oh is already published. SN 2018oh is also detected in its early window, so this limit does not apply there.

Kp is not the same as V. The Kepler M_V values are approximate. The first-light time is estimated from the K2 curve. It is not a published explosion time.

| SN | K2 campaign | Distance (Mpc) | K2 light curve | Literature status |
| --- | --- | ---: | --- | --- |
| SN 2018oh | C16 | 51.9 | detected, rise covered | published K2 light curve |
| SN 2018agk | C17 | 114.1 | detected, rise covered | published K2 light curve |
| KSN2015a | C5 | 149.4 | detected, rise covered | K2 discovery in ATel 7664; no K2 light-curve paper found |
| SN 2017hbf | C15 | 167.5 | detected, rise covered | no Kepler/K2 publication found |
| SN 2018nt | C16 | 167.5 | not detected | ATel 11344, KEGS name C16-0043 |
| SN 2017ejc | C14 | 217.0 | detected, decline only | ATel 10539 links it to C14 galaxy EPIC 248756699 |
| SN 2018yi | C17 | 245.3 | detected, decline only | no Kepler/K2 publication found |
| SN 2018ha | C16 | 273.3 | not detected | ATel 11344, KEGS name C16-0061 |
| SN 2018alh | C17 | 287.4 | detected, rise covered | no Kepler/K2 publication found |
| SN 2018bft | C17 | 339.4 | probable detection, uncertain | ATel 11663, KEGS name C17-0118 |
| SN 2017flo | C14 | 356.3 | detected, rise covered | no Kepler/K2 publication found |
| SN 2017jc | C12 | 363.3 | detected, rise covered | ATel 9973 links it to a Kepler C12 galaxy |
| SN 2018fou | C19 | 411.5 | detected, late only | ATel 12036 says observed by K2 in C19 |
| SN 2017iws | C16 | 416.3 | not detected | no Kepler/K2 publication found |
| SN 2017gfg | C15 | 460.3 | detected, decline only | no Kepler/K2 publication found |

Files: `kepler_k2/kepler_k2_snia_crossmatch.csv`, `kepler_k2/kepler_k2_pixel_check.csv`, `kepler_k2/kepler_k2_prefilter.csv`, `kepler_k2/kepler_k2_cone_summary.csv`, and `kepler_k2/README.md`.

### Vera C. Rubin Observatory (October 2024 - December 2026)

- DP1 and DP2 images and catalogs require a Rubin Science Platform account. Only Rubin data-rights holders can have this account.
- Rubin alerts are public without login through the Fink/LSST and ALeRCE/LSST APIs.
- The public alert nights run from 2025-10-25 to 2026-12-27.
- This check uses broker alert photometry only. It does not use Rubin Science Platform images.

Catalog and matches:

- Checked: 3,212 spectroscopically confirmed Type Ia supernovae.
- Discovery dates: 2024-10-02 to 2026-12-25. Redshift cut: z <= 0.10.
- DP1 observed 7 fields between 2024-10-24 and 2024-12-11. Eleven catalog supernovae lie within 3 degrees of a DP1 field center. Only one of them, SN 2026amom, has a Rubin alert match. SN 2026amom was discovered in 2026, after DP1.
- Fink and ALeRCE together matched 130 supernovae. ALeRCE matched 130. Fink matched 125.
- The merged broker data have 7,583 unique alert and forced-photometry measurements. These measurements are on 142 alert objects.
- 72 matched supernovae have at least one detection with SNR >= 5 on the primary object.
- 49 matched supernovae were discovered before 2025-10-25. Their Rubin points are late-time only.

Results:

- Strict early detections (rest-frame age < 2 days and M_V > -13): 0.
- Near-misses: 0.
- Early 5-sigma upper limits: 0.
- Only 5 detections fell in the window [-5 d, +3 d] around first light. All 5 are brighter than M_V = -13.

| SN | Band | Rest-frame age (d) | M_V | First-light method | Note |
| --- | --- | ---: | ---: | --- | --- |
| SN 2026akma | i | -2.87 | -18.29 | discovery MJD - 5 d (proxy) | 8.11 d before discovery |
| SN 2026ivl | g | 2.22 | -16.12 | fireball fit | after age 2 d |
| SN 2026amom | r | 2.51 | -15.83 | fireball fit | after age 2 d |
| SN 2026amom | z | 2.52 | -15.42 | fireball fit | after age 2 d |
| SN 2026stj | i | 2.63 | -18.08 | discovery MJD - 5 d (proxy) | after age 2 d |

Public broker forced photometry almost never includes epochs before the first detection. This is why the check found no early upper limits.

Most first-light times are proxies. For 121 of the 130 matched supernovae, t_fl is the discovery MJD minus 5 days.

Files: `rubin/rubin_snia_crossmatch.csv`, `rubin/rubin_early_points.csv`, `rubin/dp1_field_proximity_3deg.csv`, and `rubin/README.md`.
