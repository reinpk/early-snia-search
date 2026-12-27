# Early ground-based observations of Type Ia supernovae, 2020-2026

Report finalized on 2026-12-27 (01:00 MT) with the complete 3-archive cross-match (ZTF, DECam, and Subaru HSC) for bundling with the companion 2018-2026 TESS analysis (`/workspace/early-snia-tess/REPORT.md`).

## Executive summary

This search looked for previously unknown ground-based observations of Type Ia supernovae at age < 2 days and fainter than absolute V magnitude -13 (M_V > -13). We searched public sub-12-hour archives from ZTF (d <= 80 Mpc), DECam (d <= 300 Mpc), and Subaru HSC (d <= 600 Mpc).

We built a cleaned catalog of 9,264 spectroscopically confirmed Type Ia supernovae from December 2020 to December 2026. We completed forced PSF difference photometry and rolling time-bin stacking on 30 verified-redshift priority targets (19 ZTF and 11 DECam).

- **Two new unreported ultra-early ZTF detections meet both cuts (age < 2 days and M_V > -13) without heavy host dust**:
  - **SN 2021qvv** (Ia-91bg-like, d = 15.3 Mpc, ZTF): Detected at MJD 59386.23 in `zi` at 6.83 sigma (i = 18.92, M_V = -11.89, fitted age 0.05 d, 2.02 d before ATLAS TNS discovery). One day later, stacked `zg` detects it at 6.53 sigma (M_V = -12.85). Empirical 140-aperture bootstrap gives p_pre = 0.0036 across 561 pre-explosion control trials. No paper reports this early epoch (Graur et al. 2023 studied late-time NIR only).
  - **SN 2026afco** (normal SN Ia, d = 60.2 Mpc, ZTF): Detected at MJD 61321.43 in `zi` at 3.34 sigma (i = 21.18, M_V = -12.81, fitted age 1.81 d, 2.28 d before GOTO TNS discovery). Same-night `zr` shows a 2.00 sigma signal (M_V = -11.97), and `zg`/`zr` rise to 4.68-5.50 sigma (M_V = -13.0) 24 hours later. Empirical bootstrap gives p_pre = 0.00089 across 1,120 pre-explosion trials. Peak color is g - r = +0.06, which rules out heavy host dust. No paper exists for this late-2026 supernova.
- **One normal Type Ia shows a strong ultra-early multi-band ZTF detection at age 0.14-0.25 days**:
  - **SN 2022hrs** (normal SN Ia in NGC 4647, d = 16.8 Mpc, ZTF): Detected 3.3 to 3.4 days before Itagaki's TNS discovery on MJD 59682.21-59682.32 in `zg` (3.19 sigma, M_V = -10.83), `zi` (5.49 sigma, M_V = -11.39), and `zr` (14.94 sigma, M_V = -12.21). Empirical bootstrap gives p_pre < 0.0018. SN 2022hrs is a well-studied nearby supernova (2023RNAAS...7..230), and this epoch serves as a strong pipeline verification.
- **Four additional strong unreported pre-discovery detections sit near or just brighter than M_V = -13**:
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
| Autonomous forced PSF photometry completed | 0 | Blocked: SMOKA FITS downloads require a registered account |

The combined 3-archive ranking (`results/priority_targets.csv`) contains 394 targets (199 DECam, 157 ZTF, 38 HSC).

### Top qualifying Subaru HSC target: SN 2023agm (`ZTF23aaaypty`)

- **Catalog properties**: Type Ia, TNS spectroscopic `z_SN = 0.063` (`z_discrepancy_flag = False`), `d = 282.7 Mpc`, `DM = 37.26`, `A_V = 0.040`, discovery `2023-01-23 15:13 UTC` (`MJD 59967.63`), proxy `t_fl = 59962.63`.
- **Combined ranking**: Rank **#2 overall** across all three archives (score `6.78`, behind only SN 2024kce in ZTF at `7.21`).
- **Window coverage**: 81 unique `HSC-r2` exposures (4,365 s total, `sep = 0.244-0.764 deg`, 6.11-9.13 days before discovery) across 4 consecutive nights:
  - `2023-01-14` (`NGC4258`): 5 x 5 s (`sep = 0.307-0.643 deg`).
  - `2023-01-15` (`NGC4258` / `NGC4220`): 40 x 60 s (`NGC4258`, `sep = 0.244-0.697 deg`, median `LIM_MAG = 23.12`, per-night stack `m ~ 25.12`, `M ~ -12.18`) plus 2 x 5 s (`NGC4220`, `LIM_MAG = 21.57`).
  - `2023-01-16` (`NGC4220`): 19 x 60 s plus 2 shorter frames (`sep = 0.554-0.721 deg`, median `LIM_MAG = 23.48`, per-night 60 s stack `m ~ 25.08`, `M ~ -12.22`).
  - `2023-01-17` (`NGC4220`): 13 x 60 s (`sep = 0.566-0.764 deg`, median `LIM_MAG = 23.67`, per-night stack `m ~ 25.06`, `M ~ -12.23`). Some edge frames exceed the nominal 0.75 deg HSC field radius.
- **Pre-explosion baseline**: 64 frames fall inside `[t_fl - 5 d, t_fl - 2 d)`, and 462 historical pre-2023 frames (including 134 `HSC-r2`) provide a deep external template.
- **ZTF alert cross-check**: Public ALeRCE alerts for `ZTF23aaaypty` show `g = 18.50` on `2023-01-24` (`MJD 59968.43`) and peak `g = 17.94` (`M_g = -19.32`) on `2023-02-04` (`MJD 59979.35`). A typical 17-19 day SN Ia rise to `g` peak places true first light around `MJD 59960-59962` (`2023-01-16` to `2023-01-18`). The Jan 15-17 HSC `HSC-r2` exposures fall directly inside this expected first-light window.

### Access blocker for HSC photometry

SMOKA allows anonymous metadata searches (`HSCsearch`), but raw HSC FITS downloads require a registered SMOKA user account and password via the web UI or standard DRM email (`help_mail_req.jsp`). The dedicated DRM-HSC email system (`help_hsc_req.jsp`) currently covers observations only through `2021-07-05`. No autonomous FITS download or forced PSF photometry was executed for HSC. Requesting the Jan 2023 `NGC4258`/`NGC4220` shots (and historical `HSC-r2` templates) with a registered SMOKA account is the top follow-up step from this search.

### Other notable HSC matches and cross-archive overlap

- **SN 2022joj** (`d = 131.4 Mpc`, `SSP-Wide14H30`): 5 x 60 s `HSC-g` frames on `2022-05-01` (`M_limit_stacked = -12.10`), no in-window pre-baseline, 39 historical frames.
- **SN 2024sil** (`d = 339.4 Mpc`, `ACO399/ACO401`): 42 x 180 s `HSC-g/r2` frames, pre-baseline only.
- **SN 2023dyl** (`d = 195.5 Mpc`, `COSMOS UltraDeep field`): 18 x 300 s `HSC-i2` frames, pre-baseline only; also covered by DECam (82 exposures, sub-12-h).
- **ZTF overlap among HSC 38**: `SN 2025izc` (4 ZTF exp, sub-12-h), `SN 2024pbd` (4 ZTF exp, sub-12-h), and `SN 2022lxq` (3 ZTF exp, non-sub-12-h).
- **Data quality flags**: Four of the 38 targets carry `z_discrepancy_flag = True` (`SN 2020adeu`, `SN 2024pjj`, `SN 2025clw`, `SN 2020acmn`). Two targets matched non-science frames mis-tagged `OBJECT` (`SN 2020adeu` dome flats, `SN 2021zhx` `TEST` frames).
