# Subaru HSC Batch Forced-Photometry Results (16 Remaining 2020-2026 Early Type Ia Candidates)

Prepared: 2026-12-27 21:25 MST.

## Plain-Language Summary

- We reduced 15 of the 16 Subaru HSC targets using the SN 2023agm forced-photometry pipeline (Pan-STARRS DR2 2nd-order astrometry, sigma-clipped pre-explosion templates, Gaussian PSF matching, forced Moffat-PSF photometry, rolling <12 h stacking, and empirical noise vetting).
- One target (SN 2020adeu) failed because all 6 SMOKA science frames are On-Axis Dome Flat calibration exposures mislabeled as OBJECT in SMOKA (and its 1 template frame is TEST). No usable sky imagery exists for SN 2020adeu.
- **Strict candidates (age < 2 d AND M_V > -13): 0.** None of the 15 reduced targets is a vetted detection fainter than M_V = -13.
- **Notable near-misses (real early pre-discovery detections just brighter than M_V = -13): 2.**
  - **SN 2021sve (HSC-g, 2021-07-04)**: Real 14.1-sigma point-source detection on blank pre-explosion sky, 3.9 days before discovery (rest-frame age +1.06 d vs catalog t_fl). Stack magnitude is g = 23.29 AB (M_V = -13.71). Across the two 50 s frames separated by 3.07 hours, the supernova brightened from g = 23.47 (M_V = -13.53, 14.7-sigma) to g = 22.94 (M_V = -14.06, 10.4-sigma). That is a real-time intra-night rise only 0.53 mag brighter than M_V = -13.
  - **SN 2021dlb (HSC-r2, 2021-02-15)**: Real 50.2-sigma point-source detection on blank pre-explosion sky, 4.8 days before discovery (rest-frame age +0.20 d vs catalog t_fl). Magnitude is r2 = 22.19 AB (M_V = -13.73), only 0.73 mag brighter than M_V = -13.
- **Other vetted pre-discovery detections (brighter than M_V = -16): 3.**
  - **SN 2022mbh (HSC-g, 2022-05-30)**: 108.0-sigma detection (g = 20.63 AB, M_V = -16.13, 5.9 d pre-discovery; single pre-explosion template).
  - **SN 2021apd (HSC-z, 2021-01-07)**: 10.7-sigma detection (z = 21.60 AB, M_V = -16.44, 5.9 d pre-discovery; all 3 epochs consistent; its 2 HSC-r2 shots fell off-chip after PS1 astrometry).
  - **SN 2022jdt (HSC-g, 2022-04-27)**: 92.4-sigma detection (g = 21.57 AB, M_V = -16.97, 3.8 d pre-discovery; both 60 s frames agree to 0.003 mag).
- **Disqualified host-core artifact: 1.** SN 2022mdz (HSC-g, 2022-05-31) showed a 39.3-sigma stack residual, but its 3 frames taken 37 minutes apart swung from +97.0 uJy to +13.7 uJy to -10.8 uJy with a strong host-galaxy core dipole in the difference image. We reject it as a host-subtraction artifact.
- **Deep pre-explosion upper limits: 4 targets** (SN 2022joj M_V > -11.19, SN 2022lxq M_V > -10.99 and -11.14, SN 2023eqp M_V > -12.64, SN 2023jdk M_V > -15.84).
- **No-template targets (provisional direct photometry only, not difference-imaged): 5 targets** (SN 2022oie, SN 2024pjj, SN 2022lov, SN 2025jyw had no same-filter HSC template in SMOKA; SN 2023ema had 1 template frame that failed astrometry).

## Ranked Results Table (<12 h Stacks)

| Target | Filter | Bin (UTC) | N_exp | Tmpl | Age vs t_fl (d) | SNR (Thr) | Mag AB / 5s Lim | M_V / 5s Lim | Classification |
|---|---|---|---:|---:|---:|---:|---|---|---|
| SN 2021sve | HSC-g | 2021-07-04_b1 | 2 | 2 pre | +1.06 | 14.1 (5.0) | 23.29 | -13.71 | early_bright_detection |
| SN 2021dlb | HSC-r2 | 2021-02-15_b1 | 1 | 2 pre | +0.20 | 50.2 (5.0) | 22.19 | -13.73 | early_bright_detection |
| SN 2022mbh | HSC-g | 2022-05-30_b1 | 2 | 1 pre | -0.85 | 108.0 (5.0) | 20.63 | -16.13 | early_bright_detection |
| SN 2021apd | HSC-z | 2021-01-07_b1 | 3 | 2 pre | -0.89 | 10.7 (5.0) | 21.60 | -16.44 | early_bright_detection |
| SN 2022jdt | HSC-g | 2022-04-27_b1 | 2 | 2 pre | +1.08 | 92.4 (5.0) | 21.57 | -16.97 | early_bright_detection |
| SN 2022joj | HSC-g | 2022-05-01_b1 | 2 | 7 pre | -1.77 | 0.8 (9.5) | >24.52 | >-11.19 | upper_limit |
| SN 2023eqp | HSC-g | 2023-03-25_b1 | 2 | 3 pre | +1.65 | 1.9 (6.1) | >23.22 | >-12.64 | upper_limit |
| SN 2023jdk | HSC-z | 2023-05-14_b1 | 1 | 4 pre | +0.91 | 2.3 (5.0) | >22.71 | >-15.84 | upper_limit |
| SN 2022lxq | HSC-g | 2022-05-30_b1 | 1 | 2 pre | +0.26 | -37.7 (5.0) | >23.38 | >-10.99 | upper_limit |
| SN 2022lxq | HSC-g | 2022-05-31_b2 | 1 | 2 pre | +1.23 | -3.7 (5.0) | >23.24 | >-11.14 | upper_limit |
| SN 2022mdz | HSC-g | 2022-05-31_b1 | 3 | 2 pre | -0.84 | 39.3 (13.2) | >22.93 | >-14.63 | host_residual_artifact |
| SN 2023ema | HSC-g | 2023-03-26_b1 | 3 | none | -1.77 | 1.7 (5.0) | >19.75 | >-17.23 | no_template_provisional |
| SN 2025jyw | EB-gri | 2025-05-02_b1 | 2 | none | -0.01 | 11.0 (5.0) | >21.01 | >-15.54 | no_template_provisional |
| SN 2022oie | HSC-z | 2022-06-28_b1 | 3 | none | -1.89 | 367.0 (5.0) | >23.52 | >-12.09 | no_template_provisional |
| SN 2024pjj | HSC-z | 2024-07-06_b1 | 1 | none | -0.76 | 18.1 (5.0) | >22.21 | >-15.87 | no_template_provisional |
| SN 2022lov | HSC-g | 2022-05-26_b1 | 1 | none | +0.25 | 42.8 (5.0) | >22.62 | >-15.52 | no_template_provisional |
| SN 2020adeu | HSC-g, HSC-Y | - | 0 | 0 | - | - | - | - | failed_non_sky_dome_flats |

## Notes on Outputs and Files

- Per-target light curves: `results/lightcurves/<sn_id>_hsc_epochs.csv` and `results/lightcurves/<sn_id>_hsc_stacked.csv`.
- Combined summary tables: `results/hsc_batch_photometry_summary.csv` (stacked bins) and `results/hsc_batch_photometry_epochs.csv` (single epochs).
- Visual diagnostic cutouts: `results/plots/SN_<sn_id>_*_diag.png` (inspected for all 6 difference-imaged detections/artifacts).
- All FITS files remain under `data/hsc_batch_frames/`, which is listed in `.gitignore`.

## Deep Early Upper Limits (Vetted 5-Sigma Stacked Non-Detections)

These deep template-subtracted non-detections place direct constraints on early Type Ia rise and shock-interaction models:

| Target | Filter | UT Date | MJD | Rest Age vs t_fl (d) | Pre-Discovery (d) | Exposures | 5-Sigma Mag Limit (AB) | 5-Sigma M_V Limit |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: |
| SN 2022joj | HSC-g | 2022-05-01 | 59700.47 | -1.8 | 6.6 | 2x60s | g > 24.52 | M_V > -11.19 |
| SN 2022lxq | HSC-g | 2022-05-30 | 59729.46 | +0.26 | 4.7 | 70s | g > 23.38 | M_V > -10.99 |
| SN 2022lxq | HSC-g | 2022-05-31 | 59730.45 | +1.23 | 3.7 | 70s | g > 23.24 | M_V > -11.14 |
| SN 2023eqp | HSC-g | 2023-03-25 | 60028.37 | +1.65 | 3.2 | 2x50s | g > 23.22 | M_V > -12.64 |
| SN 2023jdk | HSC-z | 2023-05-14 | 60078.43 | +0.91 | 3.5 | 80s | z > 22.71 | M_V > -15.84 |
