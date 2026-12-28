# Headline B-Band Maximum Light-Curve Comparison (2020-2026 Subaru HSC)

Files:
- `headline_bmax_three_sne_2020_2026.png` (300 dpi raster figure)
- `headline_bmax_three_sne_2020_2026.pdf` (vector PDF figure)
- `headline_bmax_three_sne_2020_2026_bmax_fits.json` (SALT2 B-band maximum fit parameters for the 3 detections and the 4 upper-limit targets)
- `upper_limit_targets_bmax_fits.json` (full SALT2 fit output for the 4 upper-limit targets)

## Data Sources

All supernovae are placed on a uniform rest-frame phase axis (days since B-band maximum) using SALT2 (`sncosmo`) fits to ZTF g/r photometry:

1. **SN 2023agm** (`z = 0.063`, DM = 37.257, E(B-V)_MW = 0.013):
   - Early points: Subaru HSC-r2 forced PSF difference photometry (4 nights, Jan 14-17, 2023; `results/hsc_2023agm_summary.csv`), phases `-16.52` to `-13.69` d, M = `-14.33` to `-16.57`.
   - Rise/peak: ZTF g/r forced PSF photometry (`results/lightcurves/2023agm_ztf_forced_masked.csv`). SALT2 B-max = MJD `59976.07 +/- 0.10`.
2. **SN 2021sve** (`z = 0.0543`, DM = 36.920, E(B-V)_MW = 0.022):
   - Early points: Subaru HSC-g forced PSF difference photometry (2 exposures on 2021-07-04 separated by 3.07 h; `results/lightcurves/2021sve_hsc_epochs.csv`), phases `-13.90` and `-13.78` d, brightening from M = `-13.52` (14.7-sigma) to `-14.05` (10.4-sigma).
   - Rise/peak: Public ZTF g/r detections via ALeRCE (`ZTF21abkaoxe`, 26 points; `results/lightcurves/2021sve_ztf_alerce.csv`). SALT2 B-max = MJD `59414.06 +/- 0.14` (`x1 = -2.50`, fast decliner).
3. **SN 2021dlb** (`z = 0.033416`, DM = 35.830, E(B-V)_MW = 0.035):
   - Early point: Subaru HSC-r2 forced PSF difference photometry (2021-02-15; `results/lightcurves/2021dlb_hsc_epochs.csv`), phase `-17.01` d, M = `-13.72` (50.2-sigma).
   - Rise/peak: Public ZTF g/r detections via ALeRCE (`ZTF21aamgcrv`, 45 points; `results/lightcurves/2021dlb_ztf_alerce.csv`). SALT2 B-max = MJD `59278.20 +/- 0.09` (`x1 = +0.25`, normal Type Ia).
4. **Benchmark comparison curves**: Digitized from Ni et al. (2023, SN 2018aoz), showing SN 2018aoz (UBVri), SN 2011fe (g/V), SN 2018oh (K2), and SN 2017cbv (V) (`results/plots/digitize/ni2023_digitized_main_clean.csv`).

## Deep Upper-Limit Targets (non-detections)

The four deep upper-limit targets are plotted as downward triangles with a short downward arrow. Each marker is the vetted 5-sigma stacked limit from `results/hsc_batch_deep_upper_limits.csv`. The markers are not connected by lines, because they are non-detections.

Each target is anchored on the B-max axis with the same SALT2 procedure as the detections: `sncosmo` SALT2 fit to public ZTF g/r detections from ALeRCE, with free `t0`, `x0`, `x1`, `c` and fixed redshift. B-max is the MJD when the fitted model is brightest in the Bessell B band. The phase is `(MJD - MJD_Bmax) / (1 + z)`. No first-light offset was needed.

| Target | Filter | UT date | MJD | Age vs catalog t_fl (d) | ZTF object | SALT2 B-max (MJD) | Phase vs B-max (d) | 5-sigma limit (AB) | M_V 5-sigma limit |
|---|---|---|---|---|---|---|---|---|---|
| SN 2022joj | HSC-g | 2022-05-01 | 59700.47 | -1.77 | ZTF22aajijjf | 59722.44 +/- 0.11 | -21.33 +/- 0.11 | 24.52 | > -11.19 |
| SN 2022lxq | HSC-g | 2022-05-30 | 59729.46 | +0.26 | ZTF22aamtomc | 59750.86 +/- 0.07 | -21.04 +/- 0.07 | 23.38 | > -10.99 |
| SN 2022lxq | HSC-g | 2022-05-31 | 59730.45 | +1.23 | ZTF22aamtomc | 59750.86 +/- 0.07 | -20.07 +/- 0.07 | 23.24 | > -11.14 |
| SN 2023eqp | HSC-g | 2023-03-25 | 60028.37 | +1.65 | ZTF23aaeaptm | 60045.74 +/- 1.27 | -16.81 +/- 1.23 | 23.22 | > -12.64 |
| SN 2023jdk | HSC-z | 2023-05-14 | 60078.43 | +0.91 | ZTF23aakprat | 60095.57 +/- 0.25 | -15.24 +/- 0.22 | 22.71 | > -15.84 |

Notes:
- The catalog first light (`est_t_fl_mjd`) is a proxy (discovery MJD - 5 d). The ages vs first light are therefore approximate. The B-max phases use the measured SALT2 B-max, so they do not depend on this proxy.
- SN 2023eqp: ZTF detected this supernova only from MJD 60042.3, about 4.5 rest-frame days before SALT2 t0. The rise is not sampled. The fit is stable for different start values, but the B-max uncertainty is larger (+/- 1.27 d, or +/- 1.23 rest-frame days in phase). The fitted model predicts r = 21.2 at the ZTF non-detection on MJD 60029.43 (limit 20.4), so the fit agrees with that non-detection.
- SN 2022joj: the SALT2 fit has chi2/ndof = 3.7, but the B-max uncertainty is small (+/- 0.11 d).
- Y-axis values: the limits are plotted at the vetted M_V values. For the HSC-g limits, M_V differs from the band absolute magnitude by only 0.01 mag. For SN 2023jdk (HSC-z), the early band-to-V offset is +0.30 mag, so the z-band absolute limit is -16.13. The plotted value is the M_V limit, -15.84.
- The x-axis now starts at -23.8 d (before: -20 d), so that the limits at -21.3 d and -21.0 d are visible.

Scripts:
- `scripts/fit_bmax_upper_limit_targets.py` fits the B-max of the 4 upper-limit targets and writes `results/lightcurves/<sn>_ztf_alerce.csv` and `results/plots/upper_limit_targets_bmax_fits.json`.
- `scripts/plot_headline_bmax_three_sne.py` makes the figure and writes the JSON file.
