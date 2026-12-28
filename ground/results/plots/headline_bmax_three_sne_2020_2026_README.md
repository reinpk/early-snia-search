# Headline B-Band Maximum Light-Curve Comparison (2020-2026 Subaru HSC)

Files:
- `headline_bmax_three_sne_2020_2026.png` (300 dpi raster figure)
- `headline_bmax_three_sne_2020_2026.pdf` (vector PDF figure)
- `headline_bmax_three_sne_2020_2026_bmax_fits.json` (SALT2 B-band maximum fit parameters)

## Data Sources

All three highlighted supernovae are placed on a uniform rest-frame phase axis (days since B-band maximum) using SALT2 (`sncosmo`) fits to ZTF g/r photometry:

1. **SN 2023agm** (`z = 0.063`, DM = 37.257, E(B-V)_MW = 0.013):
   - Early points: Subaru HSC-r2 forced PSF difference photometry (4 nights, Jan 14-17, 2023; `results/hsc_2023agm_summary.csv`), phases `-16.52` to `-13.69` d, M = `-14.33` to `-16.57`.
   - Rise/peak: ZTF g/r forced PSF photometry (`results/lightcurves/2023agm_ztf_forced_masked.csv`). SALT2 B-max = MJD `59975.15 +/- 0.36`.
2. **SN 2021sve** (`z = 0.0543`, DM = 36.920, E(B-V)_MW = 0.022):
   - Early points: Subaru HSC-g forced PSF difference photometry (2 exposures on 2021-07-04 separated by 3.07 h; `results/lightcurves/2021sve_hsc_epochs.csv`), phases `-13.90` and `-13.78` d, brightening from M = `-13.52` (14.7-sigma) to `-14.05` (10.4-sigma).
   - Rise/peak: Public ZTF g/r detections via ALeRCE (`ZTF21abkaoxe`, 26 points; `results/lightcurves/2021sve_ztf_alerce.csv`). SALT2 B-max = MJD `59414.06 +/- 0.14` (`x1 = -2.50`, fast decliner).
3. **SN 2021dlb** (`z = 0.033416`, DM = 35.830, E(B-V)_MW = 0.035):
   - Early point: Subaru HSC-r2 forced PSF difference photometry (2021-02-15; `results/lightcurves/2021dlb_hsc_epochs.csv`), phase `-17.01` d, M = `-13.72` (50.2-sigma).
   - Rise/peak: Public ZTF g/r detections via ALeRCE (`ZTF21aamgcrv`, 45 points; `results/lightcurves/2021dlb_ztf_alerce.csv`). SALT2 B-max = MJD `59278.20 +/- 0.09` (`x1 = +0.25`, normal Type Ia).
4. **Benchmark comparison curves**: Digitized from Ni et al. (2023, SN 2018aoz), showing SN 2018aoz (UBVri), SN 2011fe (g/V), SN 2018oh (K2), and SN 2017cbv (V) (`results/plots/digitize/ni2023_digitized_main_clean.csv`).

Script: `scripts/plot_headline_bmax_three_sne.py`.
