# Early TESS observations of nearby Type Ia supernovae, 2018-2026

## Executive summary

This search looked for previously unknown TESS full-frame-image observations of Type Ia supernovae at age < 2 days and fainter than M_V = -13.

No secure new detection meets both conditions.

- December 2020 to December 2026: 202 nearby confirmed SNe Ia with z <= 0.015. 21 of them fall on TESS silicon in 25 target-sector pairs. 14 of those pairs overlap the early window and were measured.
- July 2018 to November 2020: 31 included nearby confirmed SNe Ia after redshift revisions. Only SN 2018htt (Sector 4) and SN 2020ftl (Sector 23) overlap the discovery window in Sectors 1-31. SN 2018htt is off the science CCD. SN 2020ftl is already in Fausnaugh et al. 2023, and its early rise is lost to scattered light.
- The 16 SNe Ia that lacked a redshift in Rochester, BTS, and NED are all at z > 0.015. None were added to the nearby sample.
- SN 2023bee reproduces a known early TESS detection and is used as the pipeline check. Its early bins are bright, near M_V = -15.6.
- SN 2026gvk is detected at age < 2 days, but the early 24 h bin is M_V = -15.54, brighter than -13. The 24 h 3-sigma depth is M_V = -13.95.
- SN 2026ayz has no FFI timestamps from MJD 61055.239 to 61062.515. The interval [t_fl, t_fl + 2 d] = [61059.770, 61061.770] contains zero cadences. This is a hard archive gap, not a scattered-light rejection.
- SN 2023hym, a Type Iax, is the closest case. A 24 h bin at MJD 60072.500 has flux above the baseline. With the pipeline 24 h scatter, the formal SNR is 16.9, but that scatter comes from only 4 baseline bins and is too small. Sliding windows and a block bootstrap give a 24 h baseline sigma of about 0.23-0.26 e-/s, and the adopted SNR is 4.6. On the redshift distance the bin is M_V = -13.18, slightly brighter than -13. On the NED-D median host modulus it is M_V = -12.83, fainter than -13. The age is 1.18 d if alpha = 1.5, but 2.67 d if alpha is fixed at 2.5. It is not a secure normal-Ia detection of the target regime.

## Target selection and completeness

The December 2020 to December 2026 catalog contains 202 spectroscopically confirmed nearby SNe Ia, selected with z <= 0.015 so that stacked TESS FFIs can in principle reach M_V > -13. Distances use NED redshift-independent distances when z < 0.005 and those distances exist; otherwise they use the luminosity distance for flat LCDM with H0 = 70 and Om0 = 0.3. Galactic extinction is the IRSA Schlafly & Finkbeiner 2011 value, with A_V = 3.1 E(B-V).

Sixteen objects classified as SNe Ia in that period had no usable redshift in Rochester, BTS, or NED. Public TNS pages, ATels, AstroNotes, NED cones, and GLADE+ were checked. For 15 of the 16, the public TNS classification spectrum was cross-correlated against SNID templates. The cross-correlation recovered injected redshifts of 0.00, 0.03, and 0.08 as 0.0014, 0.0275, and 0.0788. These are template redshifts, not host spectroscopic redshifts.

| SN | adopted z | source |
| --- | --- | --- |
| 2020abqq | 0.040 | ATel 14263, Gelato fit z ~ 0.040; no public spectrum used here |
| 2021acnw | 0.066 | template cross-correlation 0.0658 +/- 0.0021 |
| 2022aaxy | 0.035 | template cross-correlation 0.0346 +/- 0.0016 |
| 2022zfx | 0.100 | template cross-correlation 0.1002 +/- 0.0068 |
| 2022fjy | 0.125 | template cross-correlation 0.1245, weak r = 0.205; GLADE+ photometric host z = 0.078 |
| 2022eym | 0.059 | template cross-correlation 0.0592 +/- 0.0086 |
| 2023bry | 0.205 | template cross-correlation 0.2045, emission-dominated spectrum, uncertain; TNS z = 0 is a placeholder |
| 2025osd | 0.116 | template cross-correlation 0.1164; GLADE+ photometric host z = 0.097 |
| 2025cnf | 0.080 | TNS AstroNote 2025-72, z = 0.08; cross-correlation 0.0775 |
| 2026pyl | 0.050 | template cross-correlation 0.0499 +/- 0.0010 |
| 2026oek | 0.152 | template cross-correlation 0.1516 +/- 0.0027 |
| 2026jjk | 0.120 | template cross-correlation 0.1202; GLADE+ host z = 0.075 and 0.173 |
| 2026anlq | 0.191 | template cross-correlation 0.1911, secondary cluster near 0.065; GLADE+ photometric z = 0.070 |
| 2026amwn | 0.073 | template cross-correlation 0.0728; GLADE+ photometric host z = 0.110 |
| 2026amkm | 0.047 | template cross-correlation 0.0470 +/- 0.0023 |
| 2026akql | 0.086 | template cross-correlation 0.0858; GLADE+ photometric host z = 0.099 |

The lowest adopted redshift is 0.035. None has z <= 0.015, so none was cross-matched for new photometry. Details are in `results/missing_redshift_resolved.csv`.

The 2018-07-01 to 2020-11-30 extension started from Rochester sn2018, sn2019, and sn2020, plus ZTF BTS and NED, with d <= 40 Mpc and z <= 0.01. The catalog file has 34 rows. Three were excluded after redshift revision:

- SN 2019bua: TNS/ZTF z = 0.07 and NED 0.0757. Rochester z = 0.01 came from an earlier SNID estimate.
- SN 2019vrg: ATel 13333 gives z = 0.14. The Rochester host redshift 0.007 is not the SN redshift.
- SN 2020ufe: AstroNote 2020-190, TNS, and BTS give z = 0.075. Rochester z = 0.0032 is not supported.

That leaves 31 included objects. SN 2018oh and SN 2018gv are before 2018-07-01 and before TESS science operations, which began on 2018-07-25.

Seven 2018-2020 objects lacked a compiled redshift. SN 2018lra is z = 0.025-0.031 in ATel 12343, and NED gives 0.028. SN 2020ntu has host z = 0.038 in ATel 13846. SN 2019lzt, SN 2019lzc, and SN 2019lvw have z = 0.193, 0.207, and 0.270 in the Rochester type string. SN 2020af has a TNS placeholder redshift; the nearby SN 2019zhs and IC 4552 are at z ~ 0.023, while a spectrum cross-correlation gives 0.0105 +/- 0.0044. It was not added as nearby. SN 2019cxt remains unresolved; the discovery magnitude is 19.4, and no TNS classification report was found.

## TESS cross-match

Coordinates were checked with tess-point, the MIT sector schedule, and MAST TESScut sector lists. A match requires the target to be on silicon and the sector to overlap the window around first light.

For Sectors 1-31, the only included objects whose sectors overlap the discovery window are:

| SN | sector | camera/CCD | distance | discovery MJD | notes |
| --- | --- | --- | --- | --- | --- |
| SN 2018htt | 4 | 2/3 | 37.4 Mpc | 58422.353 | MAST returned a cutout, but tess-point does not place it on Sector 4. The cutout center is in zero-filled pixels beyond the science columns. No photometry is possible. |
| SN 2020ftl | 23 | 1/3 | 31.4 Mpc | 58941.267 | On silicon. Published by Fausnaugh et al. 2023 and listed on MIT TessTransients. |

Other 2018-2020 objects are on silicon only months before or after discovery. SN 2019yvq is in Sectors 21 and 22, but Sector 21 starts 24 days after discovery, outside the wide window.

## Methodology

The pipeline is `src/run_photometry.py`.

1. Load the 41x41 TESScut FFI cutout.
2. Mask QUALITY != 0, non-finite cadences, and scattered-light spikes. The spike threshold is the background floor plus max(6 times the quiet noise, 10% of the floor, 8 e-/s).
3. Align cadences with bright TIC stars.
4. Build a reference from aligned quiet cadences in [t_ref - 30 d, t_ref - 4 d], with earlier quiet cadences as a fallback when the sector starts too late.
5. Subtract the reference, correct column straps, and subtract a 9x9 median-filter background.
6. Measure forced PRF photometry with Gaussian sigma 0.85 px and aperture radius 2.5 px. Scale by isolated TIC stars when at least two calibrators exist.
7. Bin by median in non-overlapping 2, 6, 12, and 24 h bins.
8. Measure the baseline offset and empirical scatter from the pre-explosion bins. sigma_emp is the larger of the MAD sigma and the clipped RMS.
9. Fit f = A (t - t_fl)^alpha with alpha between 1.5 and 2.5 when a rise is detected.
10. Convert flux with m_T = -2.5 log10(flux) + 20.44, A_T = 0.62 A_V, and M_V = M_T + (V - T), with V - T = 0.

A candidate early detection requires a rising >= 3-sigma sequence or a >= 5-sigma bin inside [t_fl, t_fl + 2 d], plus M_V > -13, and a difference-image stamp consistent with a point source at the SN position.

## SN 2023bee validation

SN 2023bee, Sector 61, is the published early TESS detection of Wang et al. (arXiv:2305.03779). The pipeline detects the rise. The fitted t_fl is MJD 59974.928 +/- 0.326. Early coverage is only 19.9% of the < 2 d window, but the measured early bins are strong: the maximum early 24 h SNR is 253, at M_V = -15.60. The 24 h 3-sigma depth is M_V = -10.78, so the field is deep enough for M_V > -13, but this supernova was already brighter than -13 in the early bins that were measured. The detection itself validates the difference photometry.

## Results by target

Empirical depths below are the 3-sigma limiting M_V of the early window. More negative means the limit is brighter, so the observation is less deep.

| SN | sector | type | d (Mpc) | early coverage | 24 h 3-sigma limit M_V | early result |
| --- | --- | --- | --- | --- | --- | --- |
| SN 2020ftl | 23 | Ia | 31.4 | formal 1.0, but see text | -15.20 | published; early rise in scattered light |
| SN 2018htt | 4 | Ia | 37.4 | none | — | off science silicon |
| SN 2023bee | 61 | Ia | 28.8 | 0.20 | -10.78 | known early detection, M_V ~ -15.6 |
| SN 2026ayz | 99 | Ia-91T | 38.8 | 0.00 | -12.39 | no FFIs in the early window |
| SN 2025yii | 97 | Ia | 48.9 | 0.78 | -14.34 | no early detection |
| SN 2026gvk | 100 | Ia | 60.6 | 0.00 | -13.30 | no early coverage in this sector |
| SN 2026gvk | 101 | Ia | 60.6 | 0.99 | -13.95 | detected at < 2 d, 24 h M_V = -15.54 |
| SN 2026amms | 111 | Ia | 62.4 | 0.72 | -16.02 | no early detection |
| SN 2026afco | 109 | Ia | 60.2 | 0.00 | -16.56 | no early coverage |
| SN 2025siq | 94 | Ia | 63.3 | 1.00 | -14.35 | 12 h max early SNR 3.14, M_V = -14.32; not faint enough |
| SN 2025wmj | 95 | Ia-91bg | 45.9 | 0.00 | -17.02 | no early coverage |
| SN 2021dov | 34 | Ia | 55.3 | 0.00 | -14.97 | no early coverage |
| SN 2022abwi | 59 | Ia | 24.5 | 0.00 | -13.83 | no early coverage |
| SN 2023hym | 65 | Iax | 43.4 | 1.00 | -11.30 pipeline | see tightened analysis |
| SN 2023bsr | 61 | Iax | 43.2 | 0.74 | -15.36 | 3-sigma bins, but M_V ~ -15.4 |
| SN 2023bsr | 62 | Iax | 43.2 | 1.00 | -14.44 | no significant early excess |

The pipeline 24 h limit for SN 2023hym, M_V = -11.30, uses the underestimated 4-bin scatter. It should not be treated as the real depth.

### SN 2020ftl

Our reduction detects the later rise, but the fitted t_fl of MJD 58933.09 is not reliable. Good cadences end at MJD 58940.349, before discovery at MJD 58941.267, and the next good cadence is MJD 58946.849, 5.58 days after discovery. The intervening cadences are mostly QUALITY = 2048 or rejected as scattered light, with a 1.0 day timestamp gap from MJD 58940.349 to 58941.349. Fausnaugh et al. 2023 include SN 2020ftl in Sector 23 and discuss it as a false-positive companion-interaction candidate caused by red noise and/or data gaps. It is not a new early detection.

### SN 2026ayz gap

`src/recover_2026ayz_gap.py` separates three cases.

- Hard gaps with no FFI timestamp: MJD 61052.139 to 61052.352 (0.213 d), MJD 61055.239 to 61062.515 (7.276 d, about 3142 missing 3.33 min cadences), and MJD 61066.691 to 61066.904 (0.213 d).
- The requested interval MJD 61055.2-61062.5 contains 17 cadences, all at the leading edge, MJD 61055.202-61055.239. Nine have QUALITY = 0 and are good. Eight have QUALITY = 32, the momentum-dump flag. None were rejected only by the scattered-light cut.
- Scattered-light intervals in this sector are MJD 61045.611-61048.734 and MJD 61070.388-61073.279, outside the early window.

The fitted t_fl is MJD 61059.770. There are zero FFI timestamps in [61059.770, 61061.770]. The first cadence after the gap is MJD 61062.515, age 2.745 d, with pipeline flux about 20 e-/s. The flux corresponding to M_V = -13 is 1.40 e-/s, so that first post-gap point is already much brighter than the target regime.

Local degree-2 and degree-3 polynomial backgrounds, with an annulus background mask and column-strap subtraction, were measured on the cadences that exist. They track the post-gap rise, with a flux scale offset relative to the pipeline, but they cannot reconstruct missing timestamps. The < 2 d, M_V > -13 cadences are not recoverable from this cutout.

Outputs: `results/SN2026ayz_gap_recovery.csv`, `results/SN2026ayz_gap_summary.csv`, `plots/SN2026ayz_S0099_gap_analysis.png`.

### SN 2026gvk

Sector 101 covers the early window. The rise is detected. The maximum early 24 h SNR is 13.0, at M_V = -15.54. The 24 h 3-sigma depth is M_V = -13.95. This is an early detection, but it is brighter than M_V = -13.

### SN 2023hym

SN 2023hym is classified SN Iax[02cx-like], alias DLT23k, host ESO 271-G22, z = 0.010064. It is in Sector 65. The reference uses 1293 quiet cadences from MJD 60068.246 to 60071.237. No star calibration was available, so the flux scale is 1.0. Early coverage is complete: 864 of 864 cadences.

The power-law fit on 2 h bins gives t_fl = MJD 60071.318 and alpha = 1.50, at the lower bound. A residual bootstrap gives t_fl median 60071.289, with 16-84% range 60070.911 to 60071.470. Fixing alpha changes t_fl:

| alpha | t_fl (MJD) |
| --- | --- |
| 1.5 | 60071.318 |
| 2.0 | 60070.612 |
| 2.5 | 60069.831 |

Baseline cadence autocorrelation drops below 1/e at lag 1. The integral correlation time is 0.62 cadences, about 0.035 h. The cadence noise is close to white. The problem with the 24 h baseline is the small number of independent bins, not a long correlation time. Allan deviations on the baseline are 0.67, 0.58, 0.52, and 0.35 e-/s at 2, 6, 12, and 24 h.

| bin | pipeline sigma | block-bootstrap sigma | sliding MAD, baseline only | adopted sigma | pipeline baseline bins |
| --- | --- | --- | --- | --- | --- |
| 2 h | 0.739 | 0.699 | 0.711 | 0.739 | 36 |
| 6 h | 0.640 | 0.506 | 0.537 | 0.640 | 12 |
| 12 h | 0.283 | 0.346 | 0.394 | 0.405 | 6 |
| 24 h | 0.072 | 0.227 | 0.252 | 0.264 | 4 |

The pipeline 24 h sigma of 0.072 is not credible next to the 12 h sigma. The adopted 24 h sigma is the sliding-window MAD, 0.264 e-/s.

Early bins, ages relative to the alpha = 1.5 fit:

| bin | MJD | age (d) | flux - offset | adopted SNR | M_V, redshift distance | M_V, NED-D median |
| --- | --- | --- | --- | --- | --- | --- |
| 12 h | 60072.250 | 0.93 | 0.673 | 1.66 | -12.53 | -12.18 |
| 12 h | 60072.750 | 1.43 | 1.464 | 3.61 | -13.37 | -13.02 |
| 24 h | 60072.500 | 1.18 | 1.224 | 4.63 | -13.18 | -12.83 |

If alpha = 2.0, the 24 h bin age is 1.89 d. If alpha = 2.5, the 24 h bin age is 2.67 d, outside the < 2 d window.

Distance: the catalog modulus is 33.189 from the redshift distance 43.4 Mpc. NED-D lists 13 distances for ESO 271-G 022, mostly Tully-Fisher. The median modulus is 32.84, the mean is 32.87, the standard deviation is 0.19, and the range is 32.57 to 33.14. A 300 km/s peculiar velocity at cz = 3017 km/s corresponds to 0.216 mag. The color term used here is V - T = 0.0 +/- 0.25. Combining flux, NED-D scatter, peculiar velocity, and color gives about 0.45 mag uncertainty on the 24 h M_V.

Difference stamps show a compact excess near the SN in the early and later stacks. The strongest off-center early-stamp pixel within 8 px is 5.5 px away and negative, consistent with a residual dipole or neighbor rather than the SN itself. Smaller apertures, scaled to the pipeline flux on the later rise, keep the 24 h early flux near 1.2-1.6 e-/s. They do not turn the event into a clearly fainter, cleaner detection. See `results/SN2023hym_aperture_tests.csv`.

Literature: arXiv searches for "2023hym" and "DLT23k" returned no records. TNS lists AstroNote 2023-118 (2023TNSAN.118....1H), an ePESSTO+ classification note, with no TESS light curve. SN 2023hym is not in the Fausnaugh et al. 2023 sample table. It is listed on the MIT TessTransients Sector 65 supernova page as a public light curve. Magee et al., arXiv:2506.02118, on early light curves of type Iax supernovae, does not mention 2023hym or DLT23k. No peer-reviewed TESS analysis of this object was found.

Outputs: `results/SN2023hym_tight_analysis.json`, `results/SN2023hym_early_bins.csv`, `plots/SN2023hym_S0065_publication.png`.

## Literature comparison

Published TESS SN Ia samples used here are Fausnaugh et al. 2021 (ApJ 908, 51; arXiv:1904.02171; Sectors 1-6), Fausnaugh et al. 2023 (ApJ 956, 108; arXiv:2307.11815), and Wang et al. on SN 2023bee (arXiv:2305.03779). MIT TessTransients provides public quicklook light curves.

- SN 2018htt is not in Fausnaugh et al. 2021, not in the Fausnaugh et al. 2023 sample, and not on the MIT Sector 4 pages. It is also off the science pixels, so it is not a missed detection.
- SN 2020ftl is in Fausnaugh et al. 2023 and on MIT TessTransients Sector 23.
- SN 2023bee is the Wang et al. early-excess object.
- SN 2023hym has a public MIT light curve, but no published early-time TESS analysis was found.
- Later sectors, including SN 2026ayz and SN 2026gvk, are outside the MIT TessTransients pages that cover Sectors 1-92, and no TESS paper was found for them in the earlier literature tagging.

## Takeaways and next steps

The search did not find a new, secure TESS observation of a normal SN Ia at age < 2 days and M_V > -13.

The limiting factors are concrete. Some nearby events miss the early window because of downlink gaps or scattered light. SN 2026ayz is the clearest case: the first two days are simply absent from the FFI archive. Other early detections, including SN 2023bee and SN 2026gvk, are already brighter than M_V = -13 when they are measurable. SN 2023hym is close, but it is a Type Iax, its 24 h significance drops to about 4.6 sigma once the baseline scatter is measured with overlapping windows and a block bootstrap, and both its absolute magnitude and its age depend on distance and rise index.

Useful next steps are a host-distance choice for ESO 271-G22 agreed in advance, an independent reduction of SN 2023hym, and a check of whether any non-FFI TESS products exist for the Sector 99 gap. Those products were not used here.
