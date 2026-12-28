# Kepler and K2 Target Pixel File cross-match for Type Ia supernovae, 2009-2018

This note gives the result of the pixel-mask check. Times are MJD unless stated otherwise.

## Scope

- Input catalog: `snia_catalog_2009_2018.csv`. It has 4,414 spectroscopically confirmed Type Ia supernovae.
- Footprint and date pre-filter: `kepler_k2_prefilter.csv`. It has 44 supernovae.
- MAST cone summary: `kepler_k2_cone_summary.csv`. It has the same 44 supernovae plus 2 control supernovae (2016jhr, 2017fzw).
- Time-overlapping Kepler/K2 timeseries cone matches: 38 rows for 18 supernovae. After removal of HLSP duplicates, 32 rows remain.
- This step did not rebuild the catalog, the pre-filter, or the cone search.

## Data access

The MAST invoke API (`Mast.Caom.Products`) did not answer from this computer. Requests timed out after 20 s, 30 s, and 60 s.
The Target Pixel Files were downloaded from the public MAST archive file tree instead:
`https://archive.stsci.edu/missions/k2/target_pixel_files/` and `https://archive.stsci.edu/missions/kepler/target_pixel_files/`.
Every request used `requests` with an explicit timeout. All 111 long-cadence TPF files downloaded. They are in `fits_cache/`.
For Kepler prime, each target has one TPF per quarter. Only the quarter that overlaps the supernova window was used for the pixel decision. All quarters were checked.

## Pixel check

For each TPF, the SN position was mapped to stamp pixels with the WCS in the APERTURE extension.
A hit needs all of these:
- the rounded pixel is inside the stamp,
- the aperture mask bit 1 is set (pixel collected),
- the FLUX cube is finite at that pixel.

Result: 15 supernovae fall on collected pixels. They are on 17 TPF files.
Three supernovae have time-overlapping cone matches but no pixel hit:
- SN 2009hw (Kepler prime). The closest stamp, KIC 7817318, misses the SN by 2.35 pixels.
- SN 2017jd. The stamp misses the SN by 18.1 pixels.
- SN 2018ghr. The stamp misses the SN by 3.75 pixels.

## Light curves

- Apertures: 1x1 and 3x3, centered on the SN pixel.
- The local background is the median of collected pixels at 3 or more pixels from the SN pixel. It is subtracted.
- Cadences with bad pointing flags are removed.
- K2 roll motion is decorrelated against POS_CORR1 and POS_CORR2 with a cubic model. The model is fit on the first half of the pre-discovery baseline. If no pre-discovery baseline exists, the last 30% of the campaign is used.
- Curves are binned to 6 hours and 12 hours.
- Kp = 25.3 - 2.5 log10(flux in e-/s). M_V is approximated as Kp - distance modulus - A_V. A_V = 3.1 E(B-V), with E(B-V) from the IRSA SFD query.
- Kp is not the same as V. Treat M_V as approximate.
- The 3x3 aperture is the main aperture. The 1x1 aperture misses PSF wings.
- First light is estimated from the K2 curve. It is the first 6-h bin after which the flux stays above 3 sigma for at least 1 day. It is not a published explosion time.

## Pixel hits

| SN | Campaign | EPIC | z | Distance (Mpc) | K2 light curve | Literature |
|---|---|---|---|---|---|---|
| SN 2018oh | C16 | 228682548; 251809283; 251809520 | 0.012 | 51.9 | detected, rise covered | published K2 light curve |
| SN 2018agk | C17 | 251502099 | 0.026 | 114.1 | detected, rise covered | published K2 light curve |
| KSN2015a | C5 | 211394078 | 0.034 | 149.4 | detected, rise covered | K2 discovery in ATel 7664; no K2 light-curve paper found |
| SN 2017ejc | C14 | 248756699 | 0.049 | 217.0 | detected, decline only | ATel 10539 links it to C14 galaxy EPIC 248756699 |
| SN 2017jc | C12 | 246344673 | 0.080 | 363.3 | detected, rise covered | ATel 9973 links it to a Kepler C12 galaxy |
| SN 2018bft | C17 | 212821494 | 0.075 | 339.4 | probable detection, uncertain | ATel 11663, KEGS name C17-0118 |
| SN 2018fou | C19 | 246457330 | 0.090 | 411.5 | detected, late only | ATel 12036 says observed by K2 in C19 |
| SN 2018ha | C16 | 251385707 | 0.061 | 273.3 | not detected | ATel 11344, KEGS name C16-0061 |
| SN 2018nt | C16 | 251305639 | 0.038 | 167.5 | not detected | ATel 11344, KEGS name C16-0043 |
| SN 2017flo | C14 | 248797697 | 0.079 | 356.3 | detected, rise covered | no Kepler/K2 publication found |
| SN 2017gfg | C15 | 204281574 | 0.100 | 460.3 | detected, decline only | no Kepler/K2 publication found |
| SN 2017hbf | C15 | 250001081 | 0.038 | 167.5 | detected, rise covered | no Kepler/K2 publication found |
| SN 2017iws | C16 | 211559048 | 0.091 | 416.3 | not detected | no Kepler/K2 publication found |
| SN 2018alh | C17 | 212745249 | 0.064 | 287.4 | detected, rise covered | no Kepler/K2 publication found |
| SN 2018yi | C17 | 212775588 | 0.055 | 245.3 | detected, decline only | no Kepler/K2 publication found |

Most hits are on targeted galaxy pixels. The target coordinate is within 8 arcsec of the SN.
SN 2018fou is different. The SN is 25.4 arcsec from the target EPIC 246457330, but it still falls on a collected edge pixel of that stamp.
SN 2018oh EPIC 251809520 is 18.3 arcsec from the SN. The SN falls on the edge of that stamp.

The literature check used arXiv, INSPIRE, Crossref, ATel pages, and web search. ADS full-text search needs a token and was not used.
"No publication found" means that this search found none. It does not prove that none exists.
Wang et al. (arXiv:2108.13607) says that K2 observed 8 spectroscopically classified SNe Ia from before explosion to after peak, and cites "Villar et al. in prep". This check did not find that sample paper.

## Early-time test

The science cut is rest-frame age < 2 days and M_V > -13.

No pixel hit meets this cut.

Early windows with a detected rise, brightest 6-h 3x3 bin in the window:
- SN 2018oh: M_V about -16.2 on EPIC 228682548. The first bin of the rise is about -13.5.
- SN 2018agk: M_V about -14.7. The first bin of the rise is about -13.3.
- SN 2017flo: M_V about -15.8.
- SN 2017hbf: M_V about -17.0.
- SN 2017jc: M_V about -17.2.
- SN 2018alh: M_V about -16.3.
- KSN2015a: M_V about -16.7. The first-light estimate is uncertain because the baseline is not flat.
- SN 2018bft: M_V about -16.3. The detection is uncertain because of K2 systematics.

These early points are brighter than M_V = -13.

The 6-h 5-sigma limits in 3x3 are between M_V -11.8 and -17.7.
Only SN 2018oh has a limit fainter than -13 (about -11.8). SN 2018oh is detected in its early window, so this limit does not apply there.
SN 2018agk has a limit of about -13.2.

SN 2017ejc, SN 2017gfg, SN 2018yi, and SN 2018fou have K2 data only after the early window.
SN 2017iws, SN 2018ha, and SN 2018nt show no SN detection.

## Files

- `kepler_k2_snia_crossmatch.csv`: final summary, one row per pre-filter SN plus 2 controls.
- `kepler_k2_pixel_check.csv`: one row per SN and TPF file.
- `tpf_download_manifest.csv`: download list.
- `kepler_k2_lc_metrics.csv`, `kepler_k2_early_window.csv`: light-curve metrics.
- `lc/`: light curves. `plots/`: light-curve plots.
- Scripts: `scripts/08_fetch_tpf.py`, `scripts/09_pixel_check.py`, `scripts/10_extract_lc.py`, `scripts/11_detrend_metrics.py`, `scripts/12_early_window.py`, `scripts/13_summary.py`.


## B-band maximum chart of the seven K2 rises

`plot_k2_seven_rises_bmax.py` plots the 6-hour 3x3 K2 curves of the seven Type Ia supernovae with a covered rise.

- `k2_seven_rises_bmax.png`: full chart, rest-frame -29.5 to +15 d from B-band maximum.
- `k2_seven_rises_bmax_zoom_m20_m13.png`: early-rise zoom, rest-frame -20 to -13 d.
- `k2_seven_rises_bmax_summary.csv`: t_Bmax, source, earliest detection, and peak M_V.
- `k2_seven_rises_bmax_points.csv`: plotted 6-hour bins.

The x-axis is rest-frame days from B-band maximum. The y-axis is M_V, with Kp treated as approximate V.
Solid lines and circles are the published K2 curves (SN 2018oh, SN 2018agk). Dashed lines and squares are the newly extracted curves.
Downward triangles are 5-sigma upper limits for 6-hour bins before the rise.
A detection is a 6-hour bin at or after the rise start with flux >= 3 sigma.
K2 roll-dropout bins are omitted. A dropout is a local dip below 75% of the neighboring detections.

B-band maximum:

| SN | t_Bmax (MJD) | Source |
|---|---|---|
| SN 2018oh | 58162.7 | Li et al. 2019; Shappee et al. 2019 |
| SN 2018agk | 58204.178 | Wang et al. 2021, SALT2 |
| KSN2015a | 57190.49 | K2 peak + offset 0.0 d |
| SN 2017hbf | 58030.39 | K2 peak + offset 0.0 d |
| SN 2018alh | 58209.95 | K2 peak + offset 0.0 d |
| SN 2017flo | 57956.86 | K2 peak + offset 0.0 d |
| SN 2017jc | 57768.11 | K2 peak + offset 0.0 d |

For the five newly extracted curves, no published B-band maximum was found.
The K2 peak is the centroid of the bins within 1% of the smoothed 3x3 6-hour peak.
On the two published supernovae, t_Bmax - t_K2peak is -0.06 d (SN 2018oh) and +0.02 d (SN 2018agk).
The adopted Kp-to-B offset is therefore 0.0 d.
