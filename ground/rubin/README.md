# Rubin early Type Ia check

Date of this summary: 2026-12-28 (MT).

## Data status

- DP1 and DP2 images and catalogs are available only through the Rubin Science Platform. Only Rubin data rights holders can have an RSP account.
- Rubin alerts are public through the Fink/LSST and ALeRCE/LSST APIs. These APIs need no login.
- The Fink/LSST alert statistics on disk cover nights from 2025-10-25 to 2026-12-27.
- This check uses broker alert photometry only. It does not use RSP images.

## Catalog and matches

- Confirmed SNe Ia checked: 3,212. Discovery dates run from 2024-10-02 to 2026-12-25. Cut: z <= 0.10.
- DP1 field proximity file: 11 SNe Ia lie within 3 deg of a DP1 field center. Only 1 of them (SN 2026amom) has a Rubin alert match, and that SN exploded in 2026, after DP1.
- Matched SNe Ia in Fink + ALeRCE: 130. ALeRCE matched 130. Fink matched 125.
- Matched SNe with at least one SNR >= 5 detection on the primary object: 72.
- Matched SNe discovered before 2025-10-25: 49. Their Rubin points are late-time only.
- One match (SN 2025apa) is uncertain. Its closest object is 3.54 arcsec away.

## Method

- Flux unit is nJy. AB magnitude = 31.4 - 2.5 log10(flux).
- M_V = m_band - A_band + dV_band - dist_mod.
- A_band uses Schlafly & Finkbeiner (2011) coefficients for R_V = 3.1: u 4.239, g 3.303, r 2.285, i 1.698, z 1.263, y 1.088.
- Band-to-V offsets: u -0.20, g -0.01, r -0.01, i +0.15, z +0.30, y +0.40.
- E(B-V) comes from catalog/irsa_dust_cache.csv. It agrees with the catalog ebv_mw column.
- A detection needs difference-flux SNR >= 5 and positive flux.
- A 5-sigma limit uses flux_lim = max(flux, 0) + 5 sigma.
- t_fl uses a fireball fit when a band has >= 3 rising epochs soon after discovery.
- Else t_fl uses a bracketed peak epoch minus 18.5 (1+z) d.
- Else t_fl is the proxy discovery MJD - 5 d. The proxy is flagged in t_fl_method.
- t_fl methods: discovery proxy: 121; bracketed peak: 7; fireball fit: 2.

## Results

- Strict early detections (rest-frame age < 2 d, M_V > -13, SNR >= 5): 0.
- Near-misses: 0.
- Points in the window [-5 d, +3 d] around t_fl: 5. All are detections. None is fainter than M_V -13.
- The faintest detection near discovery is SN 2026pab, z band, M_V -14.51. Its aperture flux does not confirm the PSF flux.
- No 5-sigma upper limit falls inside the early window.
- Late-time non-detections with a 5-sigma limit fainter than M_V -13: 1283 points on 17 SNe. These are mostly negative difference fluxes hundreds of days after discovery. They are not early limits.

## Files

- rubin_snia_crossmatch.csv: one row per matched SN Ia.
- rubin_early_points.csv: points within [-5 d, +3 d] of t_fl.
- results/rubin_points_merged.csv: all merged broker measurements.
- results/rubin_primary_points.csv: visit-level points of the primary object, with age and class.
- scripts/05_fetch_alerce_lightcurves.py, scripts/06_merge_rubin_points.py, scripts/07_analyze_rubin_early.py, scripts/08_write_rubin_summary.py.

