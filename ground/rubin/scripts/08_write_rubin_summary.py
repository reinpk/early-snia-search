#!/usr/bin/env python3
"""Add vetting notes to the Rubin cross-match summary and write rubin/README.md."""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
s = pd.read_csv(ROOT / "rubin_snia_crossmatch.csv", dtype={"sn_id": str})
v = pd.read_csv(ROOT / "results/rubin_primary_points.csv", dtype={"sn_id": str})

notes = {
    "2026pab": "Faintest detection near discovery: z band, M_V -14.51, SNR 18.9. Aperture flux is 301 nJy, but PSF flux is 8613 nJy (aperture SNR 0.21). Reliability 0.60. t_fl is the discovery proxy. Not a near-miss: M_V is brighter than -14.5.",
    "2026akma": "i-band detection 8.11 d before the ZTF discovery date, M_V -18.29, SNR 16.0, aperture SNR 7.7. Bright, so not early faint light. The discovery date is later than this Rubin detection.",
    "2026stj": "i-band detection 2.11 d before discovery, M_V -18.08, SNR 55.7. Bright.",
    "2026amom": "Rise covered. Fireball fit t_fl = MJD 61371.42. First points at rest-frame age about 2.5 d, M_V -15.8 (r) and -15.4 (z). Bright.",
    "2026ivl": "Rise covered. Fireball fit t_fl = MJD 61134.75. First point at rest-frame age 2.22 d, M_V -16.12. Bright. Some z-band forced rows have flux exactly 0.0 and are marked invalid.",
    "2026kjm": "Primary object has an i-band point 54.1 d before discovery with SNR 5.8 and reliability 0.31. A second object 1.28 arcsec away has 162 noisy points 53-57 d before discovery. This is pre-explosion baseline, not early SN light.",
    "2026qrh": "Primary object starts 2.0 d before discovery at M_V -18.9. Other diaObjects within 1 arcsec have noisy points 124-177 d before discovery (dipole fraction high, reliability about 0.3). These are baseline residuals, not SN light.",
    "2025apa": "Closest matched object is 3.54 arcsec away. Association uncertain.",
}
s["vetting_note"] = s.sn_id.map(notes).fillna("")
s.to_csv(ROOT / "rubin_snia_crossmatch.csv", index=False)

nd = v[~v.is_det]
deep = nd[nd.M_V_lim5 > -13.0]
alert_start = Time("2025-10-25").mjd
n_before = int((s.disc_mjd < alert_start).sum())
lines = []
A = lines.append
A("# Rubin early Type Ia check")
A("")
A("Date of this summary: 2026-12-28 (MT).")
A("")
A("## Data status")
A("")
A("- DP1 and DP2 images and catalogs are available only through the Rubin Science Platform. Only Rubin data rights holders can have an RSP account.")
A("- Rubin alerts are public through the Fink/LSST and ALeRCE/LSST APIs. These APIs need no login.")
A("- The Fink/LSST alert statistics on disk cover nights from 2025-10-25 to 2026-12-27.")
A("- This check uses broker alert photometry only. It does not use RSP images.")
A("")
A("## Catalog and matches")
A("")
A("- Confirmed SNe Ia checked: 3,212. Discovery dates run from 2024-10-02 to 2026-12-25. Cut: z <= 0.10.")
A("- DP1 field proximity file: 11 SNe Ia lie within 3 deg of a DP1 field center. Only 1 of them (SN 2026amom) has a Rubin alert match, and that SN exploded in 2026, after DP1.")
A(f"- Matched SNe Ia in Fink + ALeRCE: {len(s)}. ALeRCE matched {int((s.brokers.str.contains('ALeRCE')).sum())}. Fink matched {int((s.brokers.str.contains('Fink')).sum())}.")
A(f"- Matched SNe with at least one SNR >= 5 detection on the primary object: {int((s.n_det_primary > 0).sum())}.")
A(f"- Matched SNe discovered before 2025-10-25: {n_before}. Their Rubin points are late-time only.")
A("- One match (SN 2025apa) is uncertain. Its closest object is 3.54 arcsec away.")
A("")
A("## Method")
A("")
A("- Flux unit is nJy. AB magnitude = 31.4 - 2.5 log10(flux).")
A("- M_V = m_band - A_band + dV_band - dist_mod.")
A("- A_band uses Schlafly & Finkbeiner (2011) coefficients for R_V = 3.1: u 4.239, g 3.303, r 2.285, i 1.698, z 1.263, y 1.088.")
A("- Band-to-V offsets: u -0.20, g -0.01, r -0.01, i +0.15, z +0.30, y +0.40.")
A("- E(B-V) comes from catalog/irsa_dust_cache.csv. It agrees with the catalog ebv_mw column.")
A("- A detection needs difference-flux SNR >= 5 and positive flux.")
A("- A 5-sigma limit uses flux_lim = max(flux, 0) + 5 sigma.")
A("- t_fl uses a fireball fit when a band has >= 3 rising epochs soon after discovery.")
A("- Else t_fl uses a bracketed peak epoch minus 18.5 (1+z) d.")
A("- Else t_fl is the proxy discovery MJD - 5 d. The proxy is flagged in t_fl_method.")
m = s.t_fl_method
A(f"- t_fl methods: discovery proxy: {int(m.str.startswith('proxy').sum())}; bracketed peak: {int(m.str.startswith('peak').sum())}; fireball fit: {int(m.str.startswith('fireball').sum())}.")
A("")
A("## Results")
A("")
A(f"- Strict early detections (rest-frame age < 2 d, M_V > -13, SNR >= 5): {int(s.n_strict_early_det.sum())}.")
A(f"- Near-misses: {int(s.n_near_miss.sum())}.")
A(f"- Points in the window [-5 d, +3 d] around t_fl: {int(s.n_points_window.sum())}. All are detections. None is fainter than M_V -13.")
A("- The faintest detection near discovery is SN 2026pab, z band, M_V -14.51. Its aperture flux does not confirm the PSF flux.")
A("- No 5-sigma upper limit falls inside the early window.")
A(f"- Late-time non-detections with a 5-sigma limit fainter than M_V -13: {len(deep)} points on {deep.sn_id.nunique()} SNe. These are mostly negative difference fluxes hundreds of days after discovery. They are not early limits.")
A("")
A("## Files")
A("")
A("- rubin_snia_crossmatch.csv: one row per matched SN Ia.")
A("- rubin_early_points.csv: points within [-5 d, +3 d] of t_fl.")
A("- results/rubin_points_merged.csv: all merged broker measurements.")
A("- results/rubin_primary_points.csv: visit-level points of the primary object, with age and class.")
A("- scripts/05_fetch_alerce_lightcurves.py, scripts/06_merge_rubin_points.py, scripts/07_analyze_rubin_early.py, scripts/08_write_rubin_summary.py.")
A("")
(ROOT / "README.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
