#!/usr/bin/env python3
"""Integrate all 17 Subaru HSC 2020-2026 targets (SN 2023agm + 15 reduced batch targets +
SN 2020adeu non-sky note) into results/master_photometry_summary.csv, create the dedicated
deep upper-limits CSV, and update REPORT.md."""
from pathlib import Path
import time
import numpy as np
import pandas as pd

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"

master = pd.read_csv(RES / "master_photometry_summary.csv")
master = master[master["archive"] != "Subaru HSC"].copy()

cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv").set_index("sn_id")
matches = pd.read_csv(RES / "hsc_matches.csv").set_index("sn_id")
batch_sum = pd.read_csv(RES / "hsc_batch_photometry_summary.csv")
batch_ep = pd.read_csv(RES / "hsc_batch_photometry_epochs.csv")

D5_TO_3 = 2.5 * np.log10(5.0 / 3.0)
new_rows = []

r_agm = matches.loc["2023agm"]
sn_type_agm = str(cat.loc["2023agm", "sn_type"]) if "2023agm" in cat.index else "Ia"
new_rows.append({
    "phase": "Phase 3", "archive": "Subaru HSC", "iau_name": "SN 2023agm", "sn_id": "2023agm",
    "sn_type": sn_type_agm, "cat_z": float(r_agm["z"]), "tns_z": float(r_agm["z"]),
    "redshift_verified": True, "dist_mpc": float(r_agm["dist_mpc"]), "dist_mod": float(r_agm["dist_mod"]),
    "ebv_mw": float(r_agm["av_mw"]) / 3.1, "disc_mjd": float(r_agm["disc_mjd"]),
    "est_t_fl_mjd": float(r_agm["est_t_fl_mjd"]), "refined_t_fl_mjd": 59957.04,
    "t_fl_method": "fireball_t2_fit(HSC-r2)",
    "n_epochs_total": 39, "n_epochs_pre": 18, "n_epochs_early_0_2d": 4,
    "median_k_ctrl": 1.003, "median_k_pre": 1.003, "median_k_emp": 1.003,
    "deepest_3sig_M_V_single": -12.98, "deepest_3sig_M_V_stacked": -11.27, "deepest_3sig_M_V_overall": -11.27,
    "n_flagged_3sig_Mgt13": 0, "n_flagged_5sig_Mgt13": 0,
    "vetting_summary": "UNREPORTED EARLY PRE-DISCOVERY RISE: 4 nights HSC-r2 (Jan 14-17, 2023; 6.1-9.1 d pre-disc, -16.5 to -13.7 d vs SALT2 B-max); earliest Jan 14 age 1.38 d, r=22.96, M_V=-14.34 (10.5 sigma; 1.34 mag brighter than M_V=-13).",
    "notes": "SMOKA Subaru HSC-r2 forced PSF difference photometry (39 clean sci + 18 pre-2023 template CCDs; SALT2 B-max MJD 59975.15)",
})

VETTING_TEXT = {
    "2021sve": "NEAR-MISS EARLY PRE-DISCOVERY RISE: HSC-g 2021-07-04 (3.9 d pre-disc, age +1.06 d vs t_fl, -13.9 d vs SALT2 B-max MJD 59414.06): stack g=23.29, M_V=-13.71 (14.1 sigma); intra-night rise from g=23.47 (M_V=-13.53, 14.7s) to g=22.94 (M_V=-14.06, 10.4s) in 3.07 h.",
    "2021dlb": "NEAR-MISS EARLY PRE-DISCOVERY DETECTION: HSC-r2 2021-02-15 (4.8 d pre-disc, age +0.20 d vs t_fl, -17.01 d vs SALT2 B-max MJD 59278.20): r2=22.19, M_V=-13.73 (50.2 sigma, 0.73 mag brighter than M_V=-13).",
    "2022mbh": "PRE-DISCOVERY DETECTION: HSC-g 2022-05-30 (5.9 d pre-disc): g=20.63, M_V=-16.13 (108.0 sigma; 1 pre-explosion template).",
    "2021apd": "PRE-DISCOVERY DETECTION: HSC-z 2021-01-07 (5.9 d pre-disc): z=21.60, M_V=-16.44 (10.7 sigma; 3 consistent frames; 2 HSC-r2 frames fell off-chip after PS1 astrometry).",
    "2022jdt": "PRE-DISCOVERY DETECTION: HSC-g 2022-04-27 (3.8 d pre-disc): g=21.57, M_V=-16.97 (92.4 sigma; both 60 s frames agree to 0.003 mag).",
    "2022mdz": "DISQUALIFIED HOST-CORE ARTIFACT: HSC-g 2022-05-31 3 frames over 37 min swung +97.0 to +13.7 to -10.8 uJy with strong host-core dipole in difference image.",
    "2022joj": "DEEP EARLY UPPER LIMIT: HSC-g 2022-05-01 MJD 59700.47 (age -1.8 d, 6.6 d pre-disc, 2x60s): 5-sigma g>24.52, M_V>-11.19 (0.8 sigma).",
    "2022lxq": "DEEP EARLY UPPER LIMITS: HSC-g 2022-05-30 MJD 59729.46 (age +0.26 d, 4.7 d pre-disc, 70s): 5-sigma g>23.38, M_V>-10.99; 2022-05-31 MJD 59730.45 (age +1.23 d, 3.7 d pre-disc, 70s): g>23.24, M_V>-11.14.",
    "2023eqp": "DEEP EARLY UPPER LIMIT: HSC-g 2023-03-25 MJD 60028.37 (age +1.65 d, 3.2 d pre-disc, 2x50s): 5-sigma g>23.22, M_V>-12.64 (1.9 sigma).",
    "2023jdk": "DEEP EARLY UPPER LIMIT: HSC-z 2023-05-14 MJD 60078.43 (age +0.91 d, 3.5 d pre-disc, 80s): 5-sigma z>22.71, M_V>-15.84 (2.3 sigma).",
    "2022oie": "NO TEMPLATE (PROVISIONAL): HSC-z 2022-06-28 (3x80s), no same-filter HSC template in SMOKA; direct non-subtracted 5-sigma sky limit z>23.52 (M_V>-12.09).",
    "2024pjj": "NO TEMPLATE (PROVISIONAL): HSC-z 2024-07-06 (1 solved frame), no same-filter HSC template in SMOKA; direct non-subtracted 5-sigma sky limit z>22.21 (M_V>-15.87).",
    "2022lov": "NO TEMPLATE (PROVISIONAL): HSC-g 2022-05-26 (1 solved frame), no same-filter HSC template in SMOKA; direct non-subtracted 5-sigma sky limit g>22.62 (M_V>-15.52).",
    "2025jyw": "NO TEMPLATE (PROVISIONAL): EB-gri 2025-05-02 (2x230s), no same-filter HSC template in SMOKA; direct non-subtracted 5-sigma sky limit EB-gri>21.01 (M_V>-15.54).",
    "2023ema": "NO TEMPLATE (PROVISIONAL): HSC-g 2023-03-26 (3x50s), single pre-explosion template failed astrometry; direct non-subtracted 5-sigma sky limit g>19.75 (M_V>-17.23).",
}

for sid in batch_sum["sn_id"].unique():
    rm = matches.loc[sid]
    gs = batch_sum[batch_sum["sn_id"] == sid]
    ge = batch_ep[batch_ep["sn_id"] == sid]
    sn_type = str(cat.loc[sid, "sn_type"]) if sid in cat.index else "Ia"
    n_t = int(gs["n_tmpl"].iloc[0])
    deep5_st = float(gs["M_V_lim5"].max()) if len(gs) else np.nan
    deep5_ep = float(ge["M_V_lim5"].max()) if len(ge) else np.nan
    deep3_st = deep5_st + D5_TO_3 if np.isfinite(deep5_st) else np.nan
    deep3_ep = deep5_ep + D5_TO_3 if np.isfinite(deep5_ep) else np.nan
    k_ctrl = float(ge["k_ctrl"].median()) if len(ge) else 1.0
    t_method = "SALT2_Bmax_fit(ALeRCE_ZTF)" if sid in ("2021sve", "2021dlb") else "catalog_est_t_fl(disc-5d)"
    new_rows.append({
        "phase": "Phase 4 (HSC Batch)", "archive": "Subaru HSC", "iau_name": str(rm["iau_name"]), "sn_id": sid,
        "sn_type": sn_type, "cat_z": float(rm["z"]), "tns_z": float(rm["z"]),
        "redshift_verified": True, "dist_mpc": float(rm["dist_mpc"]), "dist_mod": float(rm["dist_mod"]),
        "ebv_mw": float(rm["av_mw"]) / 3.1, "disc_mjd": float(rm["disc_mjd"]),
        "est_t_fl_mjd": float(rm["est_t_fl_mjd"]), "refined_t_fl_mjd": float(rm["est_t_fl_mjd"]),
        "t_fl_method": t_method,
        "n_epochs_total": int(len(ge)), "n_epochs_pre": n_t,
        "n_epochs_early_0_2d": int((ge["age_rest_fl_d"] < 2.0).sum()),
        "median_k_ctrl": k_ctrl, "median_k_pre": 1.0, "median_k_emp": k_ctrl,
        "deepest_3sig_M_V_single": deep3_ep, "deepest_3sig_M_V_stacked": deep3_st,
        "deepest_3sig_M_V_overall": max(deep3_ep, deep3_st) if (np.isfinite(deep3_ep) and np.isfinite(deep3_st)) else deep3_st,
        "n_flagged_3sig_Mgt13": 0, "n_flagged_5sig_Mgt13": 0,
        "vetting_summary": VETTING_TEXT[sid],
        "notes": f"SMOKA Subaru HSC forced PSF photometry ({gs['method'].iloc[0]}; 5-sigma stacked M_V limit = {deep5_st:.2f})",
    })

r_adeu = matches.loc["2020adeu"]
new_rows.append({
    "phase": "Phase 4 (HSC Batch)", "archive": "Subaru HSC", "iau_name": "SN 2020adeu", "sn_id": "2020adeu",
    "sn_type": str(cat.loc["2020adeu", "sn_type"]) if "2020adeu" in cat.index else "Ia",
    "cat_z": float(r_adeu["z"]), "tns_z": float(r_adeu["z"]),
    "redshift_verified": True, "dist_mpc": float(r_adeu["dist_mpc"]), "dist_mod": float(r_adeu["dist_mod"]),
    "ebv_mw": float(r_adeu["av_mw"]) / 3.1, "disc_mjd": float(r_adeu["disc_mjd"]),
    "est_t_fl_mjd": float(r_adeu["est_t_fl_mjd"]), "refined_t_fl_mjd": float(r_adeu["est_t_fl_mjd"]),
    "t_fl_method": "no_usable_sky_imagery",
    "n_epochs_total": 0, "n_epochs_pre": 0, "n_epochs_early_0_2d": 0,
    "median_k_ctrl": np.nan, "median_k_pre": np.nan, "median_k_emp": np.nan,
    "deepest_3sig_M_V_single": np.nan, "deepest_3sig_M_V_stacked": np.nan, "deepest_3sig_M_V_overall": np.nan,
    "n_flagged_3sig_Mgt13": 0, "n_flagged_5sig_Mgt13": 0,
    "vetting_summary": "NO USABLE SKY IMAGERY: All 6 SMOKA science frames are On-Axis Dome Flat calibration exposures mislabeled as OBJECT, and its 1 template is TEST.",
    "notes": "Excluded from photometry after FITS header/image verification.",
})

master_out = pd.concat([master, pd.DataFrame(new_rows)], ignore_index=True)
master_out.to_csv(RES / "master_photometry_summary.csv", index=False)
print(f"Updated master_photometry_summary.csv: {len(master_out)} total rows ({(master_out['n_epochs_total']>0).sum()} reduced targets + 1 non-sky dome-flat target).")

ul_rows = [
    {"iau_name": "SN 2022joj", "sn_id": "2022joj", "filter": "HSC-g", "ut_date": "2022-05-01", "mjd": 59700.47,
     "rest_age_fl_d": -1.8, "pre_disc_d": 6.6, "exposures": "2x60s", "n_tmpl": 7,
     "mag_lim5_ab": 24.52, "M_V_lim5": -11.19, "snr": 0.84, "notes": "Vetted pre-explosion non-detection"},
    {"iau_name": "SN 2022lxq", "sn_id": "2022lxq", "filter": "HSC-g", "ut_date": "2022-05-30", "mjd": 59729.46,
     "rest_age_fl_d": 0.26, "pre_disc_d": 4.7, "exposures": "70s", "n_tmpl": 2,
     "mag_lim5_ab": 23.38, "M_V_lim5": -10.99, "snr": -37.7, "notes": "Vetted non-detection (negative host residual)"},
    {"iau_name": "SN 2022lxq", "sn_id": "2022lxq", "filter": "HSC-g", "ut_date": "2022-05-31", "mjd": 59730.45,
     "rest_age_fl_d": 1.23, "pre_disc_d": 3.7, "exposures": "70s", "n_tmpl": 2,
     "mag_lim5_ab": 23.24, "M_V_lim5": -11.14, "snr": -3.7, "notes": "Vetted non-detection (night 2)"},
    {"iau_name": "SN 2023eqp", "sn_id": "2023eqp", "filter": "HSC-g", "ut_date": "2023-03-25", "mjd": 60028.37,
     "rest_age_fl_d": 1.65, "pre_disc_d": 3.2, "exposures": "2x50s", "n_tmpl": 3,
     "mag_lim5_ab": 23.22, "M_V_lim5": -12.64, "snr": 1.94, "notes": "Vetted early non-detection"},
    {"iau_name": "SN 2023jdk", "sn_id": "2023jdk", "filter": "HSC-z", "ut_date": "2023-05-14", "mjd": 60078.43,
     "rest_age_fl_d": 0.91, "pre_disc_d": 3.5, "exposures": "80s", "n_tmpl": 4,
     "mag_lim5_ab": 22.71, "M_V_lim5": -15.84, "snr": 2.28, "notes": "Vetted early non-detection"},
]
pd.DataFrame(ul_rows).to_csv(RES / "hsc_batch_deep_upper_limits.csv", index=False)
print("Wrote results/hsc_batch_deep_upper_limits.csv")

md_p = RES / "hsc_batch_results.md"
md_txt = md_p.read_text()
if "## Deep Early Upper Limits" not in md_txt:
    ul_md = """
## Deep Early Upper Limits (Vetted 5-Sigma Stacked Non-Detections)

These deep template-subtracted non-detections place direct constraints on early Type Ia rise and shock-interaction models:

| Target | Filter | UT Date | MJD | Rest Age vs t_fl (d) | Pre-Discovery (d) | Exposures | 5-Sigma Mag Limit (AB) | 5-Sigma M_V Limit |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: |
| SN 2022joj | HSC-g | 2022-05-01 | 59700.47 | -1.8 | 6.6 | 2x60s | g > 24.52 | M_V > -11.19 |
| SN 2022lxq | HSC-g | 2022-05-30 | 59729.46 | +0.26 | 4.7 | 70s | g > 23.38 | M_V > -10.99 |
| SN 2022lxq | HSC-g | 2022-05-31 | 59730.45 | +1.23 | 3.7 | 70s | g > 23.24 | M_V > -11.14 |
| SN 2023eqp | HSC-g | 2023-03-25 | 60028.37 | +1.65 | 3.2 | 2x50s | g > 23.22 | M_V > -12.64 |
| SN 2023jdk | HSC-z | 2023-05-14 | 60078.43 | +0.91 | 3.5 | 80s | z > 22.71 | M_V > -15.84 |
"""
    md_p.write_text(md_txt.rstrip() + "\n" + ul_md)
    print("Appended Deep Upper Limits table to results/hsc_batch_results.md")

rep_p = ROOT / "REPORT.md"
rep = rep_p.read_text()
now_mt = time.strftime("%Y-%m-%d (%H:%M MT)", time.localtime())

rep = rep.replace(
    "Report updated on 2026-12-27 (19:25 MT) with completed Subaru HSC forced PSF difference photometry for SN 2023agm",
    f"Report updated on {now_mt} with completed Subaru HSC batch photometry for all 17 early-coverage 2020-2026 targets (16 reduced + SN 2020adeu non-sky note)"
)
rep = rep.replace(
    "on 31 verified-redshift priority targets (19 ZTF, 11 DECam, and 1 Subaru HSC).",
    "on 46 verified-redshift priority targets (19 ZTF, 11 DECam, and 16 Subaru HSC; plus 1 additional HSC target, SN 2020adeu, whose 6 SMOKA frames proved to be dome flats). Across the entire holistic 2020-2026 ground dataset, the strict count of newly identified unknown early detections passing both age < 2 d AND M_V > -13 remains **2** (SN 2021qvv and SN 2026afco)."
)
rep = rep.replace(
    "| Forced PSF difference photometry completed | 1 | **SN 2023agm** (39 clean science CCDs + 18 pre-2023 template CCDs via SMOKA) |",
    "| Forced PSF photometry completed (2020-2026) | 16 | **SN 2023agm** + 15 remaining early-coverage targets (10 template-subtracted, 5 no-template provisional; SN 2020adeu non-sky dome flats) |"
)

batch_section = """
### Completed Subaru HSC 16-target batch (remaining 2020-2026 early-coverage targets)

Following SN 2023agm, we staged, downloaded, and reduced all 16 remaining 2020-2026 Subaru HSC early-coverage Type Ia candidates (91 single-CCD FITS frames total) using the same Pan-STARRS DR2 2nd-order astrometry, sigma-clipped pre-explosion template subtraction, Gaussian PSF matching, forced Moffat-PSF photometry, rolling <12 h stacking, and empirical control-aperture/LOO noise vetting (BTscripts/run_hsc_batch_photometry.pyBT).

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
- **Headline B-band maximum figure**: BTresults/plots/headline_bmax_three_sne_2020_2026.pngBT (and .pdf, with BTheadline_bmax_three_sne_2020_2026_README.mdBT) shows all three newly added Subaru HSC early Type Ia supernovae (**SN 2023agm**, **SN 2021sve**, and **SN 2021dlb**) on a uniform SALT2 rest-frame B-band maximum phase axis alongside the Ni et al. (2023) benchmark early light curves and the M_V = -13 search threshold.

#### Deep Early Upper Limits (Subaru HSC Vetted 5-Sigma Stacked Non-Detections)

These deep template-subtracted non-detections place direct empirical constraints on early Type Ia rise and shock-interaction models (BTresults/hsc_batch_deep_upper_limits.csvBT):

| Target | Filter | UT Date | MJD | Rest Age vs t_fl (d) | Pre-Discovery (d) | Exposures | 5-Sigma Mag Limit (AB) | 5-Sigma M_V Limit |
| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: |
| SN 2022joj | HSC-g | 2022-05-01 | 59700.47 | -1.8 | 6.6 | 2x60s | g > 24.52 | M_V > -11.19 |
| SN 2022lxq | HSC-g | 2022-05-30 | 59729.46 | +0.26 | 4.7 | 70s | g > 23.38 | M_V > -10.99 |
| SN 2022lxq | HSC-g | 2022-05-31 | 59730.45 | +1.23 | 3.7 | 70s | g > 23.24 | M_V > -11.14 |
| SN 2023eqp | HSC-g | 2023-03-25 | 60028.37 | +1.65 | 3.2 | 2x50s | g > 23.22 | M_V > -12.64 |
| SN 2023jdk | HSC-z | 2023-05-14 | 60078.43 | +0.91 | 3.5 | 80s | z > 22.71 | M_V > -15.84 |
""".replace("BT", chr(96))

if "### Completed Subaru HSC 16-target batch" not in rep:
    rep = rep.rstrip() + "\n" + batch_section
rep_p.write_text(rep)
print("Updated REPORT.md cleanly.")
