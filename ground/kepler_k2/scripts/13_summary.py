#!/usr/bin/env python3
"""Step 6: build the final cross-match summary table.

One row per pre-filter SN (44) plus the 2 control SNe in the cone summary.
Adds pixel-check result, detection status, early-window result, and literature status.
Output: kepler_k2_snia_crossmatch.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv")
pre = pd.read_csv(ROOT / "kepler_k2_prefilter.csv")
summ = pd.read_csv(ROOT / "kepler_k2_cone_summary.csv")
P = pd.read_csv(ROOT / "kepler_k2_pixel_check.csv")
E = pd.read_csv(ROOT / "kepler_k2_early_window.csv")
M = pd.read_csv(ROOT / "kepler_k2_lc_metrics.csv")
dust = pd.read_csv(ROOT / "mw_dust_irsa.csv")

# manual vetting from the corrected light-curve plots (see README.md)
vet = {
    "2017ejc": ("detected, decline only", "K2 starts 3.7 d after discovery; rise and early window not covered"),
    "2017flo": ("detected, rise covered", "clear rise from about MJD 57937"),
    "2017gfg": ("detected, decline only", "K2 starts 5.7 d after discovery; decline at campaign start"),
    "2017hbf": ("detected, rise covered", "rise from about MJD 58014; strong K2 roll noise in 3x3"),
    "2017iws": ("not detected", "strong K2 systematics in first half of campaign; no SN shape"),
    "2017jc": ("detected, rise covered", "rise from about MJD 57749"),
    "2018agk": ("detected, rise covered", "rise from about MJD 58186.7"),
    "2018alh": ("detected, rise covered", "rise from about MJD 58192"),
    "2018bft": ("probable detection, uncertain", "slow rise near campaign end; 3x3 has a bump at MJD 58211-58233 that 1x1 shows as a steady rise; systematics"),
    "2018fou": ("detected, late only", "only cadences after MJD 58369 pass quality cuts; 17.7 d after discovery"),
    "2018ha": ("not detected", "no SN shape near discovery; slow systematic ramp after MJD 58155"),
    "2018nt": ("not detected", "no SN shape; systematic drift after discovery"),
    "2018oh": ("detected, rise covered", "rise from about MJD 58144.7 in all three TPFs"),
    "2018yi": ("detected, decline only", "K2 starts 12.8 d after discovery; decline"),
    "KSN2015a": ("detected, rise covered", "rise from about MJD 57162; strong roll noise after MJD 57177"),
}
lit = {
    "2018oh": ("published K2 light curve", "Dimitriadis et al. 2019, ApJL 870 L1 (arXiv:1811.10061); Li et al. 2019 (arXiv:1811.10056); Shappee et al. 2019 (arXiv:1807.11526)"),
    "2018agk": ("published K2 light curve", "Wang et al. 2021/2022, ApJ 923 167 (arXiv:2108.13607)"),
    "KSN2015a": ("K2 discovery reported; no K2 light-curve paper found", "ATel 7664 (Zenteno et al. 2015) reports KEGS/HiTS discovery and K2 monitoring"),
    "2017ejc": ("K2 field association reported; no K2 light-curve paper found", "ATel 10539: 10.6 arcsec from C14 galaxy EPIC 248756699"),
    "2017jc": ("K2 field association reported; no K2 light-curve paper found", "ATel 9973: associated with a Kepler C12 galaxy"),
    "2018bft": ("K2 field association reported; no K2 light-curve paper found", "ATel 11663: KEGS C17-0118"),
    "2018fou": ("K2 observation reported; no K2 light-curve paper found", "ATel 12036: observed by K2 in C19, on pre-selected pixels"),
    "2018ha": ("K2 field association reported; no K2 light-curve paper found", "ATel 11344: KEGS C16-0061, EPIC 251385707; ATel 11176 classification"),
    "2018nt": ("K2 field association reported; no K2 light-curve paper found", "ATel 11344: KEGS C16-0043, EPIC 251305639"),
    "2017flo": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
    "2017gfg": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
    "2017hbf": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
    "2017iws": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
    "2018alh": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
    "2018yi": ("no Kepler/K2 publication found", "searched arXiv, INSPIRE, Crossref, web"),
}

rows = []
ids = list(pre.sn_id.astype(str)) + [s for s in summ[summ.control].sn_id.astype(str)]
for sid in ids:
    c = cat[cat.sn_id.astype(str) == sid].iloc[0]
    s = summ[summ.sn_id.astype(str) == sid]
    pr = pre[pre.sn_id.astype(str) == sid]
    pp = P[(P.sn_id.astype(str) == sid) & (P.file_time_overlap == True)]
    hits = pp[pp.on_collected_pixel == True]
    rec = dict(sn_id=sid, control=bool(s.control.iloc[0]) if len(s) else False,
               all_names=c.all_names, sn_type=c.sn_type, ra_deg=c.ra_deg, dec_deg=c.dec_deg,
               z=c.z, dist_mpc=c.dist_mpc, dist_mod=c.dist_mod, disc_mjd=c.disc_mjd,
               field=";".join(pr.field.astype(str)) if len(pr) else "",
               n_kk_ts_timeoverlap=int(s.n_kk_ts_timeoverlap.iloc[0]) if len(s) else 0,
               n_tpf_timeoverlap_checked=len(pp),
               n_tpf_on_collected_pixel=len(hits))
    if len(hits):
        h = hits.iloc[0]
        rec.update(mission=h.obs_collection, campaign=h.campaign, quarter=h.quarter,
                   epic_or_kic_on_pixel=";".join(hits.target_id.astype(int).astype(str)),
                   proposal_id=";".join(hits.proposal_id.astype(str)),
                   cone_dist_arcsec_on_pixel=";".join(f"{x:.2f}" for x in hits.cone_dist_arcsec),
                   pixel_col=round(float(h.col), 2), pixel_row=round(float(h.row), 2),
                   stamp_shape=f"{int(h.nrows)}x{int(h.ncols)}",
                   tpf_mjd_min=float(hits.file_mjd_min.min()), tpf_mjd_max=float(hits.file_mjd_max.max()),
                   target_kind="targeted host/SN pixel (KEGS-type GO target)" if hits.cone_dist_arcsec.min() < 8 else "SN on stamp of offset target")
        v = vet.get(sid, ("", ""))
        rec["lc_status"], rec["lc_note"] = v
        l = lit.get(sid, ("", ""))
        rec["literature_status"], rec["literature_ref"] = l
        ee = E[(E.sn_id.astype(str) == sid)]
        # choose the TPF with the lowest 6-h scatter for 2018oh
        ee = ee[ee.target_id == 228682548] if (sid == "2018oh") else ee
        ee = ee.iloc[0]
        mm = M[(M.sn_id.astype(str) == sid)].sort_values("sig6h_3x3").iloc[0]
        rec.update(best_tpf_for_lc=int(ee.target_id), t_fl_k2_est=ee.t_fl_k2_est,
                   sig6h_3x3=ee.sig6h_3x3, lim5sig_6h_3x3=ee.lim5sig_6h_3x3, lim5sig_Mv_3x3=ee.lim5sig_Mv_3x3,
                   peak_flux_3x3=ee.peak_flux_3x3, peak_mjd=ee.peak_mjd, peak_Mv_3x3=ee.peak_Mv_3x3,
                   early_max_flux_3x3=ee.get("early_max_flux_3x3", np.nan),
                   early_max_age_rest_d=ee.get("early_max_age_rest_d", np.nan),
                   early_max_Mv_3x3=ee.get("early_max_Mv_3x3", np.nan),
                   ebv_mw=mm.ebv_mw, av_mw=mm.av_mw)
        det = v[0].startswith("detected") or v[0].startswith("probable")
        early_cov = np.isfinite(ee.t_fl_k2_est)
        if det and early_cov and np.isfinite(rec["early_max_Mv_3x3"]):
            rec["early_lt2d_and_Mv_fainter_than_m13"] = bool(rec["early_max_Mv_3x3"] > -13)
        elif (not det) and early_cov:
            rec["early_lt2d_and_Mv_fainter_than_m13"] = False
        else:
            rec["early_lt2d_and_Mv_fainter_than_m13"] = False
        rec["early_window_covered"] = bool(early_cov and det)
    else:
        if len(pp):
            rec["lc_status"] = "no pixel hit: SN outside collected pixels of all time-overlapping TPFs"
            rec["lc_note"] = "; ".join(
                f"{int(x.target_id)}: " + (f"outside stamp by {x.dist_outside_pix:.2f} pix" if not x.inside_stamp else f"inside stamp, aperture {int(x.aperture_value)}")
                for x in pp.itertuples())
        elif rec["n_kk_ts_timeoverlap"] > 0:
            rec["lc_status"] = "time-overlap cone match but no TPF checked"
        else:
            rec["lc_status"] = "no time-overlapping Kepler/K2 timeseries cone match"
    rows.append(rec)

R = pd.DataFrame(rows)
R.to_csv(ROOT / "kepler_k2_snia_crossmatch.csv", index=False)
pd.set_option("display.width", 320)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_colwidth", 70)
print(R[["sn_id", "control", "z", "dist_mpc", "n_kk_ts_timeoverlap", "n_tpf_on_collected_pixel", "epic_or_kic_on_pixel",
         "campaign", "lc_status", "literature_status", "t_fl_k2_est", "early_max_Mv_3x3", "lim5sig_Mv_3x3",
         "early_lt2d_and_Mv_fainter_than_m13"]].to_string())
