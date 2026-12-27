#!/usr/bin/env python3
"""Refresh ZTF/DECam match tables with fixed TNS-priority redshifts and select Phase 3 batch.

Outputs:
  results/ztf_matches.csv              (updated with fixed catalog z/dist and filtered to ztf_tier <= 80 Mpc)
  results/decam_matches.csv            (updated with fixed catalog z/dist and filtered to decam_tier <= 300 Mpc)
  results/priority_phase3_ztf_decam.csv (next 12 ZTF + 6 DECam verified-z sub-12h targets)
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CAT = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
DEC_EXP = pd.read_csv(RES / "decam_exposures.csv")

PHASE2_ZTF = {"SN 2024kce", "SN 2023wuk", "SN 2024pjp", "SN 2024igg", "SN 2022xzm", "SN 2021jag", "SN 2024xal"}
PHASE2_DEC = {"SN 2022dmf", "SN 2025mbz", "SN 2021aabw", "SN 2021bzs", "SN 2021oat"}


def refresh_match_table(path: Path, tier_col: str, max_d: float):
    df = pd.read_csv(path)
    n_before = len(df)
    upd_cols = ["z", "z_source", "z_tns", "z_rochester_host", "z_discrepancy_flag",
                "dist_mpc", "dist_mod", "av_mw", "m_v_at_M13", tier_col]
    # Drop old versions of columns we are refreshing
    drop_existing = [c for c in upd_cols if c in df.columns]
    df = df.drop(columns=drop_existing).merge(
        CAT[["iau_name"] + upd_cols], on="iau_name", how="inner"
    )
    dropped_tier = df[~df[tier_col] | (df["dist_mpc"] > max_d)]
    df = df[df[tier_col] & (df["dist_mpc"] <= max_d)].copy()
    df = df.sort_values(["dist_mpc", "iau_name"]).reset_index(drop=True)
    df.to_csv(path, index=False)
    print(f"Refreshed {path.name}: {n_before} -> {len(df)} rows (removed {n_before - len(df)} interlopers/out-of-tier)")
    if len(dropped_tier):
        print("  Dropped out-of-tier:", list(dropped_tier["iau_name"].head(15)))
    return df


def check_one_md5(args):
    md5, ra, dec = args
    try:
        r = requests.post(
            "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=100&rectype=hdu",
            json={
                "outfields": ["md5sum", "hdu:hdu_idx", "hdu:ra_min", "hdu:ra_max", "hdu:dec_min", "hdu:dec_max"],
                "search": [["instrument", "decam"], ["proc_type", "instcal"], ["md5sum", md5]],
            },
            timeout=25,
        )
        if not r.ok:
            return None
        js = r.json()
        if not isinstance(js, list) or len(js) <= 1:
            return None
        for row in js[1:]:
            if None in (row.get("hdu:ra_min"), row.get("hdu:ra_max"), row.get("hdu:dec_min"), row.get("hdu:dec_max")):
                continue
            rmin, rmax = float(row["hdu:ra_min"]), float(row["hdu:ra_max"])
            dmin, dmax = float(row["hdu:dec_min"]), float(row["hdu:dec_max"])
            in_ra = (rmin <= ra <= rmax) if (rmax - rmin) < 180 else (ra >= rmax or ra <= rmin)
            if in_ra and (dmin <= dec <= dmax):
                return (md5, int(row["hdu:hdu_idx"]))
    except Exception:
        return None
    return None


def check_decam_hdu_fast(iau_name, ra, dec):
    sub = DEC_EXP[(DEC_EXP.iau_name == iau_name) & (DEC_EXP["filter"].isin(["g", "r", "i", "z"]))].copy()
    if len(sub) == 0:
        return 0, 0, 0
    md5s = list(sub.md5sum.dropna().unique())
    with ThreadPoolExecutor(max_workers=8) as ex:
        hits = list(ex.map(check_one_md5, [(m, ra, dec) for m in md5s]))
    hit_md5s = {h[0] for h in hits if h is not None}
    sub_hit = sub[sub.md5sum.isin(hit_md5s)]
    n_tot = len(sub_hit)
    n_early = int(((sub_hit.phase_fl_d >= -2.0) & (sub_hit.phase_fl_d <= 2.0)).sum())
    n_pre = int((sub_hit.phase_fl_d < -2.0).sum())
    return n_tot, n_early, n_pre


def main():
    ztf = refresh_match_table(RES / "ztf_matches.csv", "ztf_tier", 80.0)
    dec = refresh_match_table(RES / "decam_matches.csv", "decam_tier", 300.0)

    print(f"ZTF stats after fix: total={len(ztf)}, sub12h={int(ztf.sub12h_cadence.sum())}, "
          f"high_cad={int(ztf.high_cadence_field.sum())}, early_pm2d={int((ztf.n_exp_early_pm2d > 0).sum())}, "
          f"pre_base={int((ztf.n_exp_pre_baseline > 0).sum())}")
    print(f"DECam stats after fix: total={len(dec)}, sub12h={int(dec.sub12h_cadence.sum())}, "
          f"early_pm2d={int((dec.n_exp_early_pm2d > 0).sum())}, pre_base={int((dec.n_exp_pre_baseline > 0).sum())}")

    # Next 12 highest-priority verified-z ZTF targets
    zsub = ztf[
        (~ztf.iau_name.isin(PHASE2_ZTF))
        & (ztf.dist_mpc <= 80.0)
        & (ztf.sub12h_cadence == True)
        & (ztf.n_exp_pre_baseline >= 2)
        & (ztf.n_exp_early_pm2d >= 3)
    ].copy()
    zsub["M_lim_single"] = zsub["median_maglimit"] - zsub["dist_mod"] - zsub["av_mw"]
    zsub["M_lim_stacked_est"] = zsub["M_lim_single"] + 1.25 * np.log10(np.maximum(zsub["n_exp_early_pm2d"] / 2.0, 1.0))
    zsub["priority_score"] = (
        np.clip(zsub["M_lim_single"] - (-13.0), -2.5, 3.0) * 1.6
        + np.minimum(zsub["n_exp_early_pm2d"], 16) * 0.25
        + np.minimum(zsub["n_exp_pre_baseline"], 10) * 0.20
        + np.minimum(zsub["n_exp_fl_to_p2d"].fillna(0), 10) * 0.30
        + zsub["high_cadence_field"].astype(float) * 0.6
    )
    zsub = zsub.sort_values("priority_score", ascending=False).head(12).copy()
    zsub["archive"] = "ZTF"
    zsub["priority_rank"] = np.arange(1, len(zsub) + 1)

    # Next 6 highest-priority verified-z DECam targets
    dsub = dec[
        (~dec.iau_name.isin(PHASE2_DEC))
        & (dec.dist_mpc <= 300.0)
        & (dec.sub12h_cadence == True)
        & (dec.n_exp_pre_baseline >= 1)
        & (dec.n_exp_early_pm2d >= 2)
    ].copy()
    dsub["has_broadband"] = dsub["filters"].astype(str).apply(
        lambda s: any(b in [x.strip() for x in s.split(",")] for b in ["g", "r", "i", "z"])
    )
    dsub = dsub[dsub["has_broadband"]].copy()
    dsub["est_lim"] = 23.0 + 1.25 * np.log10(np.maximum(dsub["median_exptime_s"].fillna(60), 10) / 60.0)
    dsub["M_lim_single"] = dsub["est_lim"] - dsub["dist_mod"] - dsub["av_mw"]
    dsub["M_lim_stacked_est"] = dsub["M_lim_single"] + 1.25 * np.log10(np.maximum(dsub["n_exp_early_pm2d"] / 2.0, 1.0))
    dsub["priority_score"] = (
        np.clip(dsub["M_lim_single"] - (-13.0), -2.5, 3.0) * 1.6
        + np.minimum(dsub["n_exp_early_pm2d"], 16) * 0.25
        + np.minimum(dsub["n_exp_pre_baseline"], 10) * 0.20
        + np.minimum(dsub["n_nights_sub12h"], 6) * 0.40
    )
    dsub = dsub.sort_values("priority_score", ascending=False).copy()

    verified_dec = []
    print("\nChecking active DECam CCD coverage via fast parallel NOIRLab HDU API...", flush=True)
    for idx, row in dsub.head(35).iterrows():
        n_tot, n_early, n_pre = check_decam_hdu_fast(row.iau_name, row.ra_deg, row.dec_deg)
        print(f"  {row.iau_name:12s} d={row.dist_mpc:6.1f} Mpc  z={row.z:.4f}  M_lim={row.M_lim_single:6.2f}  HDU tot={n_tot:2d} early={n_early:2d} pre={n_pre:2d}", flush=True)
        if n_early >= 2 and n_pre >= 1:
            rdict = row.to_dict()
            verified_dec.append(rdict)
        if len(verified_dec) >= 6:
            break

    dec_top = pd.DataFrame(verified_dec)
    dec_top["archive"] = "DECam"
    dec_top["priority_rank"] = np.arange(1, len(dec_top) + 1)

    cat_cols = ["iau_name", "ztf_name", "sn_type", "host", "ebv_mw", "disc_date_utc"]
    keep_cols = [
        "archive", "priority_rank", "iau_name", "sn_id", "ra_deg", "dec_deg",
        "z", "z_source", "dist_mpc", "dist_mod", "av_mw", "disc_mjd", "est_t_fl_mjd",
        "m_v_at_M13", "n_exp", "n_exp_pre_baseline", "n_exp_early_pm2d",
        "n_nights_sub12h", "min_dt_h", "median_dt_h", "filters",
        "M_lim_single", "M_lim_stacked_est", "priority_score",
    ]
    out = pd.concat([zsub[keep_cols], dec_top[keep_cols]], ignore_index=True)
    out = out.merge(CAT[cat_cols], on="iau_name", how="left")
    out.to_csv(RES / "priority_phase3_ztf_decam.csv", index=False)
    print("\nSaved results/priority_phase3_ztf_decam.csv with", len(out), "rows:")
    print(out[["archive", "priority_rank", "iau_name", "sn_type", "z", "dist_mpc", "n_exp", "n_exp_pre_baseline", "n_exp_early_pm2d", "M_lim_single", "priority_score"]].to_string(index=False))


if __name__ == "__main__":
    main()
