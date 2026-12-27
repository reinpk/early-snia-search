#!/usr/bin/env python3
"""Cross-match DECam-tier SN Ia targets with public DECam exposures.

Input: data/decam_meta/decam_instcal_all.csv from scripts/download_decam_metadata.py
       (NOIRLab Astro Data Archive, instrument=decam, proc_type=instcal, prod_type=image, obs_type=object).
Footprint: the file corner bounding box (CORN1..CORN4) when present, else center distance <= 1.1 deg.
Public: release_date <= 2026-12-26. Proprietary exposures are counted separately.
Window: [t_fl - 5 d, t_fl + 3 d].

Outputs:
  results/decam_exposures.csv
  results/decam_matches.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossmatch_ztf import cadence_metrics  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
TODAY = pd.Timestamp("2026-12-26")
DES_PROPOSALS = {"2012B-0001"}  # Dark Energy Survey


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
    tier = cat[cat.decam_tier].sort_values("dist_mpc").copy()
    d = pd.read_csv(ROOT / "data" / "decam_meta" / "decam_instcal_all.csv", low_memory=False)
    d["dt"] = pd.to_datetime(d.dateobs_center, utc=True, format="mixed")
    d["mjd"] = d.dt.map(lambda t: t.to_julian_date()) - 2400000.5
    d["release"] = pd.to_datetime(d.release_date, errors="coerce")
    d["public"] = d.release.notna() & (d.release <= TODAY)
    d["band"] = d.ifilter.astype(str).str.split().str[0]
    has_corn = d[["CORN1RA", "CORN2RA", "CORN3RA", "CORN4RA", "CORN1DEC", "CORN3DEC"]].notna().all(axis=1)
    ra_c = d[["CORN1RA", "CORN2RA", "CORN3RA", "CORN4RA"]]
    dec_c = d[["CORN1DEC", "CORN2DEC", "CORN3DEC", "CORN4DEC"]]
    d["ra_lo"], d["ra_hi"] = ra_c.min(axis=1), ra_c.max(axis=1)
    d["dec_lo"], d["dec_hi"] = dec_c.min(axis=1), dec_c.max(axis=1)
    # RA wrap: if the box spans more than 180 deg, treat as crossing RA=0.
    wrap = (d.ra_hi - d.ra_lo) > 180
    d["ra_wrap"] = wrap
    d["has_corn"] = has_corn
    print("DECam metadata rows:", len(d), "public:", int(d.public.sum()), "with corners:", int(has_corn.sum()))

    mjd_all = d.mjd.values
    order = np.argsort(mjd_all)
    ds = d.iloc[order].reset_index(drop=True)
    mj = ds.mjd.values

    exp_rows, summ = [], []
    for row in tier.itertuples():
        base = {"iau_name": row.iau_name, "sn_id": row.sn_id, "ra_deg": row.ra_deg, "dec_deg": row.dec_deg,
                "z": row.z, "dist_mpc": row.dist_mpc, "dist_mod": row.dist_mod, "av_mw": row.av_mw,
                "disc_mjd": row.disc_mjd, "est_t_fl_mjd": row.est_t_fl_mjd, "m_v_at_M13": row.m_v_at_M13}
        lo = np.searchsorted(mj, row.est_t_fl_mjd - 5, "left")
        hi = np.searchsorted(mj, row.est_t_fl_mjd + 3, "right")
        w = ds.iloc[lo:hi]
        if len(w):
            ra0, de0 = row.ra_deg, row.dec_deg
            in_box = (de0 >= w.dec_lo) & (de0 <= w.dec_hi)
            normal = (ra0 >= w.ra_lo) & (ra0 <= w.ra_hi)
            # Boxes that cross RA = 0: the target is inside if ra >= ra_hi or ra <= ra_lo.
            wrapped = (ra0 >= w.ra_hi) | (ra0 <= w.ra_lo)
            in_ra = np.where(w.ra_wrap, wrapped, normal)
            box_ok = w.has_corn & in_box & in_ra
            sep = np.degrees(np.arccos(np.clip(
                np.sin(np.radians(de0)) * np.sin(np.radians(w.dec_center)) +
                np.cos(np.radians(de0)) * np.cos(np.radians(w.dec_center)) *
                np.cos(np.radians(w.ra_center - ra0)), -1, 1)))
            circ_ok = (~w.has_corn) & (sep <= 1.1)
            w = w[box_ok | circ_ok].copy()
            w["sep_deg"] = sep[box_ok | circ_ok]
        n_prop = int((~w.public).sum()) if len(w) else 0
        wp = w[w.public] if len(w) else w
        if len(wp):
            # Remove duplicate pipeline versions of the same exposure.
            wp = wp.sort_values("mjd").copy()
            wp["mjd_round"] = wp.mjd.round(4)
            wp = wp.drop_duplicates(["mjd_round", "band"])
        m = cadence_metrics(wp.mjd.values if len(wp) else [], 0.5)  # Chile night crosses 00 UTC
        rec = {**base, "query_status": "ok", "n_proprietary_in_window": n_prop, **m}
        if len(wp):
            wp["phase_fl_d"] = wp.mjd - row.est_t_fl_mjd
            for _, x in wp.iterrows():
                exp_rows.append({"iau_name": row.iau_name, "sn_id": row.sn_id, "mjd": x.mjd,
                                 "dateobs_utc": x.dateobs_center, "phase_fl_d": x.phase_fl_d,
                                 "phase_disc_d": x.mjd - row.disc_mjd, "filter": x.band,
                                 "exptime_s": x.exposure, "proposal": x.proposal, "object": x.OBJECT,
                                 "release_date": x.release_date, "seeing": x.seeing,
                                 "ra_center": x.ra_center, "dec_center": x.dec_center, "sep_deg": x.sep_deg,
                                 "md5sum": x.md5sum, "archive_filename": x.archive_filename,
                                 "retrieve_url": f"https://astroarchive.noirlab.edu/api/retrieve/{x.md5sum}/"})
            early = wp[(wp.mjd >= row.est_t_fl_mjd - 2) & (wp.mjd <= row.est_t_fl_mjd + 2)]
            pre = wp[(wp.mjd >= row.est_t_fl_mjd - 5) & (wp.mjd < row.est_t_fl_mjd - 2)]
            nid = np.floor(wp.mjd.values + 0.5).astype(int)
            per_night = pd.Series(nid).value_counts()
            dts = np.diff(np.sort(wp.mjd.values)) * 24 * 60
            rec.update({"n_exp_early_pm2d": len(early), "n_exp_pre_baseline": len(pre),
                        "max_exp_per_night": int(per_night.max()),
                        "filters": ",".join(sorted(wp.band.unique())),
                        "proposals": ",".join(sorted(set(map(str, wp.proposal)))),
                        "objects": ";".join(sorted(set(map(str, wp.OBJECT))))[:200],
                        "median_exptime_s": float(wp.exposure.median()),
                        "total_exptime_s": float(wp.exposure.sum()),
                        "minute_cadence": bool(len(dts) and np.min(dts) < 10.0),
                        "des_program": bool(set(map(str, wp.proposal)) & DES_PROPOSALS)})
        summ.append(rec)
    pd.DataFrame(exp_rows).to_csv(RES / "decam_exposures.csv", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(RES / "decam_matches.csv", index=False)
    print("targets:", len(s), "with public exposures:", int((s.n_exp > 0).sum()),
          "sub-12h cadence:", int(s.sub12h_cadence.fillna(False).astype(bool).sum()),
          "with proprietary-only coverage:", int(((s.n_exp == 0) & (s.n_proprietary_in_window > 0)).sum()))


if __name__ == "__main__":
    main()
