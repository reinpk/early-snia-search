#!/usr/bin/env python3
"""Cross-match the 2018-2020 very nearby SN Ia catalog against TESS sectors 1-31.

Also applies documented redshift revisions (classification reports) and writes
the cleaned catalog back with a `sample_status` column.

Inputs:  data/snia_catalog_2018_2020.csv
         data/raw/TESS_FFI_observation_times.csv (MIT)
Outputs: data/tess_sector_schedule_1_31.csv
         data/tess_matched_snia_2018_2020.csv
         data/tess_match_summary_2018_2020.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossmatch_tess import tess_point_hits, mast_sectors, overlaps  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"

# Redshift revisions from classification reports (checked 2026-12-26).
REVISIONS = {
    "SN 2019bua": "excluded: TNS/ZTF classification z=0.07 and NED SN redshift 0.0757; Rochester z=0.01 came from an earlier SCAT SNID estimate (TNSCR 406). Our SNID-style cross-correlation of the public ZTF spectrum gives z=0.077",
    "SN 2019vrg": "excluded: Asiago classification ATel #13333 gives z=0.14 (background SN Ia); Rochester zhost=0.007 of NGC 2273A is not the SN redshift; TNS z=0.14",
    "SN 2020ufe": "excluded: TNS AstroNote 2020-190, TNS and ZTF BTS give z=0.075; Rochester z=0.0032 is not supported",
}


def schedule_1_31():
    ffi = pd.read_csv(RAW / "TESS_FFI_observation_times.csv", comment="#")
    rows = []
    for sec, g in ffi.groupby("Sector"):
        if 1 <= int(sec) <= 31:
            rows.append({"sector": int(sec), "start_utc": g["Start Time"].min(), "end_utc": g["End Time"].max(),
                         "date_source": "MIT TESS_FFI_observation_times.csv"})
    df = pd.DataFrame(rows).sort_values("sector")
    df["start_mjd"] = Time(df["start_utc"].tolist(), scale="utc").mjd
    df["end_mjd"] = Time(df["end_utc"].tolist(), scale="utc").mjd
    df.to_csv(DATA / "tess_sector_schedule_1_31.csv", index=False)
    return df


def main():
    cat = pd.read_csv(DATA / "snia_catalog_2018_2020.csv")
    cat["sample_status"] = "included"
    cat["revision_note"] = ""
    for name, note in REVISIONS.items():
        m = cat.iau_name == name
        cat.loc[m, "sample_status"] = "excluded_redshift_revision"
        cat.loc[m, "revision_note"] = note
    cat.loc[cat.iau_name == "SN 2019gth", "revision_note"] = (
        "kept: ePESSTO+ ATel #12856 lists z=0.010; TNS public CSV lists 0.1, treated as a typo")
    cat.to_csv(DATA / "snia_catalog_2018_2020.csv", index=False)

    sched = schedule_1_31()
    print(sched[["sector", "start_utc", "end_utc"]].to_string())
    by = {int(r.sector): r for r in sched.itertuples()}

    rows, summ = [], []
    for c in cat.itertuples():
        tp = tess_point_hits(c.ra_deg, c.dec_deg)
        mast = mast_sectors(c.iau_name, c.ra_deg, c.dec_deg)
        err = isinstance(mast, dict)
        mh = {} if err else {m["sector"]: m for m in mast}
        disc = float(c.disc_mjd)
        tfl = float(c.est_t_fl_mjd)
        e0, e1 = tfl - 5.0, tfl + 3.0
        w0, w1 = disc - 25.0, disc + 10.0
        desc = []
        for s in sorted(set(tp) | set(mh)):
            if s not in by:
                continue
            sr = by[s]
            early = overlaps(sr.start_mjd, sr.end_mjd, e0, e1)
            wide = overlaps(sr.start_mjd, sr.end_mjd, w0, w1)
            if not (early or wide):
                continue
            in_mast = s in mh
            cam = mh[s]["camera"] if in_mast else tp.get(s, {}).get("camera")
            ccd = mh[s]["ccd"] if in_mast else tp.get(s, {}).get("ccd")
            desc.append(f"S{s}/cam{cam}/ccd{ccd}{'/MAST' if in_mast else '/noMAST'}{'/early' if early else ''}{'/wide' if wide else ''}")
            rows.append({
                "iau_name": c.iau_name, "sn_type": c.sn_type, "ra_deg": c.ra_deg, "dec_deg": c.dec_deg,
                "z": c.z, "dist_mpc": c.dist_mpc, "dist_mod": c.dist_mod, "av_mw": c.av_mw,
                "m_v_at_M13": c.m_v_at_M13, "sample_status": c.sample_status,
                "disc_date_utc": c.disc_date_utc, "disc_mjd": disc, "est_t_fl_mjd": tfl,
                "sector": s, "camera": cam, "ccd": ccd,
                "sector_start_utc": sr.start_utc, "sector_end_utc": sr.end_utc,
                "sector_start_mjd": round(sr.start_mjd, 4), "sector_end_mjd": round(sr.end_mjd, 4),
                "overlap_early_window": early, "overlap_wide_window": wide,
                "in_tess_point": s in tp, "mast_ffi_available": in_mast, "mast_query_error": err,
                "days_sector_start_minus_disc": round(sr.start_mjd - disc, 2),
                "days_sector_end_minus_disc": round(sr.end_mjd - disc, 2),
            })
        summ.append({"iau_name": c.iau_name, "sample_status": c.sample_status,
                     "tess_point_sectors": ";".join(str(s) for s in sorted(tp)),
                     "mast_sectors": "query_error" if err else ";".join(str(s) for s in sorted(mh)),
                     "tess_match_summary": "; ".join(desc)})
        print(c.iau_name, c.sample_status, "; ".join(desc) if desc else "-")
    pd.DataFrame(rows).to_csv(DATA / "tess_matched_snia_2018_2020.csv", index=False)
    pd.DataFrame(summ).to_csv(DATA / "tess_match_summary_2018_2020.csv", index=False)
    print("match rows", len(rows))


if __name__ == "__main__":
    main()
