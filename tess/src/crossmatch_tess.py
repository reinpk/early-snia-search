#!/usr/bin/env python3
"""Cross-match the nearby SN Ia catalog against TESS sectors, cameras, CCDs and MAST FFIs.

Sector dates:
  * MIT TESS_FFI_observation_times.csv (science FFI intervals per orbit), sectors through 111.
  * Sector 112 had started (orbit table TESS_orbit_times.csv) but has no FFI rows yet;
    its orbit start/end are used and flagged as scheduled/ongoing.

Pointing: tess-point tess_stars2px_function_entry (includes predicted pointings).
Archive: astroquery.mast.Tesscut.get_sectors, which lists sectors whose archived
FFIs contain the position.

Windows (MJD):
  early  : [est_t_fl - 5, est_t_fl + 3]
  wide   : [disc_mjd - 25, disc_mjd + 10]

Output: data/tess_matched_snia.csv (one row per target-sector match)
        data/tess_match_summary.csv (one row per catalog target)
        data/tess_sector_schedule.csv
"""
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
CACHE = DATA / "mast_cache"
CACHE.mkdir(parents=True, exist_ok=True)


def sector_schedule():
    ffi = pd.read_csv(RAW / "TESS_FFI_observation_times.csv", comment="#")
    orb = pd.read_csv(RAW / "TESS_orbit_times.csv", comment="#")
    rows = []
    for sec, g in ffi.groupby("Sector"):
        rows.append({"sector": int(sec),
                     "start_utc": g["Start Time"].min(),
                     "end_utc": g["End Time"].max(),
                     "date_source": "MIT TESS_FFI_observation_times.csv"})
    have = {r["sector"] for r in rows}
    for sec, g in orb.groupby("Sector"):
        if int(sec) in have or int(sec) < 32:
            continue
        rows.append({"sector": int(sec),
                     "start_utc": g["Start of Orbit"].min(),
                     "end_utc": g["End of Orbit"].max(),
                     "date_source": "MIT TESS_orbit_times.csv (orbit span; FFI times not yet listed)"})
    df = pd.DataFrame(rows).sort_values("sector")
    df["start_mjd"] = Time(df["start_utc"].tolist(), scale="utc").mjd
    df["end_mjd"] = Time(df["end_utc"].tolist(), scale="utc").mjd
    df["start_btjd"] = df["start_mjd"] - 56999.5
    df["end_btjd"] = df["end_mjd"] - 56999.5
    df = df[df.sector >= 32].reset_index(drop=True)
    df.to_csv(DATA / "tess_sector_schedule.csv", index=False)
    return df


def tess_point_hits(ra, dec):
    import tess_stars2px as tp
    out = tp.tess_stars2px_function_entry(0, float(ra), float(dec))
    # returns (starID, ecl_lon, ecl_lat, sector, camera, ccd, colpix, rowpix, scinfo)
    hits = {}
    for s, cam, ccd, col, row in zip(out[3], out[4], out[5], out[6], out[7]):
        hits[int(s)] = {"camera": int(cam), "ccd": int(ccd),
                        "col": float(col), "row": float(row)}
    return hits


def mast_sectors(name, ra, dec):
    from astroquery.mast import Tesscut
    p = CACHE / (name.replace(" ", "_") + ".json")
    if p.exists():
        return json.loads(p.read_text())
    last = None
    for attempt in range(4):
        try:
            t = Tesscut.get_sectors(coordinates=SkyCoord(ra * u.deg, dec * u.deg))
            res = [{"sector": int(r["sector"]), "camera": int(r["camera"]), "ccd": int(r["ccd"])} for r in t]
            p.write_text(json.dumps(res))
            return res
        except Exception as e:  # noqa: BLE001
            last = str(e)
            time.sleep(5 * (attempt + 1))
    return {"error": last}


def overlaps(a0, a1, b0, b1):
    return (a0 <= b1) and (b0 <= a1)


def main():
    cat = pd.read_csv(DATA / "snia_catalog_2020_2026.csv")
    sched = sector_schedule()
    print(sched[["sector", "start_utc", "end_utc"]].to_string())
    sched_by = {int(r.sector): r for r in sched.itertuples()}

    match_rows = []
    summary = []
    for c in cat.itertuples():
        tp_hits = tess_point_hits(c.ra_deg, c.dec_deg)
        mast = mast_sectors(c.iau_name, c.ra_deg, c.dec_deg)
        mast_err = isinstance(mast, dict)
        mast_hits = {} if mast_err else {m["sector"]: m for m in mast}
        sectors = sorted(set(tp_hits) | set(mast_hits))
        disc = float(c.disc_mjd)
        tfl = float(c.est_t_fl_mjd)
        e0, e1 = tfl - 5.0, tfl + 3.0
        w0, w1 = disc - 25.0, disc + 10.0
        n_early = n_wide = n_mast = 0
        desc = []
        for s in sectors:
            if s not in sched_by:
                continue  # before sector 32 or no dates
            sr = sched_by[s]
            early = overlaps(sr.start_mjd, sr.end_mjd, e0, e1)
            wide = overlaps(sr.start_mjd, sr.end_mjd, w0, w1)
            if not (early or wide):
                continue
            in_mast = s in mast_hits
            cam = mast_hits[s]["camera"] if in_mast else tp_hits.get(s, {}).get("camera")
            ccd = mast_hits[s]["ccd"] if in_mast else tp_hits.get(s, {}).get("ccd")
            n_early += int(early)
            n_wide += int(wide)
            n_mast += int(in_mast)
            desc.append(f"S{s}/cam{cam}/ccd{ccd}{'/MAST' if in_mast else '/noMAST'}"
                        f"{'/early' if early else ''}{'/wide' if wide else ''}")
            match_rows.append({
                "iau_name": c.iau_name,
                "sn_type": c.sn_type,
                "ra_deg": c.ra_deg,
                "dec_deg": c.dec_deg,
                "z": c.z,
                "dist_mpc": c.dist_mpc,
                "dist_mod": c.dist_mod,
                "av_mw": c.av_mw,
                "m_v_at_M13": c.m_v_at_M13,
                "distance_uncertain": c.distance_uncertain,
                "disc_date_utc": c.disc_date_utc,
                "disc_mjd": disc,
                "est_t_fl_mjd": tfl,
                "sector": s,
                "camera": cam,
                "ccd": ccd,
                "colpix_tesspoint": tp_hits.get(s, {}).get("col"),
                "rowpix_tesspoint": tp_hits.get(s, {}).get("row"),
                "sector_start_utc": sr.start_utc,
                "sector_end_utc": sr.end_utc,
                "sector_start_mjd": round(sr.start_mjd, 4),
                "sector_end_mjd": round(sr.end_mjd, 4),
                "sector_date_source": sr.date_source,
                "overlap_early_window": early,
                "overlap_wide_window": wide,
                "in_tess_point": s in tp_hits,
                "mast_ffi_available": in_mast,
                "mast_query_error": mast_err,
                "days_sector_start_minus_disc": round(sr.start_mjd - disc, 2),
                "days_sector_end_minus_disc": round(sr.end_mjd - disc, 2),
            })
        summary.append({
            "iau_name": c.iau_name,
            "tess_point_sectors": ";".join(str(s) for s in sorted(tp_hits)),
            "mast_sectors": "query_error" if mast_err else ";".join(str(s) for s in sorted(mast_hits)),
            "n_sector_matches_early": n_early,
            "n_sector_matches_wide": n_wide,
            "n_sector_matches_mast": n_mast,
            "tess_match_summary": "; ".join(desc),
        })
        print(c.iau_name, "; ".join(desc) if desc else "-")

    m = pd.DataFrame(match_rows)
    m.to_csv(DATA / "tess_matched_snia.csv", index=False)
    pd.DataFrame(summary).to_csv(DATA / "tess_match_summary.csv", index=False)
    print("match rows", len(m), "targets matched", m.iau_name.nunique() if len(m) else 0)
    if len(m):
        print("targets with MAST FFI", m[m.mast_ffi_available].iau_name.nunique())
        print("early-window targets", m[m.overlap_early_window].iau_name.nunique())


if __name__ == "__main__":
    main()
