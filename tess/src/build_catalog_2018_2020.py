#!/usr/bin/env python3
"""Build the very nearby Type Ia supernova catalog for 2018-07-01 .. 2020-11-30.

Selection: spectroscopically classified Type Ia (same type rules as
src/build_catalog.py), discovery date in the window, and z <= 0.01 or a
redshift-independent distance <= 40 Mpc.

Sources: Rochester Astronomy yearly pages sn2018/, sn2019/, sn2020/ (parsed into
data/rochester_parsed_2018_2020.csv), ZTF BTS explorer CSV, TNS public objects
CSV, NED redshifts and NED-D distances, IRSA S&F 2011 extinction.

Outputs:
  data/snia_catalog_2018_2020.csv
  results/missing_redshift_ia_2018_2020.csv
"""
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_catalog as bc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
RESULTS = ROOT / "results"

DATE_MIN = pd.Timestamp("2018-07-01")
DATE_MAX = pd.Timestamp("2020-11-30 23:59:59")
BAD_DATES = []
Z_MAX = 0.010
D_MAX = 40.0


def main():
    ro = pd.read_csv(DATA / "rochester_parsed_2018_2020.csv", dtype={"rochester_id": str})
    bts = pd.read_csv(RAW / "bts_all.csv")
    bts["bts_id"] = bts["IAUID"].astype(str).str.replace(r"^(SN|AT)\s*", "", regex=True)
    bts_by_id = {r.bts_id: r for r in bts.itertuples()}
    tns = pd.read_csv(RAW / "tns_public_objects.csv", skiprows=1, low_memory=False)
    tns["name"] = tns["name"].astype(str)
    tns_by_id = {r.name: r for r in tns.itertuples()}

    def safe_time(x):
        try:
            return bc.frac_date_to_time(x)
        except Exception:  # noqa: BLE001
            BAD_DATES.append(x)
            return None
    ro["disc_time"] = ro["disc_datestr"].apply(safe_time)
    ro["disc_dt"] = ro["disc_time"].apply(lambda t: pd.Timestamp(t.iso) if t is not None else pd.NaT)
    ro["coord_from_tns"] = False
    ro_ids = set(ro["rochester_id"])
    ro_type = dict(zip(ro["rochester_id"], ro["type_raw"].fillna("")))

    tns["dd"] = pd.to_datetime(tns["discoverydate"], errors="coerce")
    extra = []
    for tr in tns.itertuples():
        ty = str(tr.type)
        if not ty.startswith("SN Ia") or "Computed" in ty:
            continue
        if pd.isna(tr.dd) or tr.dd < DATE_MIN or tr.dd > DATE_MAX:
            continue
        rid = tr.name
        if rid in ro_ids and bc.is_ia(ro_type.get(rid, "")):
            continue
        if rid in ro_ids and str(ro_type.get(rid, "")).startswith(("II", "Ib", "Ic", "IIn")):
            continue
        zt = pd.to_numeric(pd.Series([tr.redshift]), errors="coerce").iloc[0]
        base = ro[ro["rochester_id"] == rid]
        extra.append({
            "rochester_id": rid,
            "type_raw": ty.replace("SN ", "").replace("-like", ""),
            "aliases": str(tr.internal_names) if isinstance(tr.internal_names, str) else "",
            "disc_datestr": "",
            "disc_time": Time(tr.discoverydate, scale="utc"),
            "disc_dt": tr.dd,
            "ra_deg": float(tr.ra), "dec_deg": float(tr.declination),
            "z_sn": float(zt) if pd.notna(zt) else None,
            "z_host": float(base.iloc[0]["z_host"]) if len(base) and pd.notna(base.iloc[0]["z_host"]) else None,
            "host": base.iloc[0]["host"] if len(base) and isinstance(base.iloc[0]["host"], str) else "",
            "source_page": "TNS public objects CSV (wis-tns.org)",
            "coord_from_tns": True,
            "rochester_listed_type": ro_type.get(rid, "not listed"),
        })
    print("TNS Ia in window not classified Ia on Rochester:", len(extra))
    for e in extra:
        print("   ", e["rochester_id"], e["type_raw"], "| Rochester:", e["rochester_listed_type"])

    ia = ro[ro["type_raw"].apply(bc.is_ia)].copy()
    ia = ia[(ia["disc_dt"] >= DATE_MIN) & (ia["disc_dt"] <= DATE_MAX)].copy()
    print("Rochester spectroscopic Ia in window:", len(ia), "| unparsable discovery dates:", BAD_DATES)
    if extra:
        ia = pd.concat([ia, pd.DataFrame(extra)], ignore_index=True)
    ia = ia.drop_duplicates(subset="rochester_id")

    records, missing = [], []
    for r in ia.itertuples():
        rid = r.rochester_id
        z_host = r.z_host if pd.notna(r.z_host) else None
        z_sn = r.z_sn if pd.notna(r.z_sn) else None
        if z_sn is not None and z_sn <= 0:
            z_sn = None
        if z_host is not None and z_host <= 0:
            z_host = None
        b = bts_by_id.get(rid)
        z_bts = None
        if b is not None:
            try:
                z_bts = float(b.redshift)
            except (TypeError, ValueError):
                z_bts = None
        z_tns = bc.rid_tns_z(rid, tns_by_id)
        z_note = ""
        if z_host is not None and z_host < 0.001 and z_sn is not None and abs(z_sn - z_host) > 0.001:
            z_note = f"Rochester zhost={z_host} ignored as unreliable; "
            z_host_use = None
        else:
            z_host_use = z_host
        if z_host_use is not None:
            z, z_src = z_host_use, "Rochester zhost"
        elif z_sn is not None:
            z, z_src = z_sn, "Rochester z (SN)"
        elif z_bts is not None and z_bts > 0:
            z, z_src = z_bts, "ZTF BTS redshift"
        elif z_tns is not None:
            z, z_src = z_tns, "TNS public objects CSV redshift"
        else:
            info = bc.ned_sn_info(rid)
            zs = info.get("redshifts", []) if isinstance(info, dict) else []
            if zs:
                fid = [x for x in zs if x["fiducial"] == "True"] or zs
                z, z_src = fid[0]["z"], f"NED SN redshift ({fid[0]['ref']})"
            else:
                z, z_src = None, ""
        if z is not None and z <= 0:
            z, z_src = None, ""
        host = r.host if isinstance(r.host, str) else ""
        host_clean = host if host and "anonymous" not in host.lower() else ""
        ridist = None
        if host_clean and (z is None or z < 0.005):
            hd = bc.ned_host_distances(host_clean)
            if isinstance(hd, dict) and hd.get("distances"):
                ridist = bc.choose_distance(hd["distances"])
            if z is None and isinstance(hd, dict) and hd.get("redshifts"):
                z, z_src = float(np.median(hd["redshifts"])), f"NED host redshift ({host_clean})"
        if z is None and ridist is None:
            # also try NED-D on the SN itself
            hd = bc.ned_host_distances(f"SN {rid}")
            if isinstance(hd, dict) and hd.get("distances"):
                ridist = bc.choose_distance(hd["distances"])
        keep = (z is not None and z <= Z_MAX + 0.00005) or (ridist is not None and ridist["dist_mpc"] <= D_MAX)
        if not keep:
            if z is None:
                missing.append({"rochester_id": rid, "disc_datestr": r.disc_datestr, "type_raw": r.type_raw,
                                "host": host, "ra_deg": r.ra_deg, "dec_deg": r.dec_deg,
                                "note": "no redshift in Rochester, BTS, TNS, or NED"})
            continue
        conflict = ""
        zs_cmp = [v for v in (z_sn, z_host, z_bts, z_tns) if v is not None and v > 0]
        if len(zs_cmp) >= 2 and (max(zs_cmp) - min(zs_cmp)) > 0.003:
            conflict = "redshift disagreement: " + ", ".join(
                f"{lab}={v}" for lab, v in (("Rochester_SN", z_sn), ("Rochester_host", z_host),
                                          ("BTS", z_bts), ("TNS", z_tns)) if v is not None)
        tns_row = tns_by_id.get(rid)
        records.append(dict(rid=rid, r=r, b=b, z=z, z_src=z_note + z_src, z_sn=z_sn, z_host=z_host,
                            z_bts=z_bts, z_tns=z_tns, host=host, ridist=ridist, conflict=conflict,
                            tns_type=str(tns_row.type) if tns_row is not None else "",
                            tns_prefix=str(tns_row.name_prefix) if tns_row is not None else ""))

    out = []
    for rec in records:
        r = rec["r"]
        rid = rec["rid"]
        ra, dec = r.ra_deg, r.dec_deg
        coord_src = "TNS public objects CSV" if bool(getattr(r, "coord_from_tns", False)) else "Rochester (wikisky link; RA converted from decimal hours)"
        if pd.isna(ra) or pd.isna(dec):
            info = bc.ned_sn_info(rid)
            if "ra" in info:
                ra, dec = info["ra"], info["dec"]
                coord_src = "NED"
        z = rec["z"]
        if rec["ridist"] is not None:
            dist = rec["ridist"]["dist_mpc"]
            mu = rec["ridist"]["mod"] if rec["ridist"]["mod"] is not None else 5 * math.log10(dist) + 25
            dist_src = f"{rec['ridist']['method']}; refs {rec['ridist']['refs']}"
            dist_kind = "redshift-independent"
        elif z is not None and z > 0:
            dist = float(bc.COSMO.luminosity_distance(z).to(u.Mpc).value)
            mu = 5 * math.log10(dist) + 25
            dist_src = f"luminosity distance from z={z:.6f} ({rec['z_src']}), FlatLCDM H0=70 Om0=0.3"
            dist_kind = "redshift"
        else:
            dist, mu, dist_src, dist_kind = np.nan, np.nan, "no usable redshift or distance", ""
        # apply distance cut: keep if d <= 40 Mpc, or z <= 0.01 when distance is redshift-based
        if not ((dist == dist and dist <= D_MAX) or (z is not None and z <= Z_MAX + 0.00005 and dist_kind == "redshift")):
            continue
        d = bc.dust_ebv(float(ra), float(dec)) if pd.notna(ra) else {}
        ebv = d.get("sf11_ebv", np.nan)
        av = 3.1 * ebv if ebv == ebv else np.nan
        t = r.disc_time
        disc_mjd = float(t.mjd)
        sn_type = rec_type = r.type_raw if str(r.type_raw).startswith("SN") else "SN " + str(r.type_raw)
        names = [a.strip() for a in re.split(r"[;,]", r.aliases if isinstance(r.aliases, str) else "") if a.strip()]
        if rec["b"] is not None:
            names.append(str(rec["b"].ZTFID))
        out.append({
            "iau_name": f"SN {rid}",
            "other_names": ";".join(sorted(set(names))),
            "sn_type": sn_type,
            "ra_deg": round(float(ra), 6) if pd.notna(ra) else np.nan,
            "dec_deg": round(float(dec), 6) if pd.notna(dec) else np.nan,
            "coord_source": coord_src,
            "host": rec["host"],
            "z": z, "z_source": rec["z_src"],
            "z_sn_rochester": rec["z_sn"], "z_host_rochester": rec["z_host"],
            "z_bts": rec["z_bts"], "z_tns": rec["z_tns"], "z_conflict": rec["conflict"],
            "tns_type": rec["tns_type"],
            "dist_mpc": round(dist, 3) if dist == dist else np.nan,
            "dist_kind": dist_kind, "dist_source": dist_src,
            "dist_mod": round(mu, 4) if mu == mu else np.nan,
            "ebv_mw": ebv, "av_mw": round(av, 4) if av == av else np.nan,
            "ebv_source": "IRSA dust, Schlafly & Finkbeiner 2011 ref pixel; A_V = 3.1 E(B-V)",
            "disc_date_utc": t.iso[:19], "disc_mjd": round(disc_mjd, 4),
            "est_t_fl_mjd": round(disc_mjd - 5.0, 4),
            "est_t_fl_method": "rough: disc_mjd - 5 d",
            "m_v_at_M13": round(-13 + mu + av, 3) if mu == mu else np.nan,
            "in_bts": rec["b"] is not None,
            "provenance": f"{r.source_page} entry {rid}",
        })
    df = pd.DataFrame(out).sort_values("disc_mjd").reset_index(drop=True)
    df = df.drop_duplicates(subset="iau_name")
    df.to_csv(DATA / "snia_catalog_2018_2020.csv", index=False)
    pd.DataFrame(missing).to_csv(RESULTS / "missing_redshift_ia_2018_2020.csv", index=False)
    print("catalog rows", len(df), "missing redshift", len(missing))
    print(df[["iau_name", "sn_type", "z", "dist_mpc", "dist_kind", "disc_date_utc", "host", "z_conflict"]].to_string())


if __name__ == "__main__":
    main()
