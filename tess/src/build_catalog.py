#!/usr/bin/env python3
"""Build the deduplicated nearby Type Ia supernova catalog, Dec 2020 - Dec 2026.

Inputs (from src/fetch_sources.py and src/parse_rochester.py):
  data/rochester_parsed.csv
  data/raw/bts_all.csv

Enrichment:
  * NED (astroquery.ipac.ned): SN redshift when missing, host redshift-independent
    distances (NED-D) for hosts with z < 0.005 or unknown z.
  * IRSA Galactic dust (Schlafly & Finkbeiner 2011 recalibration of SFD).

Selection:
  * Rochester type is a spectroscopic Type Ia (sub)class: Ia, Ia-91T, Ia-91bg,
    Ia-pec, Ia-02cx / Iax, Ia-CSM, Ia-SC, Ia-99aa. "Computed" (photometric),
    "Ia?" and objects reclassified away from Ia are excluded.
  * Discovery date 2020-12-01 .. 2026-12-26.
  * z <= 0.015, where z is the host redshift if listed, else the SN redshift.
    Objects with no redshift in Rochester/BTS are checked in NED and kept if
    NED gives z <= 0.015; otherwise logged in results/missing_redshift_ia.csv.
  * Objects whose redshift-independent distance is <= 65 Mpc are kept even if
    the redshift implies a larger distance (flagged).

Output: data/snia_catalog_2020_2026.csv
"""
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
RESULTS = ROOT / "results"
CACHE = DATA / "ned_cache"
CACHE.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

DATE_MIN = pd.Timestamp("2020-12-01")
DATE_MAX = pd.Timestamp("2026-12-26 23:59:59")
Z_MAX = 0.015
# Documented redshift revisions from TNS classification reports (checked 2026-12-26).
Z_OVERRIDES = {
    # TNS classification report: host emission gives z = 0.0255 +/- 0.0005, revising z = 0.0015.
    "2024xqt": (0.0255, "TNS classification report (host emission z=0.0255+/-0.0005), revises Rochester z=0.0015"),
}


def rid_tns_z(rid, tns_by_id):
    tr = tns_by_id.get(rid)
    if tr is None:
        return None
    try:
        v = float(tr.redshift)
    except (TypeError, ValueError):
        return None
    return v if v > 0 else None
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)

IA_OK = re.compile(r"^(Ia|Iax)")
IA_BAD = re.compile(r"Computed|\?|was Ia", re.I)


def is_ia(t):
    t = str(t).strip()
    return bool(IA_OK.match(t)) and not IA_BAD.search(t)


def frac_date_to_time(s):
    """Rochester 'YYYY/MM/DD.fff' -> astropy Time."""
    if not isinstance(s, str) or not s:
        return None
    m = re.match(r"(\d{4})/(\d{2})/(\d{2})(?:\.(\d+))?", s)
    if not m:
        return None
    base = Time(f"{m.group(1)}-{m.group(2)}-{m.group(3)} 00:00:00", scale="utc")
    frac = float("0." + m.group(4)) if m.group(4) else 0.0
    return base + frac


def ned_name(rid):
    return f"SN {rid}"


def cache_json(key, fn):
    p = CACHE / (re.sub(r"[^A-Za-z0-9_.-]", "_", key) + ".json")
    if p.exists():
        return json.loads(p.read_text())
    for attempt in range(3):
        try:
            val = fn()
            p.write_text(json.dumps(val))
            return val
        except Exception as e:  # noqa: BLE001
            msg = str(e)
            if "resolve input object name" in msg or "not found" in msg.lower():
                p.write_text(json.dumps({"error": "not_found"}))
                return {"error": "not_found"}
            time.sleep(3 * (attempt + 1))
            last = msg
    return {"error": last[:300]}


def ned_sn_info(rid):
    from astroquery.ipac.ned import Ned

    def fn():
        out = {}
        t = Ned.query_object(ned_name(rid))
        out["ra"] = float(t["RA"][0])
        out["dec"] = float(t["Dec"][0])
        z = Ned.get_table(ned_name(rid), table="redshifts")
        zs = []
        for row in z:
            try:
                zs.append({"z": float(row["Redshift (z)"]), "ref": str(row["Reference"]),
                           "fiducial": str(row["Fiducial"])})
            except Exception:  # noqa: BLE001
                pass
        out["redshifts"] = zs
        return out

    return cache_json(f"sn_{rid}", fn)


def ned_host_distances(host):
    from astroquery.ipac.ned import Ned

    def fn():
        d = Ned.get_table(host, table="distances")
        rows = []
        for row in d:
            try:
                dist = float(row["Distance"])
            except Exception:  # noqa: BLE001
                continue
            try:
                mod = float(row["(m-M)"])
            except Exception:  # noqa: BLE001
                mod = None
            rows.append({"dist_mpc": dist, "mod": mod, "method": str(row["Method"]),
                         "ref": str(row["Reference"])})
        zz = []
        try:
            z = Ned.get_table(host, table="redshifts")
            for row in z:
                try:
                    zz.append(float(row["Redshift (z)"]))
                except Exception:  # noqa: BLE001
                    pass
        except Exception:  # noqa: BLE001
            pass
        return {"distances": rows, "redshifts": zz}

    return cache_json(f"host_{host}", fn)


PREF_METHODS = ["Cepheids", "TRGB", "Tip of the Red Giant Branch", "SBF", "Surface Brightness Fluctuations"]


def choose_distance(rows):
    """Pick a redshift-independent distance from NED-D rows.

    Preference order: Cepheids, TRGB, SBF (median if several), otherwise the
    median of all listed redshift-independent distances. Returns dict or None.
    """
    if not rows:
        return None
    for meth in PREF_METHODS:
        sel = [r for r in rows if meth.lower() in r["method"].lower()]
        if sel:
            d = float(np.median([r["dist_mpc"] for r in sel]))
            mods = [r["mod"] for r in sel if r["mod"] is not None]
            return {"dist_mpc": d, "mod": float(np.median(mods)) if mods else None,
                    "method": f"NED-D median of {len(sel)} {meth}",
                    "refs": ";".join(sorted({r["ref"] for r in sel}))}
    sel = [r for r in rows if "redshift" not in r["method"].lower()]
    if not sel:
        return None
    d = float(np.median([r["dist_mpc"] for r in sel]))
    mods = [r["mod"] for r in sel if r["mod"] is not None]
    return {"dist_mpc": d, "mod": float(np.median(mods)) if mods else None,
            "method": f"NED-D median of {len(sel)} redshift-independent ({', '.join(sorted({r['method'] for r in sel}))[:120]})",
            "refs": ";".join(sorted({r["ref"] for r in sel}))}


def dust_ebv(ra, dec):
    from astroquery.ipac.irsa.irsa_dust import IrsaDust

    def fn():
        t = IrsaDust.get_query_table(SkyCoord(ra * u.deg, dec * u.deg), section="ebv")
        return {"sf11_ebv": float(t["ext SandF ref"][0]), "sfd_ebv": float(t["ext SFD ref"][0])}

    return cache_json(f"dust_{ra:.5f}_{dec:.5f}", fn)


def main():
    ro = pd.read_csv(DATA / "rochester_parsed.csv", dtype={"rochester_id": str})
    bts = pd.read_csv(RAW / "bts_all.csv")
    bts["bts_id"] = bts["IAUID"].astype(str).str.replace(r"^(SN|AT)\s*", "", regex=True)
    bts_by_id = {r.bts_id: r for r in bts.itertuples()}

    tns = pd.read_csv(RAW / "tns_public_objects.csv", skiprows=1, low_memory=False)
    tns["name"] = tns["name"].astype(str)
    tns_by_id = {r.name: r for r in tns.itertuples()}

    # Add TNS spectroscopically classified SNe Ia that Rochester still lists as
    # unclassified or does not list (e.g. very recent classifications).
    ro_ids = set(ro["rochester_id"])
    ro_type = dict(zip(ro["rochester_id"], ro["type_raw"].fillna("")))
    extra = []
    tns["dd"] = pd.to_datetime(tns["discoverydate"], errors="coerce")
    for tr in tns.itertuples():
        ty = str(tr.type)
        if not ty.startswith("SN Ia") or "Computed" in ty:
            continue
        if pd.isna(tr.dd) or tr.dd < DATE_MIN or tr.dd > DATE_MAX:
            continue
        rid = tr.name
        if rid in ro_ids and is_ia(ro_type.get(rid, "")):
            continue
        if rid in ro_ids and ro_type.get(rid, "").startswith(("II", "Ib", "Ic", "IIn")):
            continue  # Rochester reclassified away from Ia
        base = ro[ro["rochester_id"] == rid]
        zt = pd.to_numeric(pd.Series([tr.redshift]), errors="coerce").iloc[0]
        extra.append({
            "rochester_id": rid,
            "type_raw": ty.replace("SN ", "").replace("-like", "").replace("Iax[02cx]", "Iax"),
            "aliases": str(tr.internal_names) if isinstance(tr.internal_names, str) else "",
            "disc_datestr": "",
            "disc_time": Time(tr.discoverydate, scale="utc"),
            "disc_dt": tr.dd,
            "ra_deg": float(tr.ra),
            "dec_deg": float(tr.declination),
            "z_sn": float(zt) if pd.notna(zt) else None,
            "z_host": None,
            "host": "",
            "source_page": "TNS public objects CSV (wis-tns.org)",
            "coord_from_tns": True,
        })
        if len(base):
            extra[-1]["aliases"] = (base.iloc[0]["aliases"] if isinstance(base.iloc[0]["aliases"], str) else "")
            extra[-1]["host"] = base.iloc[0]["host"] if isinstance(base.iloc[0]["host"], str) else ""
            if pd.notna(base.iloc[0]["z_host"]):
                extra[-1]["z_host"] = float(base.iloc[0]["z_host"])
    print("TNS Ia not classified Ia on Rochester:", len(extra), [e["rochester_id"] for e in extra])

    ro["disc_time"] = ro["disc_datestr"].apply(frac_date_to_time)
    ro["disc_dt"] = ro["disc_time"].apply(lambda t: pd.Timestamp(t.iso) if t is not None else pd.NaT)

    ro["coord_from_tns"] = False
    ia = ro[ro["type_raw"].apply(is_ia)].copy()
    if extra:
        ia = pd.concat([ia, pd.DataFrame(extra)], ignore_index=True)
    ia = ia[(ia["disc_dt"] >= DATE_MIN) & (ia["disc_dt"] <= DATE_MAX)].copy()
    print("spectroscopic Ia in date window (Rochester):", len(ia))

    records = []
    missing = []
    for r in ia.itertuples():
        z_host = r.z_host if pd.notna(r.z_host) else None
        z_sn = r.z_sn if pd.notna(r.z_sn) else None
        if z_sn is not None and z_sn <= 0:
            z_sn = None
        if z_host is not None and z_host <= 0:
            z_host = None
        b = bts_by_id.get(r.rochester_id)
        z_bts = None
        if b is not None:
            try:
                z_bts = float(b.redshift)
            except (TypeError, ValueError):
                z_bts = None
        z_note = ""
        # A host redshift below 0.001 (cz < 300 km/s) that disagrees with the SN
        # redshift is treated as unreliable (seen for e.g. SN 2021sgz, SN 2025iqz).
        if z_host is not None and z_host < 0.001 and z_sn is not None and abs(z_sn - z_host) > 0.001:
            z_note = f"Rochester zhost={z_host} ignored as unreliable; "
            z_host_use = None
        else:
            z_host_use = z_host
        if z_host_use is not None:
            z, z_src = z_host_use, "Rochester zhost"
        elif z_sn is not None:
            z, z_src = z_sn, "Rochester z (SN)"
        elif z_bts is not None:
            z, z_src = z_bts, "ZTF BTS redshift"
        elif rid_tns_z(r.rochester_id, tns_by_id) is not None:
            z, z_src = rid_tns_z(r.rochester_id, tns_by_id), "TNS public objects CSV redshift"
        else:
            info = ned_sn_info(r.rochester_id)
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

        # redshift-independent distance for very nearby (or unknown-z) hosts
        ridist = None
        if host_clean and (z is None or z < 0.005):
            hd = ned_host_distances(host_clean)
            if isinstance(hd, dict) and hd.get("distances"):
                ridist = choose_distance(hd["distances"])
            if z is None and isinstance(hd, dict) and hd.get("redshifts"):
                z, z_src = float(np.median(hd["redshifts"])), f"NED host redshift ({host_clean})"

        tns_row = tns_by_id.get(r.rochester_id)
        z_tns = None
        if tns_row is not None:
            try:
                z_tns = float(tns_row.redshift)
            except (TypeError, ValueError):
                z_tns = None
        if r.rochester_id in Z_OVERRIDES:
            z, z_src = Z_OVERRIDES[r.rochester_id]

        keep = False
        # 0.0155 tolerance: host redshifts listed as 0.0150x are z = 0.015 at the quoted precision
        if z is not None and z <= Z_MAX + 0.00005:
            keep = True
        if ridist is not None and ridist["dist_mpc"] <= 65.0:
            keep = True
        if not keep:
            if z is None:
                missing.append({"rochester_id": r.rochester_id, "disc_datestr": r.disc_datestr,
                                "type_raw": r.type_raw, "host": host, "ra_deg": r.ra_deg,
                                "dec_deg": r.dec_deg, "note": "no redshift in Rochester, BTS, or NED"})
            continue

        conflict = ""
        zs_cmp = [v for v in (z_sn, z_host, z_bts, z_tns) if v is not None and v > 0]
        if len(zs_cmp) >= 2 and (max(zs_cmp) - min(zs_cmp)) > 0.003:
            conflict = "redshift disagreement: " + ", ".join(
                f"{lab}={v}" for lab, v in (("Rochester_SN", z_sn), ("Rochester_host", z_host),
                                          ("BTS", z_bts), ("TNS", z_tns)) if v is not None)
        records.append({
            "z_tns": z_tns,
            "z_conflict": conflict,
            "tns_prefix": str(tns_row.name_prefix) if tns_row is not None else "",
            "tns_type": str(tns_row.type) if tns_row is not None else "",
            "coord_from_tns": bool(getattr(r, "coord_from_tns", False)),
            "rochester_id": r.rochester_id,
            "type_raw": r.type_raw,
            "aliases": r.aliases if isinstance(r.aliases, str) else "",
            "disc_datestr": r.disc_datestr,
            "disc_time": r.disc_time,
            "ra_deg": r.ra_deg,
            "dec_deg": r.dec_deg,
            "z": z, "z_source": z_note + z_src, "z_sn": z_sn, "z_host": z_host, "z_bts": z_bts,
            "host": host,
            "ridist": ridist,
            "rochester_page": r.source_page,
            "bts": b,
        })

    print("kept nearby:", len(records), "missing z:", len(missing))
    pd.DataFrame(missing).to_csv(RESULTS / "missing_redshift_ia.csv", index=False)

    # Build output rows
    out = []
    for rec in records:
        rid = rec["rochester_id"]
        b = rec["bts"]
        names = [a.strip() for a in re.split(r"[;,]", rec["aliases"]) if a.strip()]
        if b is not None:
            names.append(str(b.ZTFID))
        names = sorted(set(n.strip() for n in names if n.strip()))
        ra, dec = rec["ra_deg"], rec["dec_deg"]
        coord_src = "TNS public objects CSV" if rec["coord_from_tns"] else "Rochester (wikisky link; RA converted from decimal hours)"
        if (pd.isna(ra) or pd.isna(dec)):
            info = ned_sn_info(rid)
            if "ra" in info:
                ra, dec = info["ra"], info["dec"]
                coord_src = "NED"
        # BTS coordinate cross-check
        sep_bts = None
        if b is not None and pd.notna(ra):
            try:
                c1 = SkyCoord(ra * u.deg, dec * u.deg)
                c2 = SkyCoord(str(b.RA), str(b.Dec), unit=(u.hourangle, u.deg))
                sep_bts = float(c1.separation(c2).arcsec)
            except Exception:  # noqa: BLE001
                sep_bts = None

        z = rec["z"]
        if rec["ridist"] is not None:
            dist = rec["ridist"]["dist_mpc"]
            mu = rec["ridist"]["mod"] if rec["ridist"]["mod"] is not None else 5 * math.log10(dist) + 25
            dist_src = f"{rec['ridist']['method']}; refs {rec['ridist']['refs']}"
            dist_kind = "redshift-independent"
        elif z is not None and z > 0:
            dist = float(COSMO.luminosity_distance(z).to(u.Mpc).value)
            mu = 5 * math.log10(dist) + 25
            dist_src = f"luminosity distance from z={z:.6f} ({rec['z_source']}), FlatLCDM H0=70 Om0=0.3"
            dist_kind = "redshift"
        else:
            dist, mu, dist_src, dist_kind = np.nan, np.nan, "no usable redshift or distance", ""

        d = dust_ebv(float(ra), float(dec)) if pd.notna(ra) else {}
        ebv = d.get("sf11_ebv", np.nan)
        av = 3.1 * ebv if ebv == ebv else np.nan

        t = rec["disc_time"]
        disc_mjd = float(t.mjd)
        tfl = disc_mjd - 5.0
        sn_type = rec["type_raw"] if rec["type_raw"].startswith("SN") else "SN " + rec["type_raw"]
        prov = [f"Rochester {rec['rochester_page']} entry {rid}"]
        if b is not None:
            prov.append(f"ZTF BTS explorer CSV ({b.ZTFID})")
        if rec["tns_type"]:
            prov.append(f"TNS public objects CSV ({rec['tns_prefix']} {rid}, type {rec['tns_type']})")
        out.append({
            "iau_name": f"SN {rid}",
            "other_names": ";".join(names),
            "sn_type": sn_type,
            "ra_deg": round(float(ra), 6) if pd.notna(ra) else np.nan,
            "dec_deg": round(float(dec), 6) if pd.notna(dec) else np.nan,
            "coord_source": coord_src,
            "bts_coord_sep_arcsec": round(sep_bts, 2) if sep_bts is not None else np.nan,
            "host": rec["host"],
            "z": z,
            "z_source": rec["z_source"],
            "z_sn_rochester": rec["z_sn"],
            "z_host_rochester": rec["z_host"],
            "z_bts": rec["z_bts"],
            "z_tns": rec["z_tns"],
            "z_conflict": rec["z_conflict"],
            "tns_type": rec["tns_type"],
            "dist_mpc": round(dist, 3) if dist == dist else np.nan,
            "dist_kind": dist_kind,
            "dist_source": dist_src,
            "dist_mod": round(mu, 4) if mu == mu else np.nan,
            "ebv_mw": ebv,
            "av_mw": round(av, 4) if av == av else np.nan,
            "ebv_source": "IRSA dust, Schlafly & Finkbeiner 2011 ref pixel; A_V = 3.1 E(B-V)",
            "disc_date_utc": t.iso[:19],
            "disc_mjd": round(disc_mjd, 4),
            "last_nondet_mjd": np.nan,
            "est_t_fl_mjd": round(tfl, 4),
            "est_t_fl_method": "rough: disc_mjd - 5 d (no last non-detection compiled yet)",
            "m_v_at_M13": round(-13 + mu + av, 3) if mu == mu else np.nan,
            "priority_d_le_60mpc": bool(dist == dist and dist <= 60.0),
            "distance_uncertain": bool(
                (rec["z_conflict"] and rec["z"] is not None and rec["z"] < 0.015
                 and any((v is not None and v > 0.02) for v in (rec["z_sn"], rec["z_tns"])))
                or (rec["z"] is not None and rec["z"] < 0.005 and dist_kind == "redshift")
            ),
            "in_bts": b is not None,
            "provenance": " | ".join(prov),
        })

    df = pd.DataFrame(out)

    # Deduplicate: same IAU name, or sky position within 10 arcsec
    df = df.drop_duplicates(subset="iau_name").reset_index(drop=True)
    coords = SkyCoord(df.ra_deg.values * u.deg, df.dec_deg.values * u.deg)
    i1, i2, sep, _ = coords.search_around_sky(coords, 10 * u.arcsec)
    dups = [(int(a), int(b), float(s.arcsec)) for a, b, s in zip(i1, i2, sep) if a < b]
    df["pos_dup_note"] = ""
    for a, b, s in dups:
        df.loc[a, "pos_dup_note"] += f"within {s:.1f} arcsec of {df.loc[b, 'iau_name']}; "
        df.loc[b, "pos_dup_note"] += f"within {s:.1f} arcsec of {df.loc[a, 'iau_name']}; "
    print("position pairs within 10 arcsec:", dups)

    df = df.sort_values("disc_mjd").reset_index(drop=True)
    df.to_csv(DATA / "snia_catalog_2020_2026.csv", index=False)
    print("wrote", DATA / "snia_catalog_2020_2026.csv", len(df))
    df["year"] = pd.to_datetime(df.disc_date_utc).dt.year
    print(df.groupby("year").size())
    print("d<=60:", int(df.priority_d_le_60mpc.sum()), " in BTS:", int(df.in_bts.sum()))


if __name__ == "__main__":
    main()
