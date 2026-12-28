#!/usr/bin/env python3
"""Build the nearby spectroscopically confirmed Type Ia catalog for the Rubin check.

Window: discovery 2024-10-01 to 2026-12-28. Cut: z <= 0.10.
Sources: local copies of the TNS public objects CSV (downloaded 2026-12-26),
the Rochester supernova list (parsed, 2026-12-26), and the ZTF BTS table.
The logic follows /workspace/early-snia-ground/scripts/build_catalog.py.
The ground data/ folder was not present at run time, so this script rebuilds the subset.

Milky Way extinction: IRSA dust service, Schlafly & Finkbeiner (2011) ref pixel E(B-V), A_V = 3.1 E(B-V).
Output: catalog/rubin_snia_catalog_2024_2026.csv
"""
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.cosmology import FlatLambdaCDM
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "catalog"
SHARED = Path("/workspace/early-snia-tess/data")
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
DATE_MIN = pd.Timestamp("2024-10-01")
DATE_MAX = pd.Timestamp("2026-12-28 23:59:59")
Z_MAX = 0.10
IA_RE = re.compile(r"^(SN )?Ia")
Z_OVERRIDES = {"2024xqt": (0.0255, "TNS classification report (host emission z=0.0255), revises Rochester z=0.0015")}


def is_ia(t):
    t = str(t).strip()
    if t in ("", "nan", "-", "None"):
        return False
    return bool(IA_RE.match(t)) and not re.search(r"Computed|\?|was Ia", t, re.I)


def has_type(t):
    return str(t).strip() not in ("", "nan", "-", "None", "unknown")


def frac_to_time(s):
    m = re.match(r"(\d{4})/(\d{2})/(\d{2})(?:\.(\d+))?", str(s))
    if not m:
        return pd.NaT
    base = pd.Timestamp(f"{m.group(1)}-{m.group(2)}-{m.group(3)}")
    frac = float("0." + m.group(4)) if m.group(4) else 0.0
    return base + pd.Timedelta(days=frac)


def to_float(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def irsa_ebv(ra, dec, tries=3):
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={ra:.6f}+{dec:.6f}"
    for i in range(tries):
        try:
            txt = requests.get(url, timeout=60).text
            m = re.search(r"<refPixelValueSandF>\s*([\d.]+)", txt)
            if m:
                return float(m.group(1))
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2)
    return np.nan


def main():
    roch = pd.read_csv(SHARED / "rochester_parsed.csv", low_memory=False)
    roch["key"] = roch.rochester_id.astype(str)
    roch = roch.drop_duplicates("key", keep="last")
    roch["r_disc"] = roch.disc_datestr.map(frac_to_time)

    tns = pd.read_csv(SHARED / "raw/tns_public_objects.csv", skiprows=1, low_memory=False)
    tns["key"] = tns.name.astype(str)
    tns["t_disc"] = pd.to_datetime(tns.discoverydate, errors="coerce")
    tns = tns.drop_duplicates("key", keep="first")

    bts = pd.read_csv(SHARED / "raw/bts_all.csv", skiprows=1)
    bts["key"] = bts.IAUID.astype(str).str.replace(r"^(AT|SN)\s*", "", regex=True)
    bts = bts[bts.key.str.match(r"^20\d\d")].drop_duplicates("key")

    df = roch.merge(tns, on="key", how="outer", suffixes=("", "_tns"))
    df = df.merge(bts[["key", "ZTFID", "type", "redshift", "discdate"]].rename(
        columns={"type": "bts_type", "redshift": "bts_z", "discdate": "bts_disc"}), on="key", how="left")

    tns_disc = df["t_disc"]
    bts_disc = pd.to_datetime(df["bts_disc"].astype(str).str[:19], errors="coerce")
    df["disc_dt"] = df["r_disc"].fillna(tns_disc).fillna(bts_disc)
    df["disc_date_source"] = np.where(df["r_disc"].notna(), "Rochester", np.where(tns_disc.notna(), "TNS", "BTS"))
    df = df[(df.disc_dt >= DATE_MIN) & (df.disc_dt <= DATE_MAX)].copy()
    print("all transients in window:", len(df))

    tns_typed = df["type"].map(has_type)
    tns_ia = df["type"].map(is_ia)
    roch_ia = df["type_raw"].map(is_ia)
    bts_ia = df["bts_type"].map(is_ia)
    df["is_ia"] = np.where(tns_typed, tns_ia, roch_ia | bts_ia)
    ia = df[df.is_ia].copy()
    print("Ia in window:", len(ia))

    ia["sn_type"] = [str(a).replace("SN ", "") if is_ia(a) else (str(b) if is_ia(b) else str(c))
                     for a, b, c in zip(ia["type"], ia["type_raw"], ia["bts_type"])]
    ia["type_source"] = np.where(ia["type"].map(is_ia), "TNS", np.where(ia["type_raw"].map(is_ia), "Rochester", "ZTF BTS"))
    ia["ra_deg"] = pd.to_numeric(ia["ra"], errors="coerce").fillna(pd.to_numeric(ia["ra_deg"], errors="coerce"))
    ia["dec_deg"] = pd.to_numeric(ia["declination"], errors="coerce").fillna(pd.to_numeric(ia["dec_deg"], errors="coerce"))

    z = pd.Series(np.nan, index=ia.index)
    zsrc = pd.Series("", index=ia.index, dtype=object)
    for vals, lab in [(ia["redshift"].map(to_float), "TNS spectroscopic z_SN"),
                      (ia["z_sn"].map(to_float), "Rochester z_sn"),
                      (ia["bts_z"].map(to_float), "ZTF BTS redshift"),
                      (ia["z_host"].map(to_float), "Rochester z_host")]:
        take = z.isna() & vals.notna() & (vals > 0)
        z[take] = vals[take]
        zsrc[take] = lab
    ia["z"] = z
    ia["z_source"] = zsrc
    for k, (zv, note) in Z_OVERRIDES.items():
        m = ia.key == k
        ia.loc[m, "z"] = zv
        ia.loc[m, "z_source"] = note

    ia_noz = ia[ia.z.isna()]
    ia_noz[["key", "sn_type", "disc_dt", "ra_deg", "dec_deg"]].to_csv(OUT / "rubin_catalog_missing_redshift.csv", index=False)
    print("Ia without redshift:", len(ia_noz))
    cat = ia[ia.z <= Z_MAX].copy()
    cat = cat[cat.ra_deg.notna() & cat.dec_deg.notna()]
    cat["dist_mpc"] = COSMO.luminosity_distance(cat.z.values).value
    cat["dist_mod"] = 5 * np.log10(cat.dist_mpc * 1e6) - 5
    cat["disc_mjd"] = Time(pd.to_datetime(cat.disc_dt).dt.to_pydatetime()).mjd
    cat["est_t_fl_mjd"] = cat.disc_mjd - 5.0
    cat["est_t_fl_method"] = "proxy: disc_mjd - 5 d"
    cat["iau_name"] = np.where(cat.get("name_prefix", pd.Series("SN", index=cat.index)).astype(str).eq("AT"), "AT ", "SN ") + cat.key

    rub = (cat.source_group.astype(str).str.contains("Rubin", case=False)
           | cat.reporting_group.astype(str).str.contains("Rubin", case=False)
           | cat.internal_names.astype(str).str.contains("LSST", case=False))
    cat["tns_rubin_link"] = rub
    cat["tns_internal_names"] = cat.internal_names
    cat["tns_source_group"] = cat.source_group
    cat["tns_reporting_group"] = cat.reporting_group

    cache = OUT / "irsa_dust_cache.csv"
    done = pd.read_csv(cache) if cache.exists() else pd.DataFrame(columns=["key", "ebv_mw"])
    todo = cat[~cat.key.isin(done.key)]
    print("IRSA dust queries:", len(todo))
    with ThreadPoolExecutor(6) as ex:
        vals = list(ex.map(lambda r: irsa_ebv(r.ra_deg, r.dec_deg), todo.itertuples()))
    new = pd.DataFrame({"key": todo.key.values, "ebv_mw": vals})
    done = pd.concat([done, new], ignore_index=True)
    done.to_csv(cache, index=False)
    cat["ebv_mw"] = cat.key.map(done.drop_duplicates("key").set_index("key").ebv_mw)
    cat["av_mw"] = 3.1 * cat.ebv_mw
    cat["m_v_at_M13"] = -13.0 + cat.dist_mod + cat.av_mw

    cols = ["iau_name", "key", "sn_type", "type_source", "ra_deg", "dec_deg", "z", "z_source", "dist_mpc", "dist_mod",
            "ebv_mw", "av_mw", "disc_dt", "disc_date_source", "disc_mjd", "est_t_fl_mjd", "est_t_fl_method",
            "m_v_at_M13", "tns_rubin_link", "tns_source_group", "tns_reporting_group", "tns_internal_names"]
    cat = cat[cols].rename(columns={"key": "sn_id", "disc_dt": "disc_date_utc"}).sort_values("disc_mjd")
    cat.to_csv(OUT / "rubin_snia_catalog_2024_2026.csv", index=False)
    print("catalog rows (z <= 0.10):", len(cat), " missing ebv:", int(cat.ebv_mw.isna().sum()))
    print("dec < +10:", int((cat.dec_deg < 10).sum()), " TNS Rubin link:", int(cat.tns_rubin_link.sum()))
    print(cat.sn_type.value_counts().to_string())


if __name__ == "__main__":
    main()
