#!/usr/bin/env python3
"""Build the 6-year nearby spectroscopically confirmed Type Ia catalog for the ground search.

Inputs (read only) from the shared TESS project /workspace/early-snia-tess/data/:
  rochester_parsed.csv            Rochester Astronomy yearly SN lists 2020-2026 (parsed)
  raw/tns_public_objects.csv      TNS public objects table (snapshot 2026-12-26 00:00 UTC)
  raw/bts_all.csv                 ZTF Bright Transient Survey explorer table
  snia_catalog_2020_2026.csv      shared nearby (z <= 0.015) catalog with NED distances and IRSA dust

Selection:
  * Discovery date from 2020-12-01 to 2026-12-26.
  * Spectroscopic Type Ia (Ia, Ia-91T, Ia-91bg, Ia-pec, Iax/02cx, Ia-CSM, Ia-SC, ...).
    TNS type is used when TNS gives a type. Otherwise the Rochester type is used.
    If TNS gives a non-Ia type, the object is excluded, even if Rochester says Ia.
    "Computed" (photometric) types and "?" types are excluded.
  * Redshift priority (fixed to prevent foreground host-galaxy interlopers):
      1. TNS spectroscopic SN redshift (redshift)
      2. Rochester SN redshift (z_sn)
      3. ZTF BTS redshift (bts_z)
      4. Rochester host redshift (z_host)
    Any discrepancy |z_tns - z_host| > 0.005 is explicitly flagged in z_discrepancy_flag.
    Shared TESS catalog NED-D distances are reused ONLY when consistent with TNS z
    (|z_shared - z_tns| <= 0.005 or no TNS z).
  * Distance tiers by luminosity distance (flat LCDM, H0 = 70, Om0 = 0.3):
      ztf_tier   : d <= 80 Mpc
      decam_tier : d <= 300 Mpc
      hsc_tier   : d <= 600 Mpc
    Objects kept if d <= 600 Mpc, or if z <= 0.13 when no distance is available.

Outputs:
  data/snia_catalog_2020_2026.csv
  data/catalog_excluded_conflicts.csv
  data/catalog_missing_redshift.csv
  data/catalog_redshift_discrepancies.csv
"""
import re
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
SHARED = Path("/workspace/early-snia-tess/data")
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
DATE_MIN = pd.Timestamp("2020-12-01")
DATE_MAX = pd.Timestamp("2026-12-26 23:59:59")
D_ZTF, D_DECAM, D_HSC = 80.0, 300.0, 600.0
Z_HSC = 0.13

# Documented redshift revision from a TNS classification report (shared catalog).
Z_OVERRIDES = {"2024xqt": (0.0255, "TNS classification report (host emission z=0.0255), revises Rochester z=0.0015")}

IA_RE = re.compile(r"^(SN )?Ia")


def is_ia(t):
    t = str(t).strip()
    if t in ("", "nan", "-", "None"):
        return False
    return bool(IA_RE.match(t)) and not re.search(r"Computed|\?|was Ia", t, re.I)


def has_type(t):
    return str(t).strip() not in ("", "nan", "-", "None", "unknown")


def subtype(t):
    t = str(t).replace("SN ", "").replace("-like", "").replace("[02cx-like]", "-02cx")
    t = t.replace("Ia-02cx", "Iax")
    return t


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


def main():
    roch = pd.read_csv(SHARED / "rochester_parsed.csv", low_memory=False)
    roch["key"] = roch.rochester_id.astype(str)
    roch["r_disc"] = roch.disc_datestr.map(frac_to_time)

    tns = pd.read_csv(SHARED / "raw/tns_public_objects.csv", skiprows=1, low_memory=False)
    tns["key"] = tns.name.astype(str)
    tns["t_disc"] = pd.to_datetime(tns.discoverydate, errors="coerce")

    bts = pd.read_csv(SHARED / "raw/bts_all.csv", skiprows=1)
    bts["key"] = bts.IAUID.astype(str).str.replace(r"^(AT|SN)\s*", "", regex=True)
    bts = bts[bts.key.str.match(r"^20\d\d")].drop_duplicates("key")

    shared = pd.read_csv(SHARED / "snia_catalog_2020_2026.csv")
    shared["key"] = shared.iau_name.astype(str).str.replace(r"^(AT|SN)\s*", "", regex=True)

    df = roch.merge(tns, on="key", how="outer", suffixes=("", "_tns"))
    df = df.merge(bts[["key", "ZTFID", "type", "redshift", "discdate", "RA", "Dec", "A_V"]].rename(
        columns={"type": "bts_type", "redshift": "bts_z", "discdate": "bts_disc", "A_V": "bts_av"}),
        on="key", how="left")

    # Discovery date: Rochester fractional date, else TNS, else BTS.
    tns_disc = df["t_disc"]
    bts_disc = pd.to_datetime(df["bts_disc"].astype(str).str[:19], errors="coerce")
    df["disc_dt"] = df["r_disc"].fillna(tns_disc).fillna(bts_disc)
    df["disc_date_source"] = np.where(df["r_disc"].notna(), "Rochester",
                              np.where(tns_disc.notna(), "TNS", "BTS"))
    df = df[(df.disc_dt >= DATE_MIN) & (df.disc_dt <= DATE_MAX)].copy()

    # Classification.
    tns_typed = df["type"].map(has_type)
    tns_ia = df["type"].map(is_ia)
    roch_ia = df["type_raw"].map(is_ia)
    bts_ia = df["bts_type"].map(is_ia)
    df["is_ia"] = np.where(tns_typed, tns_ia, roch_ia | bts_ia)
    conflict = (roch_ia & tns_typed & ~tns_ia) | (~roch_ia & df["type_raw"].map(has_type) & tns_ia
                                                 & ~df["type_raw"].astype(str).str.startswith("unknown"))
    df["class_conflict"] = conflict
    excl = df[conflict & ~df.is_ia].copy()
    excl[["key", "type_raw", "type", "bts_type", "disc_dt"]].to_csv(DATA / "catalog_excluded_conflicts.csv", index=False)
    ia = df[df.is_ia].copy()

    ia["sn_type"] = [subtype(a) if is_ia(a) else (subtype(b) if is_ia(b) else subtype(c))
                     for a, b, c in zip(ia["type"], ia["type_raw"], ia["bts_type"])]
    ia["type_source"] = np.where(ia["type"].map(is_ia), "TNS",
                          np.where(ia["type_raw"].map(is_ia), "Rochester", "ZTF BTS"))

    # Coordinates: TNS (decimal degrees), else Rochester.
    ia["ra_deg"] = pd.to_numeric(ia["ra"], errors="coerce").fillna(ia["ra_deg"])
    ia["dec_deg"] = pd.to_numeric(ia["declination"], errors="coerce").fillna(ia["dec_deg"])
    ia["coord_source"] = np.where(pd.to_numeric(ia["ra"], errors="coerce").notna(), "TNS", "Rochester")

    # Redshift: TNS spectroscopic SN redshift ALWAYS takes priority over Rochester z_host.
    z_tns = ia["redshift"].map(to_float)
    z_roch_sn = ia["z_sn"].map(to_float)
    z_bts = ia["bts_z"].map(to_float)
    z_roch_host = ia["z_host"].map(to_float)

    ia["z_tns"] = z_tns
    ia["z_rochester_host"] = z_roch_host
    ia["z_discrepancy_flag"] = (
        z_tns.notna() & (z_tns > 0) & z_roch_host.notna() & (z_roch_host > 0)
        & ((z_tns - z_roch_host).abs() > 0.005)
    )

    z = pd.Series(np.nan, index=ia.index)
    zsrc = pd.Series("", index=ia.index, dtype=object)
    for vals, lab in [
        (z_tns, "TNS spectroscopic z_SN"),
        (z_roch_sn, "Rochester z_sn"),
        (z_bts, "ZTF BTS redshift"),
        (z_roch_host, "Rochester z_host"),
    ]:
        take = z.isna() & vals.notna() & (vals > 0)
        z[take] = vals[take]
        zsrc[take] = lab
    ia["z"] = z
    ia["z_source"] = zsrc

    for k, (zv, note) in Z_OVERRIDES.items():
        m = ia.key == k
        ia.loc[m, "z"] = zv
        ia.loc[m, "z_source"] = note

    disc_df = ia[ia["z_discrepancy_flag"]][["key", "z_tns", "z_rochester_host", "z", "z_source", "host"]].copy()
    disc_df["abs_dz"] = (disc_df["z_tns"] - disc_df["z_rochester_host"]).abs()
    disc_df.sort_values("abs_dz", ascending=False).to_csv(DATA / "catalog_redshift_discrepancies.csv", index=False)

    # Distance.
    ia["dist_mpc"] = np.where(ia.z.notna(), COSMO.luminosity_distance(ia.z.fillna(0).clip(lower=1e-6)).value, np.nan)
    ia.loc[ia.z.isna(), "dist_mpc"] = np.nan
    ia["dist_kind"] = np.where(ia.z.notna(), "redshift (luminosity distance)", "")
    ia["dist_source"] = np.where(ia.z.notna(), "FlatLCDM H0=70 Om0=0.3 from z", "")

    # Reuse shared TESS catalog distances ONLY when consistent with TNS spectroscopic z.
    sh = shared.set_index("key")
    in_sh = ia.key.isin(sh.index)
    ia["in_shared_tess_catalog"] = in_sh
    sh_z = ia.loc[in_sh, "key"].map(sh["z"])
    tns_z_sh = ia.loc[in_sh, "z_tns"]
    sh_ok = ~(tns_z_sh.notna() & (tns_z_sh > 0) & sh_z.notna() & ((tns_z_sh - sh_z).abs() > 0.005))
    reuse_idx = ia.loc[in_sh].index[sh_ok.values]
    rejected_sh = ia.loc[in_sh].index[~sh_ok.values]
    if len(rejected_sh):
        print("Rejected shared TESS z/dist due to TNS z discrepancy (>0.005):", list(ia.loc[rejected_sh, "key"]))
    for col_src, col_dst in [("dist_mpc", "dist_mpc"), ("dist_mod", "dist_mod_shared"), ("dist_kind", "dist_kind"),
                             ("dist_source", "dist_source"), ("z", "z"), ("z_source", "z_source")]:
        vals = ia.loc[reuse_idx, "key"].map(sh[col_src])
        ia.loc[reuse_idx, col_dst] = vals.values
    ia["dist_mod"] = 5 * np.log10(ia.dist_mpc * 1e6) - 5
    if "dist_mod_shared" in ia:
        ia.loc[reuse_idx, "dist_mod"] = ia.loc[reuse_idx, "dist_mod_shared"]

    missing = ia[ia.dist_mpc.isna()]
    missing[["key", "sn_type", "disc_dt", "ra_deg", "dec_deg", "host"]].to_csv(DATA / "catalog_missing_redshift.csv", index=False)

    keep = (ia.dist_mpc <= D_HSC) | (ia.dist_mpc.isna() & (ia.z <= Z_HSC))
    cat = ia[keep].copy()

    # Milky Way extinction. Shared catalog: IRSA SF11. Others: SFD98 (LAMBDA HEALPix nside 512) x 0.86.
    dust = fits_dust()
    g = SkyCoord(cat.ra_deg.values * u.deg, cat.dec_deg.values * u.deg).galactic
    pix = hp.ang2pix(512, g.l.deg, g.b.deg, lonlat=True, nest=True)
    cat["ebv_sfd"] = dust[pix].astype(float)
    cat["ebv_mw"] = 0.86 * cat["ebv_sfd"]
    cat["ebv_source"] = "SFD98 LAMBDA HEALPix nside=512 x 0.86 (Schlafly & Finkbeiner 2011)"
    m = cat.key.isin(sh.index)
    cat.loc[m, "ebv_mw"] = cat.loc[m, "key"].map(sh["ebv_mw"]).values
    cat.loc[m, "ebv_source"] = "shared TESS catalog: IRSA dust, Schlafly & Finkbeiner 2011"
    cat["av_mw"] = 3.1 * cat["ebv_mw"]

    # Discovery MJD and first-light estimate.
    cat["disc_mjd"] = Time(pd.DatetimeIndex(cat.disc_dt).to_pydatetime()).mjd
    cat["est_t_fl_mjd"] = cat["disc_mjd"] - 5.0
    cat["est_t_fl_method"] = "proxy: disc_mjd - 5 d (no last non-detection compiled in Phase 1)"
    ms = cat.key.isin(sh.index)
    cat.loc[ms, "est_t_fl_mjd"] = cat.loc[ms, "key"].map(sh["est_t_fl_method"]).values if False else cat.loc[ms, "key"].map(sh["est_t_fl_mjd"]).values
    cat.loc[ms, "est_t_fl_method"] = cat.loc[ms, "key"].map(sh["est_t_fl_method"]).values

    cat["m_v_at_M13"] = -13.0 + cat.dist_mod + cat.av_mw
    cat["ztf_tier"] = cat.dist_mpc <= D_ZTF
    cat["decam_tier"] = cat.dist_mpc <= D_DECAM
    cat["hsc_tier"] = cat.dist_mpc <= D_HSC

    # Names.
    def iau(row):
        p = row.get("name_prefix")
        if isinstance(p, str) and p in ("SN", "AT"):
            return f"{p} {row.key}"
        return f"SN {row.key}"
    cat["iau_name"] = cat.apply(iau, axis=1)
    cat["ztf_name"] = cat["ZTFID"]
    cat["other_names"] = [";".join(sorted({x for x in (str(a) if pd.notna(a) else "").replace(",", ";").split(";") if x.strip()}
                                          | ({str(z)} if pd.notna(z) else set())))
                          for a, z in zip(cat["aliases"], cat["internal_names"])]
    cat["disc_date_utc"] = cat.disc_dt.dt.strftime("%Y-%m-%d %H:%M:%S")
    cat["source_catalog"] = [("Rochester" if pd.notna(a) else "") + ("+TNS" if pd.notna(b) else "")
                             + ("+BTS" if pd.notna(c) else "") + ("+shared_tess" if s else "")
                             for a, b, c, s in zip(cat.rochester_id, cat.objid, cat.ZTFID, cat.in_shared_tess_catalog)]
    cat["source_catalog"] = cat["source_catalog"].str.strip("+")
    cat["gal_b_deg"] = g.b.deg

    out_cols = ["iau_name", "key", "ztf_name", "other_names", "sn_type", "type_source", "tns_type", "rochester_type",
                "bts_type", "class_conflict", "ra_deg", "dec_deg", "coord_source", "gal_b_deg", "host",
                "z", "z_source", "z_tns", "z_rochester_host", "z_discrepancy_flag",
                "dist_mpc", "dist_kind", "dist_source", "dist_mod",
                "ebv_mw", "av_mw", "ebv_sfd", "ebv_source",
                "disc_date_utc", "disc_date_source", "disc_mjd", "est_t_fl_mjd", "est_t_fl_method",
                "m_v_at_M13", "ztf_tier", "decam_tier", "hsc_tier", "in_shared_tess_catalog", "source_catalog"]
    cat = cat.rename(columns={"type": "tns_type", "type_raw": "rochester_type"})
    cat = cat.sort_values(["dist_mpc", "disc_mjd"]).reset_index(drop=True)
    cat[out_cols].rename(columns={"key": "sn_id"}).to_csv(DATA / "snia_catalog_2020_2026.csv", index=False)

    print("Ia in date window:", len(ia))
    print("Ia without distance:", len(missing))
    print("Redshift discrepancies (|z_tns - z_host| > 0.005):", len(disc_df))
    print("catalog rows (d <= 600 Mpc):", len(cat))
    print("ztf_tier:", int(cat.ztf_tier.sum()), "decam_tier:", int(cat.decam_tier.sum()), "hsc_tier:", int(cat.hsc_tier.sum()))
    print("shared catalog rows reused:", int(cat.in_shared_tess_catalog.sum()), "of", len(shared))
    print("excluded class conflicts:", len(excl))
    # Verify the 3 interlopers
    for k in ["2021euj", "2022weq", "2024aaut"]:
        r = ia[ia.key == k]
        if len(r):
            r = r.iloc[0]
            print(f"Verify {k}: z={r.z} ({r.z_source}), z_tns={r.z_tns}, z_host={r.z_rochester_host}, dist_mpc={r.dist_mpc:.1f}, ztf_tier={r.dist_mpc <= D_ZTF}")


def fits_dust():
    from astropy.io import fits
    h = fits.open(DATA / "dust/lambda_sfd_ebv.fits")
    return np.asarray(h[1].data.field(0)).ravel()


if __name__ == "__main__":
    main()
