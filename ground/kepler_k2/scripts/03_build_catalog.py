#!/usr/bin/env python3
"""Build the 2009-2018 spectroscopically confirmed Type Ia catalog for the Kepler/K2 cross-match.

Sources (public):
  * Open Supernova Catalog, astrocats GitHub repos sne-2005-2009, sne-2010-2014, sne-2015-2019
    (raw/osc_meta_2005_2019.csv from scripts/01_extract_osc.py)
  * Rochester Astronomy yearly SN lists 2009-2018 (raw/rochester_parsed_2009_2018_all.csv)
  * TNS public objects table (/workspace/early-snia-tess/data/raw/tns_public_objects.csv)
  * Existing project catalog data/snia_catalog_2012_2026.csv (for 2012-12 onward; reused values)

Rules:
  * Discovery window 2009-03-01 to 2018-11-30 (discovery date; OSC max date if no discovery date).
  * Confirmed Ia: a spectroscopic Ia type (Ia, Ia-91T, Ia-91bg, Ia-pec, Ia-CSM, Ia-02cx/Iax, ...).
    Types with '?', 'Candidate', 'Computed' are not confirmed.
    Type priority: TNS, then Rochester, then OSC. If the priority source gives a non-Ia type, exclude.
  * Keep z <= 0.10 and objects with no redshift (flagged).
Outputs:
  snia_catalog_2009_2018.csv
  catalog_2009_2018_excluded_conflicts.csv
"""
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Angle
from astropy.cosmology import FlatLambdaCDM
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
GROUND = ROOT.parent
SHARED = Path("/workspace/early-snia-tess/data")
COSMO = FlatLambdaCDM(H0=70.0, Om0=0.3)
DMIN = pd.Timestamp("2009-03-01")
DMAX = pd.Timestamp("2018-11-30 23:59:59")
ZMAX = 0.10


def norm_name(s):
    s = str(s).strip()
    s = re.sub(r"<a id=\"(.*?)\">", "", s)
    s = s.replace("</a>", "").replace("<_a>", "")
    s = re.sub(r"^(SN|AT)\s*", "", s, flags=re.I)
    return s.replace(" ", "")


def frac_to_time(s):
    m = re.match(r"(\d{4})/(\d{2})/(\d{2})(?:\.(\d+))?", str(s))
    if not m:
        return pd.NaT
    try:
        base = pd.Timestamp(f"{m.group(1)}-{m.group(2)}-{m.group(3)}")
    except Exception:  # noqa: BLE001
        return pd.NaT
    frac = float("0." + m.group(4)) if m.group(4) else 0.0
    return base + pd.Timedelta(days=frac)


def osc_date(s):
    s = str(s).strip()
    m = re.match(r"^(\d{4})/(\d{1,2})(?:/(\d{1,2}))?", s)
    if not m:
        return pd.NaT
    y, mo, dd = int(m.group(1)), int(m.group(2)), int(m.group(3) or 1)
    try:
        return pd.Timestamp(y, mo, dd)
    except Exception:  # noqa: BLE001
        return pd.NaT


def sex_to_deg(s, is_ra):
    s = str(s).strip()
    if not s:
        return np.nan
    try:
        if ":" in s or " " in s:
            return Angle(s, unit=u.hourangle if is_ra else u.deg).deg
        v = float(s)
        return v * 15.0 if is_ra else v
    except Exception:  # noqa: BLE001
        return np.nan


IA_TOKEN = re.compile(r"^(SN\s*)?(Ia|Iax)", re.I)


def token_is_ia(t):
    t = str(t).strip()
    if not t or "?" in t:
        return False
    if re.search(r"candidate|computed|removed|\.Ia", t, re.I):
        return False
    if re.match(r"^\.?Ia/c", t, re.I):
        return False
    return bool(IA_TOKEN.match(t))


def token_is_typed(t):
    t = str(t).strip()
    return t not in ("", "nan", "None", "-", "unknown", "Unknown", "Candidate") and not t.lower().startswith("unknown")


def clean_roch_type(t):
    t = str(t)
    t = re.sub(r"\(.*$", "", t).strip(" ,")
    return t


# ---------------- OSC ----------------
osc = pd.read_csv(ROOT / "raw" / "osc_meta_2005_2019.csv", dtype=str).fillna("")
osc_rows = []
for r in osc.itertuples(index=False):
    types = [t for t in r.claimedtypes.split(";") if t]
    ia_types = [t for t in types if token_is_ia(t)]
    non_ia_typed = [t for t in types if token_is_typed(t) and not token_is_ia(t) and "?" not in t
                    and not re.search(r"candidate|removed", t, re.I)]
    if ia_types:
        c = Counter(ia_types).most_common(1)[0][0]
        osc_type = c
        osc_is_ia = True
        # conflict if non-Ia spectroscopic claims are at least as many as Ia claims
        conflict = len(non_ia_typed) >= len(ia_types)
    else:
        osc_type = types[0] if types else ""
        osc_is_ia = False
        conflict = False
    aliases = [norm_name(a) for a in r.aliases.split(";") if a]
    name = norm_name(r.osc_name)
    if name not in aliases:
        aliases.insert(0, name)
    dd = osc_date(r.discoverdate)
    md = osc_date(r.maxdate)
    try:
        z = float(r.redshift)
    except ValueError:
        z = np.nan
    try:
        zh = float(r.hostredshift)
    except ValueError:
        zh = np.nan
    osc_rows.append({
        "osc_name": name, "aliases": aliases, "osc_ra": sex_to_deg(r.ra, True), "osc_dec": sex_to_deg(r.dec, False),
        "osc_types": r.claimedtypes, "osc_type": osc_type, "osc_is_ia": osc_is_ia, "osc_conflict": conflict,
        "osc_disc": dd, "osc_max": md, "osc_z": z, "osc_zhost": zh, "host": r.host,
    })
osc = pd.DataFrame(osc_rows)
# Restrict OSC to events plausibly in 2008-2019 by name year or date, to speed alias maps.
print("OSC events", len(osc), "OSC Ia-claimed", int(osc.osc_is_ia.sum()))

# ---------------- Rochester ----------------
ro = pd.read_csv(ROOT / "raw" / "rochester_parsed_2009_2018_all.csv", dtype={"rochester_id": str})
ro["key"] = ro.rochester_id.map(norm_name)
ro["r_disc"] = ro.disc_datestr.map(frac_to_time)
ro["r_type"] = ro.type_raw.map(clean_roch_type)
ro = ro.drop_duplicates("key", keep="first")
print("Rochester entries", len(ro))

# ---------------- TNS ----------------
tns = pd.read_csv(SHARED / "raw/tns_public_objects.csv", skiprows=1, low_memory=False)
tns["key"] = tns.name.astype(str).map(norm_name)
tns["t_disc"] = pd.to_datetime(tns.discoverydate, errors="coerce")
tns = tns.drop_duplicates("key", keep="first")

# ---------------- union of keys ----------------
alias_to_osc = {}
for i, al in enumerate(osc.aliases):
    for a in al:
        alias_to_osc.setdefault(a.lower(), i)

records = {}  # canonical key -> dict


def canon(key):
    i = alias_to_osc.get(key.lower())
    if i is None:
        return key
    al = osc.at[i, "aliases"]
    iau = [a for a in al if re.match(r"^\d{4}[A-Z]*[a-z]*$", a)]
    return iau[0] if iau else osc.at[i, "osc_name"]


for k in ro.key:
    records.setdefault(canon(k), set()).add(k)
for k in tns.key:
    if re.match(r"^(19|20)\d\d", k):
        records.setdefault(canon(k), set()).add(k)
for i, r in osc.iterrows():
    records.setdefault(canon(r.osc_name), set()).update(r.aliases)

ro_ix = ro.set_index("key")
tns_ix = tns.set_index("key")
out = []
for ck, keys in records.items():
    keys = set(keys) | {ck}
    rr = ro_ix.loc[[k for k in keys if k in ro_ix.index]] if any(k in ro_ix.index for k in keys) else None
    tt = tns_ix.loc[[k for k in keys if k in tns_ix.index]] if any(k in tns_ix.index for k in keys) else None
    oi = sorted({alias_to_osc[k.lower()] for k in keys if k.lower() in alias_to_osc})
    oo = osc.loc[oi] if oi else None
    rec = {"sn_id": ck, "all_names": ";".join(sorted(keys))}

    def pick(df, col):
        if df is None or len(df) == 0:
            return None
        if isinstance(df, pd.Series):
            df = df.to_frame().T
        v = df[col].dropna()
        return v.iloc[0] if len(v) else None

    rec["rochester_type"] = pick(rr, "r_type") or ""
    rec["tns_type"] = pick(tt, "type") or ""
    rec["osc_type"] = pick(oo, "osc_type") or ""
    rec["osc_types_all"] = pick(oo, "osc_types") or ""
    rec["osc_conflict"] = bool(pick(oo, "osc_conflict")) if oo is not None else False
    # coordinates: TNS, Rochester, OSC
    ra = dec = np.nan
    src = ""
    for df, a, b, lab in [(tt, "ra", "declination", "TNS"), (rr, "ra_deg", "dec_deg", "Rochester"),
                          (oo, "osc_ra", "osc_dec", "OSC")]:
        if np.isnan(ra):
            x, y = pick(df, a), pick(df, b)
            if x is not None and y is not None:
                try:
                    ra, dec, src = float(x), float(y), lab
                except (TypeError, ValueError):
                    pass
    rec["ra_deg"], rec["dec_deg"], rec["coord_source"] = ra, dec, src
    # discovery date: Rochester, TNS, OSC discover, OSC max
    dt, dsrc = pd.NaT, ""
    for v, lab in [(pick(rr, "r_disc"), "Rochester discovery"), (pick(tt, "t_disc"), "TNS discovery"),
                   (pick(oo, "osc_disc"), "OSC discovery"), (pick(oo, "osc_max"), "OSC max date")]:
        if pd.isna(dt) and v is not None and not pd.isna(v):
            dt, dsrc = pd.Timestamp(v), lab
    rec["disc_dt"], rec["disc_date_source"] = dt, dsrc
    mx = pick(oo, "osc_max")
    rec["osc_max_dt"] = pd.Timestamp(mx) if mx is not None and not pd.isna(mx) else pd.NaT
    # redshift priority: TNS, Rochester z_sn, OSC z, Rochester z_host, OSC host z
    z, zsrc = np.nan, ""
    for v, lab in [(pick(tt, "redshift"), "TNS"), (pick(rr, "z_sn"), "Rochester z_sn"), (pick(oo, "osc_z"), "OSC"),
                   (pick(rr, "z_host"), "Rochester z_host"), (pick(oo, "osc_zhost"), "OSC host")]:
        if np.isnan(z) and v is not None:
            try:
                fv = float(v)
                if np.isfinite(fv) and fv > 0:
                    z, zsrc = fv, lab
            except (TypeError, ValueError):
                pass
    rec["z"], rec["z_source"] = z, zsrc
    rec["host"] = pick(rr, "host") or pick(oo, "host") or ""
    rec["in_rochester"] = rr is not None
    rec["in_tns"] = tt is not None
    rec["in_osc"] = oo is not None
    out.append(rec)

df = pd.DataFrame(out)
print("union objects", len(df))
df = df[df.disc_dt.notna() & (df.disc_dt >= DMIN) & (df.disc_dt <= DMAX)].copy()
print("in discovery window", len(df))

# classification
def classify(r):
    t_tns, t_ro, t_osc = str(r.tns_type).replace("SN ", ""), str(r.rochester_type), str(r.osc_type)
    if token_is_typed(t_tns) and "?" not in t_tns:
        return token_is_ia(t_tns), t_tns, "TNS"
    if token_is_typed(t_ro) and "?" not in t_ro:
        return token_is_ia(t_ro), t_ro, "Rochester"
    if r.osc_types_all:
        toks = [t for t in str(r.osc_types_all).split(";") if t]
        ia = [t for t in toks if token_is_ia(t)]
        if ia and not r.osc_conflict:
            return True, Counter(ia).most_common(1)[0][0], "OSC"
        return False, t_osc, "OSC"
    return False, "", ""


cl = df.apply(classify, axis=1, result_type="expand")
df["is_ia"], df["sn_type"], df["type_source"] = cl[0].astype(bool), cl[1], cl[2]
# flag disagreement between sources
def disagree(r):
    labs = []
    for t in [str(r.tns_type).replace("SN ", ""), str(r.rochester_type)]:
        if token_is_typed(t) and "?" not in t:
            labs.append(token_is_ia(t))
    return len(set(labs)) > 1
df["type_disagree"] = df.apply(disagree, axis=1)
ia = df[df.is_ia].copy()
print("confirmed Ia in window", len(ia), "| type disagreements among them", int(ia.type_disagree.sum()))
print(ia.sn_type.value_counts().head(25).to_string())

ia["dist_mpc"] = np.where(ia.z.notna(), COSMO.luminosity_distance(ia.z.fillna(0).clip(lower=1e-6)).value, np.nan)
ia["dist_mod"] = 5 * np.log10(ia.dist_mpc * 1e6) - 5
ia["disc_mjd"] = Time(pd.DatetimeIndex(ia.disc_dt).to_pydatetime()).mjd
keep = ia[(ia.z <= ZMAX) | ia.z.isna()].copy()
nocoord = keep.ra_deg.isna() | keep.dec_deg.isna()
print("kept z<=0.10 or no z:", len(keep), "| no coords dropped:", int(nocoord.sum()))
if nocoord.any():
    print(keep[nocoord][["sn_id", "sn_type", "disc_dt", "z"]].to_string())
keep = keep[~nocoord].copy()
keep["no_redshift"] = keep.z.isna()
keep["disc_date_utc"] = keep.disc_dt.dt.strftime("%Y-%m-%d %H:%M:%S")
# Deduplicate any remaining alias splits within 5 arcsec and 60 days (keep IAU name or highest-priority record).
keep = keep.sort_values(["in_tns", "in_rochester", "disc_mjd"], ascending=[False, False, True]).reset_index(drop=True)
sc = SkyCoord(keep.ra_deg.values * u.deg, keep.dec_deg.values * u.deg)
i_ix, j_ix, sep, _ = sc.search_around_sky(sc, 5 * u.arcsec)
drop = set()
for a, b in zip(i_ix, j_ix):
    if a < b and abs(keep.at[a, "disc_mjd"] - keep.at[b, "disc_mjd"]) < 60:
        drop.add(b)
print("spatial+time duplicates merged:", len(drop))
keep = keep.drop(index=list(drop)).sort_values("disc_mjd").reset_index(drop=True)
cols = ["sn_id", "all_names", "sn_type", "type_source", "tns_type", "rochester_type", "osc_type", "osc_types_all",
        "type_disagree", "ra_deg", "dec_deg", "coord_source", "host", "z", "z_source", "no_redshift", "dist_mpc",
        "dist_mod", "disc_date_utc", "disc_date_source", "disc_mjd", "osc_max_dt", "in_rochester", "in_tns", "in_osc"]
keep[cols].to_csv(ROOT / "snia_catalog_2009_2018.csv", index=False)
yr = keep.disc_dt.dt.year
print(pd.crosstab(yr, keep.z <= 0.03).rename(columns={False: "z>0.03_or_noz", True: "z<=0.03"}).to_string())
print("no redshift:", int(keep.no_redshift.sum()))
print("by type source", keep.type_source.value_counts().to_dict())
