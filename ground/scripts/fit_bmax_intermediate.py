#!/usr/bin/env python3
"""Place intermediate readout points on a rest-frame B-max phase axis.

Uses existing SALT2 fits when present. Otherwise fits SALT2 to public ALeRCE
ZTF g/r detections with the same procedure as fit_bmax_upper_limit_targets.py.
If no usable SALT2 fit exists, uses B-max ~= t_fl + 18.5*(1+z) days.
"""
import json
import warnings
warnings.filterwarnings("ignore")
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
import sncosmo

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"
LC = RES / "lightcurves"
PLOTS = RES / "plots"
CAT = pd.read_csv(ROOT / "data" / "snia_catalog_2012_2026.csv").drop_duplicates("iau_name").set_index("iau_name")

pts = pd.read_csv(RES / "intermediate_readout_points.csv")

existing = {}
for path in [
    PLOTS / "headline_bmax_three_sne_2020_2026_bmax_fits.json",
    PLOTS / "upper_limit_targets_bmax_fits.json",
    PLOTS / "SN_2023agm_bmax_fit.json",
]:
    if not path.exists():
        continue
    data = json.loads(path.read_text())
    if "mjd_bmax" in data and "name" in data:
        existing[data["name"] if str(data["name"]).startswith("SN") else "SN 2023agm"] = data
        existing["SN 2023agm"] = data
    elif isinstance(data, dict):
        for k, v in data.items():
            if isinstance(v, dict) and "mjd_bmax" in v:
                existing[k] = v

print("existing fits", sorted(existing))


def fetch(sn_id, oid):
    out = LC / f"{sn_id}_ztf_alerce.csv"
    if out.exists() and out.stat().st_size > 200:
        return pd.read_csv(out)
    r = requests.get(f"https://api.alerce.online/ztf/v1/objects/{oid}/detections", timeout=60)
    r.raise_for_status()
    rows = []
    for d in r.json():
        fid = d.get("fid")
        if fid not in (1, 2):
            continue
        mag, emag, mjd = d.get("magpsf"), d.get("sigmapsf"), d.get("mjd")
        if mag is None or emag is None or mjd is None:
            continue
        flux = 10.0 ** (0.4 * (23.9 - mag))
        rows.append({
            "oid": oid, "mjd": float(mjd),
            "filter": "zg" if fid == 1 else "zr",
            "band": "ztfg" if fid == 1 else "ztfr",
            "mag_ab": float(mag), "mag_err": float(emag),
            "flux_ujy": float(flux),
            "flux_err_ujy": float(flux * emag / 1.0857362),
        })
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values("mjd").reset_index(drop=True)
    df.to_csv(out, index=False)
    return df


def fit(df, z, lo, hi, name):
    if df is None or len(df) == 0:
        return None
    sel = df[(df.mjd >= lo) & (df.mjd <= hi)].copy()
    if len(sel) < 6:
        return None
    t = Table()
    t["mjd"] = sel.mjd.values
    t["band"] = sel.band.values
    t["flux"] = sel.flux_ujy.values
    t["fluxerr"] = np.maximum(sel.flux_err_ujy.values, 0.03 * np.abs(sel.flux_ujy.values))
    t["zp"] = np.full(len(sel), 23.9)
    t["zpsys"] = np.array(["ab"] * len(sel))
    model = sncosmo.Model(source="salt2")
    model.set(z=z)
    try:
        fres, fmod = sncosmo.fit_lc(t, model, ["t0", "x0", "x1", "c"])
    except Exception as e:
        return {"success": False, "error": str(e)[:160]}
    t0 = float(fmod.get("t0"))
    tt = np.linspace(t0 - 8, t0 + 10, 1801)
    bf = fmod.bandflux("bessellb", tt, zp=23.9, zpsys="ab")
    if not np.isfinite(bf).any():
        return {"success": False, "error": "no bandflux"}
    bmax = float(tt[np.nanargmax(bf)])
    chi2r = float(fres.chisq / max(1, fres.ndof))
    err = float(fres.errors.get("t0", np.nan)) * max(1.0, np.sqrt(max(chi2r, 0)))
    p = {n: float(v) for n, v in zip(fres.param_names, fres.parameters)}
    ok = bool(fres.success) and np.isfinite(bmax) and -4.5 < p.get("x1", 0) < 4.5
    # B-max should sit near the bright part of the fitted window
    if not (lo - 15 <= bmax <= hi + 15):
        ok = False
    return dict(
        name=name, z=z, n_ztf_points=int(len(sel)),
        mjd_bmax=bmax, mjd_bmax_err=err, salt2_t0=t0,
        x1=p.get("x1"), c=p.get("c"),
        chi2=float(fres.chisq), ndof=int(fres.ndof), chi2_red=chi2r,
        success=ok,
    )


names = sorted(pts.iau_name.dropna().unique())
jobs = []
for name in names:
    if name in existing:
        continue
    if name not in CAT.index:
        continue
    oid = CAT.loc[name, "ztf_name"]
    if pd.isna(oid) or str(oid).strip() == "":
        continue
    jobs.append((name, str(CAT.loc[name, "sn_id"]), str(oid)))

print("ztf jobs", len(jobs), "targets", len(names))

fetched = {}
def _one(job):
    name, sid, oid = job
    try:
        return name, fetch(sid, oid), None
    except Exception as e:
        return name, None, str(e)[:160]

with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(_one, j) for j in jobs]
    for i, fut in enumerate(as_completed(futs), 1):
        name, df, err = fut.result()
        fetched[name] = (df, err)
        if i % 40 == 0:
            print("fetched", i, "/", len(jobs))

fits = {}
for name in names:
    z = float(pts.loc[pts.iau_name.eq(name), "z"].dropna().iloc[0]) if pts.loc[pts.iau_name.eq(name), "z"].notna().any() else np.nan
    disc = pts.loc[pts.iau_name.eq(name), "disc_mjd"].dropna()
    disc = float(disc.iloc[0]) if len(disc) else np.nan
    tfl = pts.loc[pts.iau_name.eq(name), "t_fl_mjd"].dropna()
    tfl = float(tfl.iloc[0]) if len(tfl) else np.nan
    method = pts.loc[pts.iau_name.eq(name), "t_fl_method"].dropna()
    method = str(method.iloc[0]) if len(method) else ""

    if name in existing and np.isfinite(float(existing[name]["mjd_bmax"])):
        fits[name] = {
            "mjd_bmax": float(existing[name]["mjd_bmax"]),
            "mjd_bmax_err": float(existing[name].get("mjd_bmax_err", np.nan)) if existing[name].get("mjd_bmax_err") is not None else np.nan,
            "method": "SALT2_existing",
            "z": z,
        }
        continue

    info = None
    if name in fetched and fetched[name][0] is not None and np.isfinite(z) and np.isfinite(disc):
        df = fetched[name][0]
        info = fit(df, z, disc - 15.0, disc + 50.0, name)
    if info and info.get("success"):
        fits[name] = {
            "mjd_bmax": info["mjd_bmax"],
            "mjd_bmax_err": info["mjd_bmax_err"],
            "method": "SALT2_alerce_ztf",
            "z": z,
            "n_ztf_points": info["n_ztf_points"],
            "x1": info["x1"],
            "c": info["c"],
            "chi2_red": info["chi2_red"],
        }
        continue

    if np.isfinite(tfl) and np.isfinite(z):
        fits[name] = {
            "mjd_bmax": tfl + 18.5 * (1.0 + z),
            "mjd_bmax_err": np.nan,
            "method": "proxy_tfl_plus_18.5d",
            "z": z,
            "t_fl_method": method,
            "salt2_failed": None if info is None else info.get("error", "rejected"),
        }
    else:
        fits[name] = {"mjd_bmax": np.nan, "method": "none", "z": z}

# attach phase
phases = []
methods = []
bmaxs = []
for _, r in pts.iterrows():
    f = fits.get(r.iau_name, {})
    bmax = f.get("mjd_bmax", np.nan)
    z = r.z if pd.notna(r.z) else f.get("z", np.nan)
    if pd.notna(bmax) and pd.notna(z) and pd.notna(r.mjd):
        ph = (float(r.mjd) - float(bmax)) / (1.0 + float(z))
    else:
        ph = np.nan
    phases.append(ph)
    methods.append(f.get("method", "none"))
    bmaxs.append(bmax)

pts["mjd_bmax"] = bmaxs
pts["bmax_method"] = methods
pts["phase_bmax_rest_d"] = phases
pts.to_csv(RES / "intermediate_readout_points.csv", index=False)
(PLOTS / "intermediate_bmax_fits.json").write_text(json.dumps(fits, indent=2, default=float) + "\n")

from collections import Counter
print("fit methods", Counter(v["method"] for v in fits.values()))
print("points with phase", int(pts.phase_bmax_rest_d.notna().sum()), "/", len(pts))
print(pts.groupby(["kind", "bmax_method"]).size().to_string())
print("phase range", float(np.nanmin(pts.phase_bmax_rest_d)), float(np.nanmax(pts.phase_bmax_rest_d)))
