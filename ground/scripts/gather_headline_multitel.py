#!/usr/bin/env python3
"""Gather all available multi-telescope photometry for every supernova plotted
on the final 2013/14-2026 headline B-band maximum chart.

Sources (all public, no login required):
1. On-disk vetted photometry:
   - SN 2023agm assembled HSC + ZTF forced PSF (results/plots/SN_2023agm_photometry_assembled.csv)
   - SN 2021sve & SN 2021dlb HSC epochs + ZTF ALeRCE
   - Labeled deep HSC upper limits (results/hsc_batch_deep_upper_limits.csv)
   - Full-archive overlay points (results/intermediate_readout_points.csv)
   - Additional vetted DECam/HSC stacked epochs on disk (results/lightcurves/*_decam_stacked.csv, *_hsc_stacked.csv)
   - Cached ZTF ALeRCE detections (results/lightcurves/*_ztf_alerce.csv)
2. Public ALeRCE ZTF API (https://api.alerce.online/ztf/v1/objects/):
   - Cone search (3 arcsec) for any 2018-2026 plotted SN not yet cached on disk.
   - Fetches g, r, i detections (fid in 1, 2, 3).
3. Public Open Astronomy Catalog (GitHub astrocats raw JSON) for pre-2018 SNe (e.g. SN 2013bz)
   if available without login.

Note: ATLAS Forced Photometry Server (fallingstar-data.com/forcedphot) requires a user login/API token
and is therefore skipped.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests

ROOT = Path("/workspace/early-snia-ground")
DATA = ROOT / "data"
RES = ROOT / "results"
LC = RES / "lightcurves"
PLOTS = RES / "plots"

# Schlafly & Finkbeiner (2011) R_V = 3.1 A_band / E(B-V)
EXT_COEFF = {
    "zg": 3.303, "zr": 2.285, "zi": 1.698,
    "g": 3.237, "r": 2.176, "i": 1.595, "z": 1.217,
    "HSC-g": 3.237, "HSC-r2": 2.176, "HSC-i2": 1.595, "HSC-z": 1.217,
    "B": 3.626, "V": 2.742, "R": 2.169, "I": 1.505,
    "u": 4.239, "U": 4.334,
}
# Approximate early band-to-V offsets used in the ground pipeline (kept consistent)
# Note: for ZTF g/r/i on the B-max chart, the existing script plots MW-corrected band abs mag
# (mag_ab - dm - A_band), identical to SN 2023agm / 2021sve / 2021dlb ZTF points.

X_LO, X_HI = -23.8, 15.0
Y_LO, Y_HI = -9.8, -19.85  # y-axis is inverted: -19.85 is bright (top), -9.8 is faint (bottom)


def load_catalog():
    frames = []
    for p in [
        DATA / "snia_catalog_2012_2026.csv",
        DATA / "snia_catalog_2020_2026.csv",
        RES / "hsc_matches.csv",
        RES / "decam_matches.csv",
        RES / "ztf_matches.csv",
    ]:
        if not p.exists():
            continue
        df = pd.read_csv(p, low_memory=False)
        cols = [c for c in ["iau_name", "sn_id", "ra_deg", "dec_deg", "z", "dist_mod", "av_mw", "disc_mjd", "est_t_fl_mjd"] if c in df.columns]
        frames.append(df[cols])
    cat = pd.concat(frames, ignore_index=True)
    cat["sn_id"] = cat["sn_id"].astype(str)
    cat = cat.drop_duplicates(subset=["sn_id"], keep="first").set_index("sn_id")
    return cat


def query_alerce_cone(sn_id, ra, dec, mjd_bmax):
    """Query ALeRCE public ZTF API within 3 arcsec; save CSV if detections near mjd_bmax exist."""
    out_csv = LC / f"{sn_id}_ztf_alerce.csv"
    if out_csv.exists() and out_csv.stat().st_size > 100:
        return pd.read_csv(out_csv), "cached"
    try:
        r = requests.get(
            "https://api.alerce.online/ztf/v1/objects/",
            params={"ra": ra, "dec": dec, "radius": 3.0, "page_size": 10},
            timeout=15,
        )
        if not r.ok:
            return None, f"http_{r.status_code}"
        items = r.json().get("items", [])
        if not items:
            return None, "no_oid"
    except Exception as e:
        return None, f"err:{e}"

    best_rows = []
    best_oid = None
    for item in items:
        oid = item.get("oid")
        if not oid:
            continue
        try:
            rd = requests.get(f"https://api.alerce.online/ztf/v1/objects/{oid}/detections", timeout=20)
            if not rd.ok:
                continue
            dets = rd.json()
        except Exception:
            continue
        rows = []
        for d in dets:
            fid = d.get("fid")
            if fid not in (1, 2, 3):
                continue
            mag = d.get("magpsf")
            emag = d.get("sigmapsf")
            mjd = d.get("mjd")
            if mag is None or emag is None or mjd is None:
                continue
            # Require detection reasonably near the SN epoch (within [-60, +120] d of B-max)
            if mjd < mjd_bmax - 60 or mjd > mjd_bmax + 120:
                continue
            filt = {1: "zg", 2: "zr", 3: "zi"}[fid]
            band = {1: "ztfg", 2: "ztfr", 3: "ztfi"}[fid]
            flux_ujy = 10.0 ** (0.4 * (23.9 - mag))
            err_ujy = flux_ujy * emag / 1.0857362
            rows.append({
                "oid": oid, "mjd": float(mjd),
                "filter": filt, "band": band,
                "mag_ab": float(mag), "mag_err": float(emag),
                "flux_ujy": float(flux_ujy), "flux_err_ujy": float(err_ujy),
            })
        if len(rows) > len(best_rows):
            best_rows = rows
            best_oid = oid
    if not best_rows:
        return None, "no_dets_near_sn"
    df = pd.DataFrame(best_rows).sort_values("mjd").reset_index(drop=True)
    df.to_csv(out_csv, index=False)
    return df, f"fetched:{best_oid}({len(df)})"


def query_oac_github(iau_name, mjd_bmax):
    """Try public astrocats GitHub raw JSON for pre-2018 SNe (no login)."""
    clean = iau_name.replace(" ", "")
    yr = int("".join(ch for ch in clean if ch.isdigit())[:4])
    if yr <= 2014:
        repo = "sne-2010-2014"
    elif yr <= 2019:
        repo = "sne-2015-2019"
    else:
        return [], "skip_yr"
    url = f"https://raw.githubusercontent.com/astrocatalogs/{repo}/master/{clean}.json"
    try:
        r = requests.get(url, timeout=12)
        if not r.ok:
            return [], f"http_{r.status_code}"
        data = r.json()
    except Exception as e:
        return [], f"err:{e}"
    obj = data.get(clean, next(iter(data.values()), {}))
    phot = obj.get("photometry", [])
    rows = []
    for p in phot:
        if p.get("upperlimit"):
            continue
        band = p.get("band", "")
        if band not in ("B", "V", "g", "r", "i", "R", "I", "z"):
            continue
        try:
            mjd = float(p["time"])
            mag = float(p["magnitude"])
            emag = float(p.get("e_magnitude", 0.05))
        except Exception:
            continue
        if mjd < mjd_bmax - 40 or mjd > mjd_bmax + 40:
            continue
        tel_raw = str(p.get("telescope") or "").strip()
        tel = tel_raw if (tel_raw and not tel_raw.isdigit()) else "OAC"
        rows.append({"mjd": mjd, "filter": band, "mag_ab": mag, "mag_err": emag, "telescope": str(tel)})
    return rows, f"oac({len(rows)})"


def main():
    cat = load_catalog()
    # Load intermediate overlay points with final chart filters
    pts = pd.read_csv(RES / "intermediate_readout_points.csv")
    pts = pts[pts["M_V"].notna() & pts["phase_bmax_rest_d"].notna()].copy()
    skip = {"SN 2023agm", "SN 2021sve", "SN 2021dlb", "SN 2022joj", "SN 2022lxq", "SN 2023eqp", "SN 2023jdk"}
    pts_ov = pts[~pts["iau_name"].isin(skip)].copy()
    is_proxy = ~pts_ov["bmax_method"].astype(str).str.startswith("SALT2")
    drop_shallow_ul = (pts_ov["kind"] == "upper_limit") & ~(pts_ov["M_V"] > -13.0)
    nonstrict = pts_ov["kind"].isin(["near_miss", "brighter_detection", "pre_tfl_detection", "post_2d_detection"])
    drop_proxy = nonstrict & is_proxy
    drop_pre_tfl = pts_ov["kind"] == "pre_tfl_detection"
    drop_brighter = pts_ov["kind"] == "brighter_detection"
    kept = pts_ov[~(drop_shallow_ul | drop_proxy | drop_pre_tfl | drop_brighter)].copy()

    # Keep only SNe that have at least one vetted point inside the full chart window
    inwin_mask = (
        (kept["phase_bmax_rest_d"] >= X_LO) & (kept["phase_bmax_rest_d"] <= X_HI) &
        (kept["M_V"] <= Y_LO) & (kept["M_V"] >= Y_HI)
    )
    inwin_names = sorted(kept.loc[inwin_mask, "iau_name"].unique().tolist())

    all_rows = []
    fetch_log = []

    # Helper to add ZTF ALeRCE points for a SN
    def add_ztf_points(iau_name, sn_id, z, dm, ebv, mjd_bmax, bmax_method, df_ztf):
        n_added = 0
        if df_ztf is None or df_ztf.empty:
            return 0
        for _, r in df_ztf.iterrows():
            filt = str(r["filter"])
            if filt not in ("zg", "zr", "zi"):
                continue
            mjd = float(r["mjd"])
            ph = (mjd - mjd_bmax) / (1.0 + z)
            if ph < X_LO or ph > X_HI:
                continue
            mag = float(r["mag_ab"])
            emag = float(r["mag_err"]) if pd.notna(r.get("mag_err")) else 0.05
            abs_mag = mag - dm - EXT_COEFF[filt] * ebv
            if abs_mag > Y_LO or abs_mag < Y_HI:
                continue
            all_rows.append({
                "iau_name": iau_name, "sn_id": sn_id,
                "telescope": "ZTF", "filter": filt,
                "mjd": mjd, "phase_bmax_rest_d": ph,
                "abs_mag": abs_mag, "mag_err": emag,
                "kind": "lc_det", "bmax_method": bmax_method,
                "is_proxy": not str(bmax_method).startswith("SALT2"),
            })
            n_added += 1
        return n_added

    # 1. Three highlighted HSC SNe (handled directly by plot script, but let's record their counts too)
    # 2. Three labeled HSC deep upper limits (SN 2022joj, SN 2022lxq, SN 2023eqp) -> check their ZTF ALeRCE!
    ul_fits = json.loads((PLOTS / "upper_limit_targets_bmax_fits.json").read_text())
    ul_lim = pd.read_csv(RES / "hsc_batch_deep_upper_limits.csv")
    for sn_id, iau_name in [("2022joj", "SN 2022joj"), ("2022lxq", "SN 2022lxq"), ("2023eqp", "SN 2023eqp")]:
        f = ul_fits[iau_name]
        c = cat.loc[sn_id]
        z, dm, ebv = float(f["z"]), float(c["dist_mod"]), float(c["av_mw"]) / 3.1
        mjd_bmax = float(f["mjd_bmax"])
        ztf_csv = LC / f"{sn_id}_ztf_alerce.csv"
        df_ztf = pd.read_csv(ztf_csv) if ztf_csv.exists() else None
        n_z = add_ztf_points(iau_name, sn_id, z, dm, ebv, mjd_bmax, "SALT2_alerce_ztf", df_ztf)
        fetch_log.append((iau_name, "labeled_ul", f"ztf={n_z}"))

    # 3. All 53 in-window overlay SNe
    for iau_name in inwin_names:
        g = kept[kept["iau_name"] == iau_name].copy()
        sn_id = str(g["sn_id"].iloc[0])
        z = float(g["z"].iloc[0])
        mjd_bmax = float(g["mjd_bmax"].iloc[0])
        bmax_method = str(g["bmax_method"].iloc[0])
        is_prox = not bmax_method.startswith("SALT2")

        # Add the vetted overlay point(s) first
        for _, r in g.iterrows():
            ph = float(r["phase_bmax_rest_d"])
            mv = float(r["M_V"])
            if ph < X_LO or ph > X_HI or mv > Y_LO or mv < Y_HI:
                continue
            all_rows.append({
                "iau_name": iau_name, "sn_id": sn_id,
                "telescope": str(r["archive"]), "filter": str(r["filter"]),
                "mjd": float(r["mjd"]), "phase_bmax_rest_d": ph,
                "abs_mag": mv, "mag_err": (1.0857 / float(r["snr"])) if pd.notna(r["snr"]) and float(r["snr"]) > 0 else np.nan,
                "kind": str(r["kind"]), "bmax_method": bmax_method,
                "is_proxy": is_prox,
            })

        # Look up catalog metadata for ZTF/OAC conversion
        if sn_id not in cat.index:
            fetch_log.append((iau_name, "no_cat", ""))
            continue
        c = cat.loc[sn_id]
        ra, dec = float(c["ra_deg"]), float(c["dec_deg"])
        dm = float(c["dist_mod"]) if pd.notna(c["dist_mod"]) else np.nan
        ebv = (float(c["av_mw"]) / 3.1) if pd.notna(c["av_mw"]) else 0.0

        # Check ZTF ALeRCE (cached or fetch for 2018+)
        yr = int(sn_id[:4]) if sn_id[:4].isdigit() else 0
        n_ztf = 0
        ztf_status = "pre2018"
        if yr >= 2018 and not math.isnan(dm):
            df_ztf, ztf_status = query_alerce_cone(sn_id, ra, dec, mjd_bmax)
            n_ztf = add_ztf_points(iau_name, sn_id, z, dm, ebv, mjd_bmax, bmax_method, df_ztf)

        # Check additional DECam/HSC stacked epochs on disk (detections with snr>=5 and age >= 0, or deep ULs M_V > -13)
        n_extra_ground = 0
        existing_mjds = [float(r["mjd"]) for _, r in g.iterrows()]
        for suffix, tel_name in [("_decam_stacked.csv", "DECam"), ("_hsc_stacked.csv", "Subaru HSC")]:
            p = LC / f"{sn_id}{suffix}"
            if not p.exists() or p.stat().st_size < 10:
                continue
            try:
                sdf = pd.read_csv(p)
            except Exception:
                continue
            mjd_col = "mjd_mean" if "mjd_mean" in sdf.columns else ("mjd" if "mjd" in sdf.columns else None)
            if mjd_col is None:
                continue
            for _, sr in sdf.iterrows():
                smjd = float(sr[mjd_col])
                if any(abs(smjd - em) < 0.15 for em in existing_mjds):
                    continue
                ph = (smjd - mjd_bmax) / (1.0 + z)
                if ph < X_LO or ph > X_HI:
                    continue
                # Check if clean post-t_fl detection
                snr_col = "snr_emp" if "snr_emp" in sr.index else ("snr" if "snr" in sr.index else None)
                age_col = "age_rest_fl_d" if "age_rest_fl_d" in sr.index else ("age_rest_d" if "age_rest_d" in sr.index else None)
                det_flag = bool(sr.get("detected", False)) or (snr_col and pd.notna(sr[snr_col]) and float(sr[snr_col]) >= 5.0)
                age_val = float(sr[age_col]) if (age_col and pd.notna(sr[age_col])) else 0.0
                if det_flag and age_val >= 0.0 and pd.notna(sr.get("M_V")):
                    mv = float(sr["M_V"])
                    if Y_HI <= mv <= Y_LO:
                        all_rows.append({
                            "iau_name": iau_name, "sn_id": sn_id,
                            "telescope": tel_name, "filter": str(sr.get("filter", "")),
                            "mjd": smjd, "phase_bmax_rest_d": ph,
                            "abs_mag": mv, "mag_err": 1.0857 / max(1.0, float(sr[snr_col])) if snr_col and pd.notna(sr[snr_col]) else 0.1,
                            "kind": "lc_det", "bmax_method": bmax_method,
                            "is_proxy": is_prox,
                        })
                        existing_mjds.append(smjd)
                        n_extra_ground += 1

        # For pre-2018 SNe (or SN 2013bz), try public OAC GitHub JSON
        n_oac = 0
        oac_status = ""
        if yr < 2018 and not math.isnan(dm):
            oac_rows, oac_status = query_oac_github(iau_name, mjd_bmax)
            for o in oac_rows:
                ph = (o["mjd"] - mjd_bmax) / (1.0 + z)
                if ph < X_LO or ph > X_HI:
                    continue
                coeff = EXT_COEFF.get(o["filter"], 2.742)
                abs_mag = o["mag_ab"] - dm - coeff * ebv
                if Y_HI <= abs_mag <= Y_LO:
                    all_rows.append({
                        "iau_name": iau_name, "sn_id": sn_id,
                        "telescope": o["telescope"], "filter": o["filter"],
                        "mjd": o["mjd"], "phase_bmax_rest_d": ph,
                        "abs_mag": abs_mag, "mag_err": o["mag_err"],
                        "kind": "lc_det", "bmax_method": bmax_method,
                        "is_proxy": is_prox,
                    })
                    n_oac += 1

        fetch_log.append((iau_name, ztf_status, f"ztf={n_ztf} ground={n_extra_ground} oac={n_oac}({oac_status})"))

    out_df = pd.DataFrame(all_rows)
    out_df["mjd_r"] = out_df["mjd"].round(3)
    # Keep vetted kinds (strict/post_2d/upper_limit) ahead of lc_det when deduplicating
    kind_rank = {"strict": 0, "post_2d_detection": 1, "upper_limit": 2, "lc_det": 3}
    out_df["_rk"] = out_df["kind"].map(lambda k: kind_rank.get(k, 9))
    out_df = out_df.sort_values(["iau_name", "mjd_r", "_rk"]).drop_duplicates(
        subset=["iau_name", "telescope", "filter", "mjd_r"], keep="first"
    ).drop(columns=["mjd_r", "_rk"]).sort_values(["iau_name", "phase_bmax_rest_d"]).reset_index(drop=True)
    out_path = PLOTS / "headline_multitel_photometry.csv"
    out_df.to_csv(out_path, index=False)
    print(f"Wrote {len(out_df)} rows for {out_df['iau_name'].nunique()} SNe to {out_path}")
    print("\n=== PER-SN SUMMARY ===")
    single_ul = []
    multi_pt = []
    for name, grp in out_df.groupby("iau_name"):
        kinds = sorted(grp["kind"].unique().tolist())
        tels = sorted(grp["telescope"].unique().tolist())
        if len(grp) == 1 and kinds == ["upper_limit"]:
            single_ul.append(name)
        else:
            multi_pt.append((name, len(grp), kinds, tels))
    print(f"Single-point non-detection upper-limit SNe (STAY GRAY): {len(single_ul)}")
    print("  ", ", ".join(single_ul))
    print(f"Multi-point / detection overlay+labeledUL SNe (INDIVIDUAL COLOR + DOTTED TRACK): {len(multi_pt)}")
    for name, n, k, t in multi_pt:
        print(f"  {name:13s} n={n:3d} kinds={k} tels={t}")
    print("\n=== NEW FETCHES ===")
    for row in fetch_log:
        if "fetched:" in row[1] or "oac(" in row[2]:
            print(" ", row)

if __name__ == "__main__":
    main()
