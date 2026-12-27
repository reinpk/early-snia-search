#!/usr/bin/env python3
"""Rank targets with public archive coverage in the early window.

Inputs:
  data/snia_catalog_2020_2026.csv
  results/ztf_matches.csv, results/decam_matches.csv, results/hsc_matches.csv
  results/*_exposures.csv

Depth model (approximate 5-sigma single-epoch limits, AB mag):
  ZTF   : median maglimit reported in the ZTF image metadata for the matched exposures.
  DECam : g 24.0, r 23.8, i 23.4, z 23.0, Y 22.0 for a 90 s exposure; other filters 23.0.
          Scaled by 1.25 log10(exptime / 90 s).
  HSC   : median LIM_MAG reported by SMOKA for the matched shots; if missing,
          g 26.0, r 25.6, i 25.4, z 24.8, Y 24.0 for 300 s, scaled by exposure time.
  Stack : single limit + 1.25 log10(N), N = exposures in the same filter (best filter).
  M_V limit = m_limit - dist_mod - A_V. This ignores colour terms. It is an estimate only.
  A target "can reach M_V = -13" when the stacked M limit is fainter than M_V = -13,
  that is M_limit > -13.

Score (higher is better):
  3.0 * (early sub-12h density) + 1.5 * (pre-explosion baseline present)
  + 2.0 * (stacked limit reaches M_V = -13) + 1.0 * (closeness, 0..1)
  Early sub-12h density = number of exposures in [t_fl - 2, t_fl + 2] on nights with
  sub-12h cadence, capped at 10, divided by 10.
  Closeness = (max dist_mod in tier - dist_mod) / range.

Output: results/priority_targets.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"

DECAM_DEPTH_90S = {"g": 24.0, "r": 23.8, "i": 23.4, "z": 23.0, "Y": 22.0}
HSC_DEPTH_300S = {"g": 26.0, "r": 25.6, "i": 25.4, "z": 24.8, "Y": 24.0}


def band_key(f):
    f = str(f).replace("HSC-", "").replace("ZTF_", "")
    if f in ("zg", "g"):
        return "g"
    if f in ("zr", "r", "r2"):
        return "r"
    if f in ("zi", "i", "i2"):
        return "i"
    if f in ("z",):
        return "z"
    if f in ("Y",):
        return "Y"
    return f


def depth_for_target(exps, archive, match_row):
    """Return (single_limit, stacked_limit, best_filter, n_best_filter)."""
    if exps is None or len(exps) == 0:
        return np.nan, np.nan, "", 0
    e = exps.copy()
    e["b"] = e["filter"].map(band_key)
    best = None
    for b, g in e.groupby("b"):
        n = len(g)
        if archive == "ZTF":
            ml = pd.to_numeric(g.get("maglimit"), errors="coerce")
            single = float(ml.median()) if ml.notna().any() else 20.4
        elif archive == "DECam":
            base = DECAM_DEPTH_90S.get(b, 23.0)
            t = pd.to_numeric(g.exptime_s, errors="coerce").median()
            single = base + 1.25 * np.log10(max(t, 1.0) / 90.0)
        else:
            lm = pd.to_numeric(g.get("lim_mag"), errors="coerce")
            if lm.notna().any():
                single = float(lm.median())
            else:
                base = HSC_DEPTH_300S.get(b, 25.0)
                t = pd.to_numeric(g.exptime_s, errors="coerce").median()
                single = base + 1.25 * np.log10(max(t, 1.0) / 300.0)
        stacked = single + 1.25 * np.log10(n)
        if best is None or stacked > best[1]:
            best = (single, stacked, b, n)
    return best


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
    rows = []
    for archive, mfile, efile in [("ZTF", "ztf_matches.csv", "ztf_exposures.csv"),
                                  ("DECam", "decam_matches.csv", "decam_exposures.csv"),
                                  ("HSC", "hsc_matches.csv", "hsc_exposures.csv")]:
        mp = RES / mfile
        if not mp.exists():
            print("missing", mp)
            continue
        m = pd.read_csv(mp)
        ep = RES / efile
        e = pd.read_csv(ep) if ep.exists() and ep.stat().st_size > 5 else pd.DataFrame()
        m = m[m.n_exp.fillna(0) > 0]
        for r in m.itertuples():
            ex = e[e.sn_id == r.sn_id] if len(e) else pd.DataFrame()
            single, stacked, bf, nb = depth_for_target(ex, archive, r)
            mlim_single = single - r.dist_mod - r.av_mw
            mlim_stack = stacked - r.dist_mod - r.av_mw
            n_early = getattr(r, "n_exp_early_pm2d", np.nan)
            n_pre = getattr(r, "n_exp_pre_baseline", np.nan)
            sub12 = bool(getattr(r, "sub12h_cadence", False))
            # exposures before discovery
            n_before_disc = int((ex.phase_disc_d < 0).sum()) if len(ex) else 0
            n_early_lt2d = int(((ex.phase_fl_d >= 0) & (ex.phase_fl_d < 2)).sum()) if len(ex) else 0
            rows.append({
                "iau_name": r.iau_name, "sn_id": r.sn_id, "archive": archive,
                "z": r.z, "dist_mpc": r.dist_mpc, "dist_mod": r.dist_mod, "av_mw": r.av_mw,
                "dec_deg": r.dec_deg, "disc_mjd": r.disc_mjd, "est_t_fl_mjd": r.est_t_fl_mjd,
                "m_v_at_M13": r.m_v_at_M13,
                "n_exp_window": int(r.n_exp), "n_nights": getattr(r, "n_nights", np.nan),
                "min_dt_h": getattr(r, "min_dt_h", np.nan), "median_dt_h": getattr(r, "median_dt_h", np.nan),
                "n_nights_sub12h": getattr(r, "n_nights_sub12h", np.nan),
                "sub12h_cadence": sub12,
                "max_exp_per_night": getattr(r, "max_exp_per_night", np.nan),
                "n_exp_early_pm2d": n_early, "n_exp_pre_baseline": n_pre,
                "n_exp_before_discovery": n_before_disc,
                "n_exp_phase_0_to_2d": n_early_lt2d,
                "filters": getattr(r, "filters", ""),
                "best_depth_filter": bf, "n_exp_best_filter": nb,
                "single_limit_mag": single, "stacked_limit_mag": stacked,
                "M_limit_single": mlim_single, "M_limit_stacked": mlim_stack,
                "stacked_reaches_M13": bool(mlim_stack > -13) if np.isfinite(mlim_stack) else False,
                "single_reaches_M13": bool(mlim_single > -13) if np.isfinite(mlim_single) else False,
            })
    t = pd.DataFrame(rows)
    if len(t) == 0:
        print("no matches")
        return
    # closeness within each archive tier
    close = []
    for a, g in t.groupby("archive"):
        lo, hi = g.dist_mod.min(), g.dist_mod.max()
        c = 1 - (g.dist_mod - lo) / (hi - lo) if hi > lo else pd.Series(1.0, index=g.index)
        close.append(c)
    t["closeness"] = pd.concat(close).sort_index()
    dens = np.minimum(t.n_exp_early_pm2d.fillna(0), 10) / 10.0
    dens = np.where(t.sub12h_cadence, dens, dens * 0.3)
    t["score"] = (3.0 * dens + 1.5 * (t.n_exp_pre_baseline.fillna(0) > 0).astype(float)
                  + 2.0 * t.stacked_reaches_M13.astype(float) + 1.0 * t.closeness)
    t["early_detection_status"] = np.where(
        t.n_exp_phase_0_to_2d > 0,
        "archive has exposures at estimated age 0-2 d; flux not yet measured (Phase 2)",
        "no exposure at estimated age 0-2 d")
    t = t.sort_values(["score", "dist_mod"], ascending=[False, True]).reset_index(drop=True)
    t.insert(0, "rank", np.arange(1, len(t) + 1))
    t.to_csv(RES / "priority_targets.csv", index=False)
    print("priority rows:", len(t))
    print(t.groupby("archive").size().to_dict())
    cols = ["rank", "iau_name", "archive", "z", "dist_mpc", "n_exp_window", "min_dt_h", "median_dt_h",
            "n_nights_sub12h", "n_exp_early_pm2d", "n_exp_pre_baseline", "M_limit_stacked", "score"]
    print(t[cols].head(15).to_string())


if __name__ == "__main__":
    main()
