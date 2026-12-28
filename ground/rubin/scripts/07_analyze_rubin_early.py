#!/usr/bin/env python3
"""Analyse Rubin/LSST broker photometry for early, faint Type Ia supernova light.

Input: results/rubin_points_merged.csv (scripts/06_merge_rubin_points.py)
Outputs:
  rubin_snia_crossmatch.csv   one summary row per matched SN Ia
  rubin_early_points.csv      all points within [-5 d, +3 d] of t_fl (observer frame)
  results/rubin_primary_points.csv  visit-level primary-object points with age and class

Detection: difference flux SNR >= 5, positive flux, valid measurement.
5-sigma limit: flux_lim = max(flux, 0) + 5 sigma_flux, converted to M_V.
First light t_fl, in priority order:
  1. fireball fit f = A (t - t_fl)^2 on a band with >= 3 rising epochs in the first 12 observer days;
  2. peak epoch minus 18.5 (1+z) d, only if the peak is bracketed (points before and after);
  3. proxy: discovery MJD - 5 d (flagged).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
PRIMARY_SEP_MAX = 1.0
RISE_WINDOW = 12.0
T_RISE_REST = 18.5


def fireball(t, A, t0):
    return A * np.clip(t - t0, 0.0, None) ** 2


def fit_rise(t, f, e):
    best = None
    for g in np.linspace(t.min() - 12.0, t.min() - 0.05, 60):
        try:
            po, pc = curve_fit(fireball, t, f, sigma=e, p0=[max(f.max(), 1.0) / 25.0, g],
                               bounds=([0.0, t.min() - 40.0], [np.inf, t.min() - 1e-3]), maxfev=20000)
        except Exception:  # noqa: BLE001
            continue
        chi = float(np.sum(((f - fireball(t, *po)) / e) ** 2))
        if best is None or chi < best[0]:
            err = float(np.sqrt(pc[1, 1])) if np.isfinite(pc[1, 1]) else np.nan
            best = (chi, float(po[1]), err)
    if best is None:
        return None
    ndof = max(len(t) - 2, 1)
    return dict(t_fl=best[1], t_fl_err=best[2], chi2_dof=best[0] / ndof)


def main():
    p = pd.read_csv(RES / "rubin_points_merged.csv", dtype={"sn_id": str, "object_id": str})
    cat = pd.read_csv(ROOT / "catalog/rubin_snia_catalog_2024_2026.csv", dtype={"sn_id": str})
    # primary object = closest matched diaObject
    objs = p.groupby(["sn_id", "object_id"]).obj_sep_arcsec.first().reset_index()
    prim = objs.loc[objs.groupby("sn_id").obj_sep_arcsec.idxmin()].set_index("sn_id")
    p["primary_object"] = p.object_id == p.sn_id.map(prim.object_id)
    p["association_ok"] = p.sn_id.map(prim.obj_sep_arcsec) <= PRIMARY_SEP_MAX

    pp = p[p.primary_object & ~p.invalid_zero_flux].copy()
    # one measurement per visit: prefer forced photometry
    pp["pri"] = np.where(pp.kind == "fp", 0, 1)
    v = pp.sort_values(["pri"]).drop_duplicates(["sn_id", "visit"]).sort_values(["sn_id", "mjd"]).copy()
    v["is_det"] = (v.snr >= 5.0) & (v.flux > 0)

    rows = []
    v["t_fl"] = np.nan
    for sn, x in v.groupby("sn_id"):
        c = cat[cat.sn_id == sn].iloc[0]
        z = float(c.z)
        disc = float(c.disc_mjd)
        det = x[x.is_det]
        t_fl, method, tfl_err, fit_note = np.nan, "", np.nan, ""
        # 1. rise fit: only when the first detection is early (within 6 d of discovery)
        #    and only with epochs in the first 8 observer days after the first detection.
        fits = []
        if len(det):
            first_det = det.mjd.min()
            if first_det <= disc + 6.0:
                for b, y in det.groupby("band"):
                    y = y[y.mjd <= first_det + 8.0].sort_values("mjd")
                    if y.mjd.round(2).nunique() >= 3 and y.flux.iloc[-1] > 1.3 * y.flux.iloc[0]:
                        r = fit_rise(y.mjd.values, y.flux.values, y.flux_err.values)
                        if r and first_det - 15.0 * (1.0 + z) <= r["t_fl"] < first_det:
                            fits.append((b, r, int(y.mjd.round(2).nunique())))
        if fits:
            tl = np.array([f[1]["t_fl"] for f in fits])
            t_fl = float(np.median(tl))
            tfl_err = float(np.std(tl)) if len(tl) > 1 else fits[0][1]["t_fl_err"]
            method = "fireball fit f~(t-t_fl)^2, bands " + "/".join(f[0] for f in fits)
            fit_note = "; ".join(f"{f[0]}: t_fl {f[1]['t_fl']:.2f}, chi2/dof {f[1]['chi2_dof']:.1f}, epochs {f[2]}" for f in fits)
        else:
            # 2. bracketed peak within 25 d after discovery; reject if it puts t_fl after discovery
            if len(det) >= 3:
                pk = None
                order = {"g": 0, "r": 1, "i": 2, "z": 3, "u": 4, "y": 5}
                for b, y in sorted(det.groupby("band"), key=lambda kv: order.get(kv[0], 9)):
                    y = y.sort_values("mjd")
                    if y.mjd.round(1).nunique() < 3:
                        continue
                    i = y.flux.idxmax()
                    tm = y.loc[i, "mjd"]
                    if (y.mjd < tm - 0.5).any() and (y.mjd > tm + 0.5).any() and disc - 5.0 <= tm <= disc + 25.0:
                        cand = tm - T_RISE_REST * (1.0 + z)
                        if cand < disc:
                            pk = (b, tm, cand)
                            break
                if pk is not None:
                    t_fl = pk[2]
                    method = f"peak epoch ({pk[0]} band, bracketed) - 18.5(1+z) d"
        if not np.isfinite(t_fl):
            t_fl = disc - 5.0
            method = "proxy: discovery MJD - 5 d"
        rows.append(dict(sn_id=sn, t_fl_mjd=t_fl, t_fl_err_d=tfl_err, t_fl_method=method, t_fl_fit_note=fit_note))
    tf = pd.DataFrame(rows)
    v = v.merge(tf, on="sn_id", how="left")
    v["age_obs_d"] = v.mjd - v.t_fl_mjd
    v["age_rest_d"] = v.age_obs_d / (1.0 + v.z)
    v["dt_disc_d"] = v.mjd - v.disc_mjd

    def classify(r):
        if r.is_det:
            if r.age_rest_d < 0:
                return "detection_before_t_fl"
            if r.age_rest_d < 2.0 and r.M_V > -13.0:
                return "strict_early_detection"
            if r.age_rest_d < 2.0 and -14.5 < r.M_V <= -13.0:
                return "near_miss_faint"
            if 2.0 <= r.age_rest_d < 3.0 and r.M_V > -13.0:
                return "near_miss_age"
            if r.age_rest_d < 2.0:
                return "early_detection_bright"
            return "detection_after_2d"
        return "upper_limit_5sigma"
    v["point_class"] = v.apply(classify, axis=1)
    v.to_csv(RES / "rubin_primary_points.csv", index=False)

    # summary per matched SN (all matched SNe, including uncertain associations)
    out = []
    for sn in sorted(p.sn_id.unique()):
        c = cat[cat.sn_id == sn].iloc[0]
        allp = p[p.sn_id == sn]
        x = v[v.sn_id == sn]
        pr = prim.loc[sn]
        rec = dict(sn_id=sn, iau_name=c.iau_name, sn_type=c.sn_type, z=c.z, dist_mod=c.dist_mod, ebv_mw=c.ebv_mw,
                   disc_mjd=c.disc_mjd, disc_date_utc=c.disc_date_utc, tns_source_group=c.tns_source_group,
                   tns_reporting_group=c.tns_reporting_group, tns_rubin_link=c.tns_rubin_link,
                   primary_object_id=pr.object_id, primary_sep_arcsec=round(float(pr.obj_sep_arcsec), 3),
                   n_matched_objects=allp.object_id.nunique(),
                   association_status="ok" if pr.obj_sep_arcsec <= PRIMARY_SEP_MAX else "uncertain: closest object > 1 arcsec")
        brokers = set()
        for b in allp.broker:
            brokers.update(b.split("+"))
        rec["brokers"] = "+".join(sorted(brokers))
        rec["n_points_primary"] = len(x)
        rec["n_det_primary"] = int(x.is_det.sum()) if len(x) else 0
        if len(x):
            t = tf[tf.sn_id == sn].iloc[0]
            rec.update(t_fl_mjd=t.t_fl_mjd, t_fl_err_d=t.t_fl_err_d, t_fl_method=t.t_fl_method, t_fl_fit_note=t.t_fl_fit_note)
            rec["first_point_mjd"] = x.mjd.min()
            rec["last_point_mjd"] = x.mjd.max()
            rec["first_point_dt_disc_d"] = x.mjd.min() - c.disc_mjd
            det = x[x.is_det]
            if len(det):
                f = det.sort_values("mjd").iloc[0]
                rec["first_det_mjd"] = f.mjd
                rec["first_det_band"] = f.band
                rec["first_det_age_rest_d"] = f.age_rest_d
                rec["first_det_M_V"] = f.M_V
                rec["first_det_snr"] = f.snr
            w = x[(x.age_obs_d >= -5.0) & (x.age_obs_d <= 3.0)]
            rec["n_points_window"] = len(w)
            rec["n_det_window"] = int(w.is_det.sum())
            ul = w[~w.is_det]
            rec["n_upper_limits_window"] = len(ul)
            rec["deepest_M_V_lim5_window"] = ul.M_V_lim5.max() if len(ul) else np.nan
            # baseline: primary non-detections earlier than t_fl - 5 d
            base = x[(x.age_obs_d < -5.0)]
            rec["n_baseline_points"] = len(base)
            rec["baseline_snr_median"] = base.snr.median() if len(base) else np.nan
            rec["baseline_snr_std"] = base.snr.std() if len(base) > 1 else np.nan
            cls = w.point_class.value_counts().to_dict()
            rec["n_strict_early_det"] = cls.get("strict_early_detection", 0)
            rec["n_near_miss"] = cls.get("near_miss_faint", 0) + cls.get("near_miss_age", 0)
            rec["n_early_det_bright"] = cls.get("early_detection_bright", 0)
            if rec["n_strict_early_det"]:
                status = "strict early detection candidate"
            elif rec["n_near_miss"]:
                status = "near-miss"
            elif rec["n_early_det_bright"]:
                status = "early detection, but brighter than M_V = -13"
            elif len(w):
                status = "points in early window, no early faint detection"
            elif len(det) and det.mjd.min() > t.t_fl_mjd + 3.0:
                status = "Rubin coverage only after the early window"
            else:
                status = "no Rubin point in early window"
            rec["early_status"] = status
        else:
            rec["early_status"] = "no valid primary-object point"
        out.append(rec)
    summ = pd.DataFrame(out)
    summ.to_csv(ROOT / "rubin_snia_crossmatch.csv", index=False)

    early = v[(v.age_obs_d >= -5.0) & (v.age_obs_d <= 3.0)].copy()
    cols = ["sn_id", "iau_name", "object_id", "kind", "broker", "band", "mjd", "visit", "flux", "flux_err", "snr",
            "ap_flux", "ap_snr", "mag_ab", "mag_lim5", "A_band", "dV_band", "M_V", "M_V_lim5", "t_fl_mjd", "t_fl_method",
            "age_obs_d", "age_rest_d", "dt_disc_d", "is_det", "point_class", "reliability", "flag_cr", "flag_bad", "is_dipole"]
    early[cols].to_csv(ROOT / "rubin_early_points.csv", index=False)
    print("matched SNe", len(summ))
    print(summ.early_status.value_counts().to_string())
    print(summ.t_fl_method.str.split(",").str[0].value_counts().to_string())
    print("early window points", len(early))
    print(early.point_class.value_counts().to_string())


if __name__ == "__main__":
    main()
