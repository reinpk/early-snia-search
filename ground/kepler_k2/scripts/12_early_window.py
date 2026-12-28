#!/usr/bin/env python3
"""Step 5: early-window photometry for on-pixel SNe.

Uses the corrected 6-h binned 3x3 and 1x1 curves from 11_detrend_metrics.py.
First light t_fl is estimated from the K2 curve: the first 6-h bin after which the
3x3 flux stays above 3 sigma of the baseline for at least 1 day. For SNe with no
pre-rise coverage, t_fl is not estimated and the early window is not covered.
Early window: t_fl <= t <= t_fl + 2*(1+z)  (rest-frame age < 2 d).
Kp = 25.3 - 2.5*log10(flux_e_s); M_V ~= Kp - DM - A_V(MW).
Output: kepler_k2_early_window.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
LC = ROOT / "lc"
M = pd.read_csv(ROOT / "kepler_k2_lc_metrics.csv")


def kp(f):
    return 25.3 - 2.5 * np.log10(f) if f > 0 else np.nan


rows = []
for r in M.itertuples():
    b3 = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_3x3_6h.csv")
    b1 = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_1x1_6h.csv")
    b = pd.merge_asof(b3.sort_values("mjd"), b1[["mjd", "flux"]].rename(columns={"flux": "f1"}).sort_values("mjd"),
                      on="mjd", tolerance=0.05)
    pre = r.baseline_kind.startswith("pre")
    t_fl = np.nan
    if pre:
        thr = 3 * r.sig6h_3x3
        t = b.mjd.values
        f = b.flux.values
        for i in range(len(t)):
            if t[i] < r.baseline_mjd_max:
                continue
            nxt = (t >= t[i]) & (t <= t[i] + 1.0)
            if f[i] > thr and np.all(f[nxt] > thr) and nxt.sum() >= 3:
                t_fl = t[i]
                break
    rec = dict(sn_id=r.sn_id, target_id=r.target_id, z=r.z, disc_mjd=r.disc_mjd, baseline_kind=r.baseline_kind,
               t_fl_k2_est=t_fl, sig6h_3x3=r.sig6h_3x3, sig6h_1x1=r.sig6h_1x1)
    if np.isfinite(t_fl):
        end = t_fl + 2 * (1 + r.z)
        w = b[(b.mjd >= t_fl - 0.13) & (b.mjd <= end)]
        rec["early_window_end_mjd"] = end
        rec["n_6h_bins_early"] = len(w)
        rec["covered_from_mjd"] = float(b.mjd.min())
        if len(w):
            # brightest and faintest 6-h bin in the early window, plus the bin nearest age 2 d
            k = w.flux.idxmax()
            rec["early_max_flux_3x3"] = float(w.flux.max())
            rec["early_max_mjd"] = float(w.loc[k, "mjd"])
            rec["early_max_age_rest_d"] = float((w.loc[k, "mjd"] - t_fl) / (1 + r.z))
            rec["early_max_snr_3x3"] = float(w.flux.max() / r.sig6h_3x3)
            fmax = float(w.flux.max())
            rec["early_max_kp_3x3"] = kp(fmax)
            rec["early_max_Mv_3x3"] = kp(fmax) - r.dist_mod - r.av_mw if fmax > 0 else np.nan
            last = w.iloc[-1]
            rec["early_last_flux_3x3"] = float(last.flux)
            rec["early_last_mjd"] = float(last.mjd)
            rec["early_last_kp_3x3"] = kp(float(last.flux))
            rec["early_last_Mv_3x3"] = kp(float(last.flux)) - r.dist_mod - r.av_mw if last.flux > 0 else np.nan
            f1 = float(w.f1.max())
            rec["early_max_flux_1x1"] = f1
            rec["early_max_Mv_1x1"] = kp(f1) - r.dist_mod - r.av_mw if f1 > 0 else np.nan
        lim = 5 * r.sig6h_3x3
        rec["lim5sig_6h_3x3"] = lim
        rec["lim5sig_kp_3x3"] = kp(lim)
        rec["lim5sig_Mv_3x3"] = kp(lim) - r.dist_mod - r.av_mw
    else:
        rec["covered_from_mjd"] = float(b.mjd.min())
        lim = 5 * r.sig6h_3x3
        rec["lim5sig_6h_3x3"] = lim
        rec["lim5sig_Mv_3x3"] = kp(lim) - r.dist_mod - r.av_mw
    # peak
    ipk = b.flux.idxmax()
    rec["peak_flux_3x3"] = float(b.flux.max())
    rec["peak_mjd"] = float(b.loc[ipk, "mjd"])
    rec["peak_Mv_3x3"] = kp(float(b.flux.max())) - r.dist_mod - r.av_mw if b.flux.max() > 0 else np.nan
    rows.append(rec)

E = pd.DataFrame(rows)
E.to_csv(ROOT / "kepler_k2_early_window.csv", index=False)
pd.set_option("display.width", 300)
pd.set_option("display.max_columns", 40)
print(E.round(3).T.to_string())
