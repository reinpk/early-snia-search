#!/usr/bin/env python3
"""Step 4b: K2 systematics correction, detection tests, Kp and M_V estimates.

For each on-pixel TPF:
 1. Build 1x1 and 3x3 aperture fluxes (local background median subtracted), from 10_extract_lc.
 2. Decorrelate K2 roll systematics: fit flux = sum_k a_k * dx^k + b_k * dy^k (k=1..3)
    + c * dx * dy on a baseline window, where dx, dy are POS_CORR1/2 relative to
    their median. Apply the fit to all cadences and subtract.
    Baseline window = cadences before discovery - 3 d if >= 2 d of data exist there;
    otherwise the last 30% of the campaign (late decline), flagged.
 3. Also compute a 1-day rolling-median high-pass version (removes slow drift).
 4. Bin to 6 h and 12 h (median).
 5. Baseline scatter -> 5-sigma limits. Detection = >= 3 consecutive 6-h bins > 5 sigma
    within [disc - 20 d, disc + 40 d].
 6. First light estimate t_fl: first 6-h bin of the detected rise that exceeds 3 sigma
    (only if detected and pre-rise baseline exists).
 7. Kp = 25.3 - 2.5 log10(flux_e_s) for positive SN flux; M_V ~ Kp - DM - A_V(MW),
    A_V = 3.1 * E(B-V)_SFD (IRSA). Kp treated as approximate V.
Outputs: lc/<sn>_<target>_corr.csv, kepler_k2_lc_metrics.csv, plots/corr_<sn>.png
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FC = ROOT / "fits_cache"
LC = ROOT / "lc"
PL = ROOT / "plots"

cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv").set_index("sn_id")
S = pd.read_csv(ROOT / "lc_extract_summary.csv")
dust = pd.read_csv(ROOT / "mw_dust_irsa.csv").set_index("sn_id")
BAD = 1 | 2 | 4 | 8 | 32 | 32768


def bin_lc(t, y, width):
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if len(t) == 0:
        return np.array([]), np.array([]), np.array([])
    k = np.floor((t - t.min()) / width).astype(int)
    tb, fb, nb = [], [], []
    for kk in np.unique(k):
        m = k == kk
        if m.sum() < 3:
            continue
        tb.append(np.mean(t[m]))
        fb.append(np.median(y[m]))
        nb.append(m.sum())
    return np.array(tb), np.array(fb), np.array(nb)


def design(dx, dy):
    cols = [np.ones_like(dx)]
    for k in (1, 2, 3):
        cols += [dx ** k, dy ** k]
    cols.append(dx * dy)
    return np.vstack(cols).T


def robust_sigma(y):
    y = y[np.isfinite(y)]
    if len(y) < 3:
        return np.nan
    return 1.4826 * np.median(np.abs(y - np.median(y)))


rows = []
for r in S.itertuples():
    sn = cat.loc[r.sn_id]
    z = float(sn.z) if np.isfinite(sn.z) else 0.0
    dm = float(sn.dist_mod)
    ebv = float(dust.loc[r.sn_id, "ebv_sfd"])
    av = 3.1 * ebv
    d = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_lc.csv")
    with fits.open(FC / r.filename) as hd:
        p1 = np.asarray(hd[1].data["POS_CORR1"], dtype=float)
        p2 = np.asarray(hd[1].data["POS_CORR2"], dtype=float)
    d["dx"] = p1 - np.nanmedian(p1)
    d["dy"] = p2 - np.nanmedian(p2)
    use = d.good & np.isfinite(d.dx) & np.isfinite(d.dy)
    disc = float(sn.disc_mjd)
    base = use & (d.mjd < disc - 3.0)
    base_kind = "pre-discovery (t < disc-3d)"
    if base.sum() and (d.mjd[base].max() - d.mjd[base].min()) >= 2.0:
        # use only the first half of the pre-discovery baseline so that an early rise
        # before disc-3 d does not enter the baseline fit
        half = 0.5 * (d.mjd[base].min() + min(d.mjd[base].max(), disc - 3.0))
        if ((base & (d.mjd <= half)).sum() > 50) and (half - d.mjd[base].min() >= 2.0):
            base = base & (d.mjd <= half)
            base_kind = "pre-discovery, first half"
    if (d.mjd[base].max() - d.mjd[base].min() if base.sum() else 0) < 2.0:
        tcut = d.mjd[use].min() + 0.7 * (d.mjd[use].max() - d.mjd[use].min())
        base = use & (d.mjd > tcut)
        base_kind = "late campaign (last 30%)"
    out = d[["mjd", "good", "flux_1x1", "flux_3x3", "dx", "dy"]].copy()
    res = dict(sn_id=r.sn_id, target_id=r.target_id, z=z, dist_mpc=float(sn.dist_mpc), dist_mod=dm,
               ebv_mw=ebv, av_mw=av, disc_mjd=disc, baseline_kind=base_kind,
               baseline_mjd_min=float(d.mjd[base].min()), baseline_mjd_max=float(d.mjd[base].max()),
               campaign_mjd_min=float(d.mjd[use].min()), campaign_mjd_max=float(d.mjd[use].max()))
    for ap in ("1x1", "3x3"):
        y = d[f"flux_{ap}"].values.astype(float)
        fitm = base & np.isfinite(y)
        X = design(d.dx.values, d.dy.values)
        coef, *_ = np.linalg.lstsq(X[fitm.values], y[fitm.values], rcond=None)
        model = X @ coef
        # keep baseline level: subtract only the varying part
        model = model - np.nanmedian(model[fitm.values])
        yc = y - model
        yc[~use.values] = np.nan
        b0 = np.nanmedian(yc[fitm.values])
        yc = yc - b0
        out[f"corr_{ap}"] = yc
        tb6, fb6, nb6 = bin_lc(d.mjd.values, yc, 0.25)
        tb12, fb12, nb12 = bin_lc(d.mjd.values, yc, 0.5)
        inbase = (tb6 >= d.mjd[base].min()) & (tb6 <= d.mjd[base].max())
        sig6 = robust_sigma(fb6[inbase])
        sig30 = robust_sigma(yc[fitm.values])
        # detection scan
        win = (tb6 >= disc - 20) & (tb6 <= disc + 40)
        det = False
        t_det = np.nan
        above = fb6 > 5 * sig6
        for i in range(len(fb6) - 2):
            if win[i] and above[i] and above[i + 1] and above[i + 2]:
                det = True
                t_det = tb6[i]
                break
        t_fl = np.nan
        if det and base_kind.startswith("pre"):
            # walk back from first 5-sigma bin to last bin below 3 sigma
            i0 = np.where(tb6 == t_det)[0][0]
            j = i0
            while j > 0 and fb6[j - 1] > 3 * sig6:
                j -= 1
            t_fl = tb6[j]
        # peak in window
        if win.sum():
            ipk = np.nanargmax(np.where(win, fb6, np.nan))
            peak = fb6[ipk]
            t_peak = tb6[ipk]
        else:
            peak, t_peak = np.nan, np.nan
        res[f"sig6h_{ap}"] = sig6
        res[f"sig30m_{ap}"] = sig30
        res[f"lim5sig_6h_{ap}"] = 5 * sig6
        res[f"peak_6h_{ap}"] = peak
        res[f"t_peak_{ap}"] = t_peak
        res[f"peak_snr_6h_{ap}"] = peak / sig6 if sig6 else np.nan
        res[f"detected_{ap}"] = det
        res[f"t_first_5sig_{ap}"] = t_det
        res[f"t_fl_est_{ap}"] = t_fl
        for tag, f in (("peak", peak), ("lim5sig_6h", 5 * sig6)):
            if np.isfinite(f) and f > 0:
                kp = 25.3 - 2.5 * np.log10(f)
                res[f"kp_{tag}_{ap}"] = kp
                res[f"Mv_{tag}_{ap}"] = kp - dm - av
            else:
                res[f"kp_{tag}_{ap}"] = np.nan
                res[f"Mv_{tag}_{ap}"] = np.nan
        pd.DataFrame(dict(mjd=tb6, flux=fb6, n=nb6)).to_csv(LC / f"{r.sn_id}_{r.target_id}_{ap}_6h.csv", index=False)
        pd.DataFrame(dict(mjd=tb12, flux=fb12, n=nb12)).to_csv(LC / f"{r.sn_id}_{r.target_id}_{ap}_12h.csv", index=False)
    out.to_csv(LC / f"{r.sn_id}_{r.target_id}_corr.csv", index=False)
    rows.append(res)
    print(f"{r.sn_id} {r.target_id}: base={base_kind} sig6(3x3)={res['sig6h_3x3']:.1f} peak6(3x3)={res['peak_6h_3x3']:.1f} "
          f"SNR={res['peak_snr_6h_3x3']:.1f} det3x3={res['detected_3x3']} det1x1={res['detected_1x1']} "
          f"tfl3x3={res['t_fl_est_3x3']:.2f}", flush=True)

M = pd.DataFrame(rows)
M.to_csv(ROOT / "kepler_k2_lc_metrics.csv", index=False)

for sid, g in M.groupby("sn_id"):
    fig, axes = plt.subplots(len(g), 1, figsize=(11, 3.4 * len(g)), squeeze=False)
    for ax, r in zip(axes[:, 0], g.itertuples()):
        c = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_corr.csv")
        b6 = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_3x3_6h.csv")
        b1 = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_1x1_6h.csv")
        ax.plot(c.mjd, c.corr_3x3, ".", ms=1.5, color="0.7", label="3x3 corrected, 30 min")
        ax.plot(b6.mjd, b6.flux, "o", ms=3, color="C3", label="3x3 corrected, 6 h")
        ax.plot(b1.mjd, b1.flux, "s", ms=2.5, color="C0", label="1x1 corrected, 6 h")
        ax.axvline(r.disc_mjd, color="k", ls="--", lw=1, label="discovery")
        ax.axhline(0, color="k", lw=0.5)
        ax.axhline(r.lim5sig_6h_3x3, color="C3", lw=0.6, ls=":")
        lo, hi = np.nanpercentile(b6.flux, [1, 99.5])
        pad = 0.3 * (hi - lo + 1)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_title(f"{sid}  EPIC {r.target_id}  baseline: {r.baseline_kind}")
        ax.set_xlabel("MJD")
        ax.set_ylabel("SN flux (e-/s)")
        ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(PL / f"corr_{sid}.png", dpi=110)
    plt.close(fig)
print("done", flush=True)
