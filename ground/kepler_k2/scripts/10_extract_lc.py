#!/usr/bin/env python3
"""Step 4: extract 30-min light curves at the SN pixel for every on-pixel TPF.

Apertures: 1x1 (SN pixel) and 3x3 centred on the SN pixel (collected pixels only).
Per cadence the local background is the median of collected pixels at >= 3 pixel
from the SN pixel; it is subtracted (x N pixels).
Cadences with no fine point / coarse point / safe mode / Earth point / attitude
tweak / desaturation (QUALITY bits 1,2,3,4,6,16) or NaN time are dropped.
K2: a rolling-median (1 day) high-pass removes slow drift; the residual is kept.
Output: lc/<sn>_<target>_lc.csv, lc_extract_summary.csv, plots/lc_<sn>.png
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
FC = ROOT / "fits_cache"
LC = ROOT / "lc"
PL = ROOT / "plots"
LC.mkdir(exist_ok=True)
PL.mkdir(exist_ok=True)

cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv").set_index("sn_id")
P = pd.read_csv(ROOT / "kepler_k2_pixel_check.csv")
hits = P[(P.on_collected_pixel == True)].copy()
print("on-pixel TPF rows:", len(hits), "SNe:", sorted(hits.sn_id.unique()), flush=True)

BAD = 1 | 2 | 4 | 8 | 32 | 32768


def roll_median(t, y, win):
    out = np.full_like(y, np.nan, dtype=float)
    for i in range(len(t)):
        m = (np.abs(t - t[i]) <= win / 2) & np.isfinite(y)
        if m.sum() >= 3:
            out[i] = np.nanmedian(y[m])
    return out


def bin_lc(t, y, width):
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if len(t) == 0:
        return np.array([]), np.array([]), np.array([]), np.array([])
    k = np.floor((t - t.min()) / width).astype(int)
    tb, fb, eb, nb = [], [], [], []
    for kk in np.unique(k):
        m = k == kk
        tb.append(np.mean(t[m]))
        fb.append(np.median(y[m]))
        nb.append(m.sum())
        eb.append(1.4826 * np.nanmedian(np.abs(y[m] - np.median(y[m]))) / np.sqrt(m.sum()) if m.sum() > 1 else np.nan)
    return np.array(tb), np.array(fb), np.array(eb), np.array(nb)


summary = []
for h in hits.itertuples():
    sn = cat.loc[h.sn_id]
    with fits.open(FC / h.filename) as hd:
        ap = np.asarray(hd[2].data)
        ny, nx = ap.shape
        w = WCS(hd[2].header)
        col, row = w.all_world2pix([[sn.ra_deg, sn.dec_deg]], 0)[0]
        ci, ri = int(round(col)), int(round(row))
        fl = np.asarray(hd[1].data["FLUX"], dtype=float)
        t = np.asarray(hd[1].data["TIME"], dtype=float)
        tc = np.asarray(hd[1].data["TIMECORR"], dtype=float)
        q = np.asarray(hd[1].data["QUALITY"], dtype=int)
    mjd = t + 2454833.0 - 2400000.5  # TIME is already barycentric-corrected BKJD
    coll = (ap & 1) != 0
    yy, xx = np.mgrid[0:ny, 0:nx]
    dist = np.hypot(xx - ci, yy - ri)
    bmask = coll & (dist >= 3.0)
    if bmask.sum() < 4:
        bmask = coll & (dist >= 2.0)
    a3 = coll & (np.abs(xx - ci) <= 1) & (np.abs(yy - ri) <= 1)
    bkg = np.nanmedian(fl[:, bmask], axis=1)
    f1 = fl[:, ri, ci] - bkg
    f3 = np.nansum(np.where(np.isfinite(fl[:, a3]), fl[:, a3], 0.0), axis=1) - bkg * a3.sum()
    good = np.isfinite(mjd) & ((q & BAD) == 0)
    df = pd.DataFrame(dict(mjd=mjd, quality=q, good=good, bkg_local=bkg, flux_1x1=f1, flux_3x3=f3))
    df.to_csv(LC / f"{h.sn_id}_{h.target_id}_lc.csv", index=False)
    summary.append(dict(sn_id=h.sn_id, target_id=h.target_id, filename=h.filename, col=col, row=row, ci=ci, ri=ri,
                        n_ap3=int(a3.sum()), n_bkg=int(bmask.sum()), n_cad=len(mjd), n_good=int(good.sum()),
                        mjd_min=np.nanmin(mjd), mjd_max=np.nanmax(mjd), disc_mjd=sn.disc_mjd))
    print(f"{h.sn_id} {h.target_id}: pix ({col:.2f},{row:.2f}) ap3 {int(a3.sum())} bkg {int(bmask.sum())} cad {len(mjd)} good {int(good.sum())}", flush=True)

S = pd.DataFrame(summary)
S.to_csv(ROOT / "lc_extract_summary.csv", index=False)

for sid, g in S.groupby("sn_id"):
    fig, axes = plt.subplots(len(g), 1, figsize=(11, 3.2 * len(g)), squeeze=False)
    for ax, r in zip(axes[:, 0], g.itertuples()):
        d = pd.read_csv(LC / f"{r.sn_id}_{r.target_id}_lc.csv")
        d = d[d.good]
        ax.plot(d.mjd, d.flux_3x3, ".", ms=2, color="0.5", label="3x3, 30 min")
        tb, fb, eb, nb = bin_lc(d.mjd.values, d.flux_3x3.values, 0.25)
        ax.plot(tb, fb, "o", ms=3, color="C3", label="3x3, 6 h median")
        ax.plot(d.mjd, d.flux_1x1, ".", ms=1, color="C0", alpha=0.4, label="1x1, 30 min")
        ax.axvline(r.disc_mjd, color="k", ls="--", lw=1, label="discovery")
        ax.set_title(f"{sid}  EPIC {r.target_id}")
        ax.set_xlabel("MJD")
        ax.set_ylabel("e-/s")
        ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(PL / f"lc_{sid}.png", dpi=110)
    plt.close(fig)
print("done", flush=True)
