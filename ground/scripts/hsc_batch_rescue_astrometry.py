#!/usr/bin/env python3
"""NaN-safe rescue astrometry solver for failed frames in the 16-target HSC batch.
Also flags non-sky frames (Dome Flat, FOCUSING, etc.) mislabeled as OBJECT in SMOKA."""
import warnings; warnings.filterwarnings("ignore")
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from photutils.detection import DAOStarFinder
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

ROOT = Path("/workspace/early-snia-ground")
BATCH = ROOT / "data" / "hsc_batch"
FRAMES_ROOT = ROOT / "data" / "hsc_batch_frames"

FILTER_TO_PS1 = {
    "HSC-g": "gMeanPSFMag", "HSC-r": "rMeanPSFMag", "HSC-r2": "rMeanPSFMag",
    "HSC-i": "iMeanPSFMag", "HSC-i2": "iMeanPSFMag", "HSC-z": "zMeanPSFMag",
    "HSC-Y": "yMeanPSFMag", "EB-gri": "rMeanPSFMag",
}


def trim_oscan_safe(data, hdr):
    strips = []
    valid_strips = []
    for ch in range(1, 5):
        x1, x2 = int(hdr[f"T_EFMN{ch}1"]) - 1, int(hdr[f"T_EFMX{ch}1"])
        y1, y2 = int(hdr[f"T_EFMN{ch}2"]) - 1, int(hdr[f"T_EFMX{ch}2"])
        ox1, ox2 = int(hdr[f"T_OSMN{ch}1"]) - 1, int(hdr[f"T_OSMX{ch}1"])
        sec = data[y1:y2, x1:x2].astype(np.float64)
        osec = data[y1:y2, ox1:ox2].astype(np.float64)
        if np.isfinite(sec).mean() < 0.2:
            # Dead amplifier (e.g. DET-ID 33 ch)
            strips.append(np.zeros_like(sec))
            valid_strips.append(np.zeros(sec.shape, dtype=bool))
            continue
        oscan = np.nanmedian(osec, axis=1, keepdims=True)
        oscan = np.where(np.isfinite(oscan), oscan, np.nanmedian(osec))
        sub = (sec - oscan) * float(hdr.get(f"T_GAIN{ch}", 3.0))
        med = float(np.nanmedian(sub))
        sub = sub - med
        v = np.isfinite(sub)
        sub = np.where(v, sub, 0.0)
        strips.append(sub)
        valid_strips.append(v)
    return np.hstack(strips), np.hstack(valid_strips)


def rescue_one(row_dict):
    sn_id = row_dict["sn_id"]
    fid = row_dict["ccd_fid"]
    ra_sn = row_dict["ra_deg"]
    dec_sn = row_dict["dec_deg"]
    fp = FRAMES_ROOT / sn_id / f"{fid}.fits"
    if not fp.exists():
        return {**row_dict, "status": "missing"}

    with fits.open(fp) as hdul:
        data, hdr = hdul[0].data, hdul[0].header
    obj = str(hdr.get("OBJECT", "")).strip()
    exptime = float(hdr.get("EXPTIME", np.nan))
    mjd = float(hdr.get("MJD", np.nan))
    det_id = int(hdr.get("DET-ID", -1))
    hdr_filt = str(hdr.get("FILTER01", row_dict.get("filter", ""))).strip()
    row_dict["object_hdr"] = obj

    if any(k in obj.upper() for k in ["DOME", "FLAT", "BIAS", "DARK", "FOCUS"]):
        return {**row_dict, "status": f"non_sky({obj})", "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt}

    img, valid = trim_oscan_safe(data, hdr)
    ny, nx = img.shape
    fin = img[valid]
    if len(fin) < 10000:
        return {**row_dict, "status": "dead_ccd", "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt}
    sig = float(1.4826 * np.median(np.abs(fin - np.median(fin))))
    if sig <= 0 or not np.isfinite(sig):
        return {**row_dict, "status": "bad_sig", "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt}

    # Try DAOStarFinder at multiple FWHM/thresholds
    xd_all, yd_all = None, None
    for fwhm, thr in [(4.5, 6.0), (6.0, 5.0), (3.5, 5.0), (8.0, 4.5)]:
        tbl = DAOStarFinder(fwhm=fwhm, threshold=thr * sig)(img, mask=~valid)
        if tbl is not None and len(tbl) >= 15:
            tbl = tbl[(tbl["peak"] < 350000) & (tbl["xcentroid"] > 20) & (tbl["xcentroid"] < nx - 20) &
                      (tbl["ycentroid"] > 20) & (tbl["ycentroid"] < ny - 20)]
            if len(tbl) >= 15:
                tbl.sort("flux", reverse=True)
                xd_all = np.array(tbl["xcentroid"])[:600]
                yd_all = np.array(tbl["ycentroid"])[:600]
                break
    if xd_all is None or len(xd_all) < 12:
        return {**row_dict, "status": "few_det_rescue", "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt}

    ps1 = pd.read_csv(BATCH / sn_id / "ps1_dr2.csv")
    mag_col = FILTER_TO_PS1.get(hdr_filt, "rMeanPSFMag")
    if mag_col not in ps1.columns:
        mag_col = "rMeanPSFMag"
    mags = ps1[mag_col].values.copy()
    bad_m = (mags <= 0) | (~np.isfinite(mags))
    if "rMeanPSFMag" in ps1.columns:
        mags[bad_m] = ps1["rMeanPSFMag"].values[bad_m]
    ps1_valid = ps1[(mags > 10.0) & (mags <= 22.5)].copy()
    ps1_valid["_mag"] = mags[(mags > 10.0) & (mags <= 22.5)]
    ps1_bright = ps1_valid[ps1_valid["_mag"] <= 21.8].reset_index(drop=True)

    w = WCS(hdr)
    naxis1_raw = int(hdr.get("NAXIS1", 2144))
    y0_off = int(hdr["T_EFMN12"]) - 1
    x_scale = float(nx) / float(naxis1_raw)

    xr, yr = w.all_world2pix(ps1_bright["raMean"].values, ps1_bright["decMean"].values, 0)
    xc, yc = xr * x_scale, yr - y0_off
    m = (xc > -1500) & (xc < nx + 1500) & (yc > -1500) & (yc < ny + 1500)
    xc, yc = xc[m], yc[m]
    ra_b, dec_b = ps1_bright["raMean"].values[m], ps1_bright["decMean"].values[m]
    mag_b = ps1_bright["_mag"].values[m]
    if len(xc) > 160:
        ord_b = np.argsort(mag_b)[:160]
        xc, yc, ra_b, dec_b = xc[ord_b], yc[ord_b], ra_b[ord_b], dec_b[ord_b]

    xd, yd = xd_all[:100], yd_all[:100]
    def get_vecs(x, y):
        ii, jj = np.triu_indices(len(x), k=1)
        vx, vy = x[jj] - x[ii], y[jj] - y[ii]
        L = np.hypot(vx, vy)
        ok = (L > 50.0) & (L < 900.0)
        return ii[ok], jj[ok], vx[ok], vy[ok]

    di, dj, dvx, dvy = get_vecs(xd, yd)
    ci, cj, cvx, cvy = get_vecs(xc, yc)
    cand_offs = [(0.0, 0.0)]
    if len(di) >= 5 and len(ci) >= 5:
        vtree = cKDTree(np.column_stack([cvx, cvy]))
        vx_l, vy_l = [], []
        for sign in [1.0, -1.0]:
            hits = vtree.query_ball_point(np.column_stack([sign * dvx, sign * dvy]), r=50.0)
            for k, hlist in enumerate(hits):
                if not hlist: continue
                p_i = di[k] if sign > 0 else dj[k]
                for h in hlist:
                    c_i = ci[h]
                    vx_l.append(xd[p_i] - xc[c_i])
                    vy_l.append(yd[p_i] - yc[c_i])
        if len(vx_l) >= 6:
            vxa, vya = np.array(vx_l), np.array(vy_l)
            okv = (np.abs(vxa) < 1600) & (np.abs(vya) < 1600)
            vxa, vya = vxa[okv], vya[okv]
            if len(vxa) >= 6:
                H, xe, ye = np.histogram2d(vxa, vya, bins=80, range=[[-1600, 1600], [-1600, 1600]])
                Hs = gaussian_filter(H, 1.3)
                for fi in np.argsort(Hs.ravel())[::-1][:30]:
                    bi, bj = np.unravel_index(fi, Hs.shape)
                    cand_offs.append((0.5 * (xe[bi] + xe[bi + 1]), 0.5 * (ye[bj] + ye[bj + 1])))

    tree_all = cKDTree(np.column_stack([xd_all, yd_all]))
    xi_b = (ra_b - ra_sn) * np.cos(np.deg2rad(dec_sn)) * 3600.0
    eta_b = (dec_b - dec_sn) * 3600.0
    ra_all, dec_all = ps1_valid["raMean"].values, ps1_valid["decMean"].values
    xrd, yrd = w.all_world2pix(ra_all, dec_all, 0)
    xcd, ycd = xrd * x_scale, yrd - y0_off

    best = None
    for dx0, dy0 in cand_offs:
        dist, idx = tree_all.query(np.column_stack([xc + dx0, yc + dy0]), distance_upper_bound=70.0)
        mt = dist < 70.0
        if mt.sum() < 8:
            continue
        xm, ym = xd_all[idx[mt]], yd_all[idx[mt]]
        A = np.column_stack([np.ones(mt.sum()), xi_b[mt], eta_b[mt]])
        cx, _, _, _ = np.linalg.lstsq(A, xm, rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, ym, rcond=None)
        scale = np.sqrt(abs(cx[1] * cy[2] - cx[2] * cy[1]))
        if not (4.8 < scale < 7.2):
            continue

        md = (xcd + dx0 > -300) & (xcd + dx0 < nx + 300) & (ycd + dy0 > -300) & (ycd + dy0 < ny + 300)
        ra_d, dec_d = ra_all[md], dec_all[md]
        xi_d = (ra_d - ra_sn) * np.cos(np.deg2rad(dec_sn)) * 3600.0
        eta_d = (dec_d - dec_sn) * 3600.0
        xp = cx[0] + cx[1] * xi_d + cx[2] * eta_d
        yp = cy[0] + cy[1] * xi_d + cy[2] * eta_d

        ok_s2 = True
        for rad in [40.0, 15.0, 5.0, 2.0, 1.2]:
            d2, i2 = tree_all.query(np.column_stack([xp, yp]), distance_upper_bound=rad)
            mt2 = d2 < rad
            if mt2.sum() < 10:
                ok_s2 = False
                break
            xm2, ym2 = xd_all[i2[mt2]], yd_all[i2[mt2]]
            u, v = xi_d[mt2], eta_d[mt2]
            A2 = np.column_stack([np.ones_like(u), u, v, u * u, u * v, v * v])
            cx2, _, _, _ = np.linalg.lstsq(A2, xm2, rcond=None)
            cy2, _, _, _ = np.linalg.lstsq(A2, ym2, rcond=None)
            A_all = np.column_stack([np.ones_like(xi_d), xi_d, eta_d, xi_d**2, xi_d * eta_d, eta_d**2])
            xp, yp = A_all @ cx2, A_all @ cy2
        if ok_s2:
            rms = float(np.sqrt(np.mean((xm2 - A2 @ cx2)**2 + (ym2 - A2 @ cy2)**2)))
            if rms < 0.85 and (best is None or mt2.sum() > best["n_match"]):
                xsn, ysn = float(cx2[0]), float(cy2[0])
                margin = min(xsn, nx - xsn, ysn, ny - ysn)
                # Also check if SN lands on dead amp!
                sn_on_valid = bool(0 <= int(round(ysn)) < ny and 0 <= int(round(xsn)) < nx and valid[int(round(ysn)), int(round(xsn))])
                best = {
                    **row_dict,
                    "status": "ok" if sn_on_valid else "sn_on_dead_amp",
                    "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt, "sky_sig": sig,
                    "n_match": int(mt2.sum()), "rms_px": rms, "rms_arcsec": rms * 0.168,
                    "x_sn": xsn, "y_sn": ysn, "margin_px": float(margin),
                    "dx0": float(dx0), "dy0": float(dy0),
                    "cx0": cx2[0], "cx1": cx2[1], "cx2": cx2[2], "cx3": cx2[3], "cx4": cx2[4], "cx5": cx2[5],
                    "cy0": cy2[0], "cy1": cy2[1], "cy2": cy2[2], "cy3": cy2[3], "cy4": cy2[4], "cy5": cy2[5],
                }
                if mt2.sum() >= 45:
                    break
    return best if best is not None else {**row_dict, "status": "failed_rescue", "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "filter": hdr_filt}


def main():
    t0 = time.time()
    summ = pd.read_csv(ROOT / "results" / "hsc_batch_summary.csv").set_index("sn_id")
    df = pd.read_csv(BATCH / "all_astrometry_solutions.csv")
    todo = df[df["status"] != "ok"].copy()
    print(f"Rescuing {len(todo)} frames...", flush=True)

    jobs = []
    for idx, r in todo.iterrows():
        d = r.to_dict()
        d["ra_deg"] = float(summ.loc[r["sn_id"], "ra_deg"])
        d["dec_deg"] = float(summ.loc[r["sn_id"], "dec_deg"])
        d["_idx"] = idx
        jobs.append(d)

    with ProcessPoolExecutor(max_workers=8) as ex:
        res_list = list(ex.map(rescue_one, jobs))

    for res in res_list:
        idx = res.pop("_idx")
        res.pop("ra_deg", None)
        res.pop("dec_deg", None)
        for k, v in res.items():
            if k not in df.columns:
                df[k] = pd.Series([None] * len(df), dtype=object)
            df.loc[idx, k] = v

    df.to_csv(BATCH / "all_astrometry_solutions.csv", index=False)
    for sid, grp in df.groupby("sn_id"):
        grp.to_csv(BATCH / sid / "astrometry_solutions.csv", index=False)

    dt = time.time() - t0
    ok = df[df["status"] == "ok"]
    print(f"Rescue done in {dt:.1f} s: total solved = {len(ok)}/{len(df)} (median RMS = {ok['rms_arcsec'].median():.4f}\")")
    print("\nPer-target summary after rescue:")
    for sid in summ.index:
        g = df[df["sn_id"] == sid]
        g_ok = g[g["status"] == "ok"]
        sci_ok = g_ok[g_ok["role"] == "science"]
        tmp_ok = g_ok[g_ok["role"] == "template"]
        sci_tot = (g["role"] == "science").sum()
        tmp_tot = (g["role"] == "template").sum()
        bad_st = g[g["status"] != "ok"]["status"].value_counts().to_dict()
        print(f"  {sid:10s} | sci={len(sci_ok)}/{sci_tot} | tmpl={len(tmp_ok)}/{tmp_tot} | non_ok={bad_st}")


if __name__ == "__main__":
    main()
