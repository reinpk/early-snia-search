#!/usr/bin/env python3
"""Fallback astrometry solver for the 24 frames that failed pass 1."""
import warnings; warnings.filterwarnings("ignore")
import os, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from photutils.detection import DAOStarFinder
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

RA_SN, DEC_SN = 185.183833, 47.663331
FITS_DIR = "/workspace/early-snia-ground/data/hsc_2023agm/fits"
PS1_ALL = pd.read_csv("/workspace/early-snia-ground/data/hsc_2023agm/ps1_astrom_dense.csv")
PS1_BRIGHT = PS1_ALL[PS1_ALL["rMeanPSFMag"] <= 21.5].copy().reset_index(drop=True)

def trim_oscan(data, hdr):
    strips = []
    for ch in range(1, 5):
        x1, x2 = int(hdr[f"T_EFMN{ch}1"]) - 1, int(hdr[f"T_EFMX{ch}1"])
        y1, y2 = int(hdr[f"T_EFMN{ch}2"]) - 1, int(hdr[f"T_EFMX{ch}2"])
        ox1, ox2 = int(hdr[f"T_OSMN{ch}1"]) - 1, int(hdr[f"T_OSMX{ch}1"])
        oscan = np.median(data[y1:y2, ox1:ox2], axis=1, keepdims=True)
        sub = (data[y1:y2, x1:x2].astype(np.float64) - oscan) * float(hdr.get(f"T_GAIN{ch}", 3.0))
        sub -= np.median(sub)
        strips.append(sub)
    return np.hstack(strips)

def solve_fallback(fid):
    fp = os.path.join(FITS_DIR, f"{fid}.fits")
    with fits.open(fp) as hdul:
        data, hdr = hdul[0].data, hdul[0].header
    img = trim_oscan(data, hdr)
    exptime = float(hdr.get("EXPTIME", 60.0))
    mjd = float(hdr.get("MJD", np.nan))
    det_id = int(hdr.get("DET-ID", -1))
    sig = 1.4826 * np.median(np.abs(img))

    # Try fwhm=4.5 and fwhm=6.5 with DAOStarFinder
    xd_all, yd_all = None, None
    for fwhm, thr in [(4.5, 6.0), (6.0, 5.0)]:
        tbl = DAOStarFinder(fwhm=fwhm, threshold=thr * sig)(img)
        if tbl is not None and len(tbl) >= 20:
            tbl = tbl[tbl["peak"] < 350000]
            tbl.sort("flux", reverse=True)
            xd_all = np.array(tbl["xcentroid"])[:600]
            yd_all = np.array(tbl["ycentroid"])[:600]
            break
    if xd_all is None or len(xd_all) < 15:
        return None

    w = WCS(hdr)
    y0_off = int(hdr["T_EFMN12"]) - 1
    xr, yr = w.all_world2pix(PS1_BRIGHT["raMean"].values, PS1_BRIGHT["decMean"].values, 0)
    xc, yc = xr * (2048.0 / 2144.0), yr - y0_off
    m = (xc > -1500) & (xc < 3550) & (yc > -1500) & (yc < 5680)
    xc, yc = xc[m], yc[m]
    ra_b, dec_b = PS1_BRIGHT["raMean"].values[m], PS1_BRIGHT["decMean"].values[m]
    rmag_b = PS1_BRIGHT["rMeanPSFMag"].values[m]
    if len(xc) > 150:
        ord_b = np.argsort(rmag_b)[:150]
        xc, yc, ra_b, dec_b = xc[ord_b], yc[ord_b], ra_b[ord_b], dec_b[ord_b]

    xd, yd = xd_all[:90], yd_all[:90]
    def get_vecs(x, y):
        ii, jj = np.triu_indices(len(x), k=1)
        vx, vy = x[jj] - x[ii], y[jj] - y[ii]
        L = np.hypot(vx, vy)
        ok = (L > 60.0) & (L < 750.0)
        return ii[ok], jj[ok], vx[ok], vy[ok]

    di, dj, dvx, dvy = get_vecs(xd, yd)
    ci, cj, cvx, cvy = get_vecs(xc, yc)
    if len(di) < 5 or len(ci) < 5:
        return None

    vtree = cKDTree(np.column_stack([cvx, cvy]))
    votes_x, votes_y = [], []
    for sign in [1.0, -1.0]:
        hits = vtree.query_ball_point(np.column_stack([sign * dvx, sign * dvy]), r=45.0)
        for k, hlist in enumerate(hits):
            if not hlist: continue
            p_i = di[k] if sign > 0 else dj[k]
            for h in hlist:
                c_i = ci[h]
                votes_x.append(xd[p_i] - xc[c_i])
                votes_y.append(yd[p_i] - yc[c_i])
    if len(votes_x) < 10:
        return None
    votes_x, votes_y = np.array(votes_x), np.array(votes_y)
    okv = (np.abs(votes_x) < 1400) & (np.abs(votes_y) < 1400)
    votes_x, votes_y = votes_x[okv], votes_y[okv]
    if len(votes_x) < 10:
        return None

    H, xe, ye = np.histogram2d(votes_x, votes_y, bins=70, range=[[-1400, 1400], [-1400, 1400]])
    Hs = gaussian_filter(H, 1.3)
    flat_idx = np.argsort(Hs.ravel())[::-1][:25]

    tree_all = cKDTree(np.column_stack([xd_all, yd_all]))
    xi_b = (ra_b - RA_SN) * np.cos(np.deg2rad(DEC_SN)) * 3600.0
    eta_b = (dec_b - DEC_SN) * 3600.0
    xrd, yrd = w.all_world2pix(PS1_ALL["raMean"].values, PS1_ALL["decMean"].values, 0)
    xcd, ycd = xrd * (2048.0 / 2144.0), yrd - y0_off

    best = None
    for fi in flat_idx:
        bi, bj = np.unravel_index(fi, Hs.shape)
        dx0, dy0 = 0.5 * (xe[bi] + xe[bi + 1]), 0.5 * (ye[bj] + ye[bj + 1])
        dist, idx = tree_all.query(np.column_stack([xc + dx0, yc + dy0]), distance_upper_bound=65.0)
        mt = dist < 65.0
        if mt.sum() < 8: continue
        xm, ym = xd_all[idx[mt]], yd_all[idx[mt]]
        A = np.column_stack([np.ones(mt.sum()), xi_b[mt], eta_b[mt]])
        cx, _, _, _ = np.linalg.lstsq(A, xm, rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, ym, rcond=None)
        scale = np.sqrt(abs(cx[1] * cy[2] - cx[2] * cy[1]))
        if not (4.8 < scale < 7.2): continue

        md = (xcd + dx0 > -300) & (xcd + dx0 < 2350) & (ycd + dy0 > -300) & (ycd + dy0 < 4480)
        ra_d, dec_d = PS1_ALL["raMean"].values[md], PS1_ALL["decMean"].values[md]
        xi_d = (ra_d - RA_SN) * np.cos(np.deg2rad(DEC_SN)) * 3600.0
        eta_d = (dec_d - DEC_SN) * 3600.0
        xp = cx[0] + cx[1] * xi_d + cx[2] * eta_d
        yp = cy[0] + cy[1] * xi_d + cy[2] * eta_d
        ok_s2 = True
        for rad in [35.0, 12.0, 4.0, 2.0, 1.2]:
            d2, i2 = tree_all.query(np.column_stack([xp, yp]), distance_upper_bound=rad)
            mt2 = d2 < rad
            if mt2.sum() < 12:
                ok_s2 = False; break
            xm2, ym2 = xd_all[i2[mt2]], yd_all[i2[mt2]]
            u, v = xi_d[mt2], eta_d[mt2]
            A2 = np.column_stack([np.ones_like(u), u, v, u * u, u * v, v * v])
            cx2, _, _, _ = np.linalg.lstsq(A2, xm2, rcond=None)
            cy2, _, _, _ = np.linalg.lstsq(A2, ym2, rcond=None)
            A_all = np.column_stack([np.ones_like(xi_d), xi_d, eta_d, xi_d**2, xi_d * eta_d, eta_d**2])
            xp, yp = A_all @ cx2, A_all @ cy2
        if ok_s2:
            rms = float(np.sqrt(np.mean((xm2 - A2 @ cx2)**2 + (ym2 - A2 @ cy2)**2)))
            if rms < 0.75 and (best is None or mt2.sum() > best["n_match"]):
                xsn, ysn = float(cx2[0]), float(cy2[0])
                margin = min(xsn, 2048.0 - xsn, ysn, 4176.0 - ysn)
                best = {
                    "ccd_fid": fid, "status": "ok", "det_id": det_id,
                    "mjd": mjd, "exptime_s": exptime, "sky_sig": float(sig),
                    "n_match": int(mt2.sum()), "rms_px": rms, "rms_arcsec": rms * 0.168,
                    "x_sn": xsn, "y_sn": ysn, "margin_px": float(margin),
                    "dx0": float(dx0), "dy0": float(dy0),
                    "cx0": cx2[0], "cx1": cx2[1], "cx2": cx2[2], "cx3": cx2[3], "cx4": cx2[4], "cx5": cx2[5],
                    "cy0": cy2[0], "cy1": cy2[1], "cy2": cy2[2], "cy3": cy2[3], "cy4": cy2[4], "cy5": cy2[5],
                }
                if mt2.sum() >= 50: break
    return best

def main():
    df = pd.read_csv("/workspace/early-snia-ground/data/hsc_2023agm/astrometry_solutions.csv")
    failed = df[df["status"] != "ok"]["ccd_fid"].tolist()
    print(f"Running fallback solver on {len(failed)} failed frames...")
    with ProcessPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(solve_fallback, failed))
    rescued = 0
    for r in res:
        if r is not None:
            idx = df.index[df["ccd_fid"] == r["ccd_fid"]][0]
            for k, v in r.items():
                df.loc[idx, k] = v
            rescued += 1
    df.to_csv("/workspace/early-snia-ground/data/hsc_2023agm/astrometry_solutions.csv", index=False)
    ok = df[df["status"] == "ok"]
    on_chip = ok[ok["margin_px"] >= 20]
    print(f"Rescued {rescued}/{len(failed)}! Total solved={len(ok)}/103, on_chip(margin>=20px)={len(on_chip)}")
    print("On-chip by role/date/exptime:")
    print(on_chip.groupby(["role", "date", "exptime_s"]).size())

if __name__ == "__main__":
    main()
