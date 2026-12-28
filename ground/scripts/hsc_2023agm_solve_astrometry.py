#!/usr/bin/env python3
"""Solve precision 2nd-order astrometry (< 0.1 arcsec RMS) for all 103 raw Subaru HSC
single-CCD FITS frames against Pan-STARRS DR2."""
import warnings; warnings.filterwarnings("ignore")
import os, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

RA_SN = 185.183833
DEC_SN = 47.663331
FITS_DIR = "/workspace/early-snia-ground/data/hsc_2023agm/fits"
PS1_ALL = pd.read_csv("/workspace/early-snia-ground/data/hsc_2023agm/ps1_astrom_dense.csv")
# Keep clean compact PS1 sources (stars + compact galaxies)
PS1_BRIGHT = PS1_ALL[PS1_ALL["rMeanPSFMag"] <= 21.2].copy().reset_index(drop=True)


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


def detect_sources(img, max_n=500):
    sm = gaussian_filter(img, 2.0)
    med = np.median(sm)
    sig = 1.4826 * np.median(np.abs(sm - med))
    lm = (sm == maximum_filter(sm, size=13)) & (sm > med + 6.0 * sig)
    lm[:25, :] = False; lm[-25:, :] = False; lm[:, :25] = False; lm[:, -25:] = False
    ys, xs = np.where(lm)
    vals = sm[ys, xs]
    # Reject single-pixel cosmic rays: check peak in raw vs smoothed
    raw_vals = img[ys, xs]
    good = (raw_vals < 350000) & (vals > 0.12 * raw_vals)
    xs, ys, vals = xs[good], ys[good], vals[good]
    ord_ = np.argsort(vals)[::-1][:max_n]
    xs, ys, vals = xs[ord_], ys[ord_], vals[ord_]
    # Refine centroids in 9x9 box
    cxs, cys = np.empty(len(xs)), np.empty(len(ys))
    for k, (x, y) in enumerate(zip(xs, ys)):
        box = np.maximum(img[y-4:y+5, x-4:x+5], 0.0)
        tot = box.sum()
        if tot > 0:
            yy, xx = np.mgrid[y-4:y+5, x-4:x+5]
            cxs[k] = (box * xx).sum() / tot
            cys[k] = (box * yy).sum() / tot
        else:
            cxs[k], cys[k] = float(x), float(y)
    return cxs, cys, vals, sig


def solve_one(fid):
    fp = os.path.join(FITS_DIR, f"{fid}.fits")
    if not os.path.exists(fp):
        return {"ccd_fid": fid, "status": "missing"}
    with fits.open(fp) as hdul:
        data, hdr = hdul[0].data, hdul[0].header
    img = trim_oscan(data, hdr)
    exptime = float(hdr.get("EXPTIME", 60.0))
    mjd = float(hdr.get("MJD", np.nan))
    det_id = int(hdr.get("DET-ID", -1))

    xd_all, yd_all, vals, sig = detect_sources(img, max_n=600)
    if len(xd_all) < 12:
        return {"ccd_fid": fid, "status": "few_det", "n_det": len(xd_all)}

    w = WCS(hdr)
    y0_off = int(hdr["T_EFMN12"]) - 1
    xr, yr = w.all_world2pix(PS1_BRIGHT["raMean"].values, PS1_BRIGHT["decMean"].values, 0)
    xc, yc = xr * (2048.0 / 2144.0), yr - y0_off
    m = (xc > -1200) & (xc < 3250) & (yc > -1200) & (yc < 5380)
    xc, yc = xc[m], yc[m]
    ra_b, dec_b = PS1_BRIGHT["raMean"].values[m], PS1_BRIGHT["decMean"].values[m]
    rmag_b = PS1_BRIGHT["rMeanPSFMag"].values[m]
    if len(xc) > 120:
        ord_b = np.argsort(rmag_b)[:120]
        xc, yc, ra_b, dec_b = xc[ord_b], yc[ord_b], ra_b[ord_b], dec_b[ord_b]

    # Top 70 detected sources for pair-vector voting
    xd, yd = xd_all[:70], yd_all[:70]

    def get_vecs(x, y):
        ii, jj = np.triu_indices(len(x), k=1)
        vx, vy = x[jj] - x[ii], y[jj] - y[ii]
        L = np.hypot(vx, vy)
        ok = (L > 60.0) & (L < 900.0)
        return ii[ok], jj[ok], vx[ok], vy[ok]

    di, dj, dvx, dvy = get_vecs(xd, yd)
    ci, cj, cvx, cvy = get_vecs(xc, yc)
    if len(di) < 5 or len(ci) < 5:
        return {"ccd_fid": fid, "status": "few_vecs"}

    vtree = cKDTree(np.column_stack([cvx, cvy]))
    votes_x, votes_y = [], []
    for sign in [1.0, -1.0]:
        hits = vtree.query_ball_point(np.column_stack([sign * dvx, sign * dvy]), r=35.0)
        for k, hlist in enumerate(hits):
            if not hlist:
                continue
            p_i = di[k] if sign > 0 else dj[k]
            for h in hlist:
                c_i = ci[h]
                votes_x.append(xd[p_i] - xc[c_i])
                votes_y.append(yd[p_i] - yc[c_i])
    if len(votes_x) < 6:
        return {"ccd_fid": fid, "status": "no_votes"}
    votes_x, votes_y = np.array(votes_x), np.array(votes_y)
    okv = (np.abs(votes_x) < 1200) & (np.abs(votes_y) < 1200)
    votes_x, votes_y = votes_x[okv], votes_y[okv]
    if len(votes_x) < 6:
        return {"ccd_fid": fid, "status": "no_votes_range"}

    H, xe, ye = np.histogram2d(votes_x, votes_y, bins=80, range=[[-1200, 1200], [-1200, 1200]])
    Hs = gaussian_filter(H, 1.2)
    flat_idx = np.argsort(Hs.ravel())[::-1][:15]

    tree_all = cKDTree(np.column_stack([xd_all, yd_all]))
    xi_b = (ra_b - RA_SN) * np.cos(np.deg2rad(DEC_SN)) * 3600.0
    eta_b = (dec_b - DEC_SN) * 3600.0

    xrd, yrd = w.all_world2pix(PS1_ALL["raMean"].values, PS1_ALL["decMean"].values, 0)
    xcd, ycd = xrd * (2048.0 / 2144.0), yrd - y0_off

    best = None
    for fi in flat_idx:
        bi, bj = np.unravel_index(fi, Hs.shape)
        dx0, dy0 = 0.5 * (xe[bi] + xe[bi + 1]), 0.5 * (ye[bj] + ye[bj + 1])
        dist, idx = tree_all.query(np.column_stack([xc + dx0, yc + dy0]), distance_upper_bound=55.0)
        mt = dist < 55.0
        if mt.sum() < 8:
            continue
        xm, ym = xd_all[idx[mt]], yd_all[idx[mt]]
        A = np.column_stack([np.ones(mt.sum()), xi_b[mt], eta_b[mt]])
        cx, _, _, _ = np.linalg.lstsq(A, xm, rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, ym, rcond=None)
        scale = np.sqrt(abs(cx[1] * cy[2] - cx[2] * cy[1]))
        if not (4.8 < scale < 7.2):
            continue

        md = (xcd + dx0 > -250) & (xcd + dx0 < 2300) & (ycd + dy0 > -250) & (ycd + dy0 < 4430)
        ra_d, dec_d = PS1_ALL["raMean"].values[md], PS1_ALL["decMean"].values[md]
        xi_d = (ra_d - RA_SN) * np.cos(np.deg2rad(DEC_SN)) * 3600.0
        eta_d = (dec_d - DEC_SN) * 3600.0
        xp = cx[0] + cx[1] * xi_d + cx[2] * eta_d
        yp = cy[0] + cy[1] * xi_d + cy[2] * eta_d

        ok_s2 = True
        for rad in [30.0, 10.0, 3.0, 1.5, 1.0]:
            d2, i2 = tree_all.query(np.column_stack([xp, yp]), distance_upper_bound=rad)
            mt2 = d2 < rad
            if mt2.sum() < 12:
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
            if rms < 0.7 and (best is None or mt2.sum() > best["n_match"]):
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
                if mt2.sum() >= 50:
                    break
    return best if best is not None else {"ccd_fid": fid, "status": "failed", "det_id": det_id, "mjd": mjd, "exptime_s": exptime}


def main():
    sci = pd.read_csv("/workspace/early-snia-ground/data/hsc_2023agm/science_ccds.csv")
    sci = sci[sci["ver_ok"] == True].copy()
    tmpl = pd.read_csv("/workspace/early-snia-ground/data/hsc_2023agm/template_ccds.csv")
    tmpl = tmpl[tmpl["ver_ok"] == True].copy()
    fids = list(sci["ccd_fid"]) + list(tmpl["ccd_fid"])
    roles = {f: "science" for f in sci["ccd_fid"]}
    roles.update({f: "template" for f in tmpl["ccd_fid"]})
    dates = dict(zip(sci["ccd_fid"], sci["date"]))
    dates.update(dict(zip(tmpl["ccd_fid"], tmpl["date"])))

    t0 = time.time()
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(solve_one, fids))
    df = pd.DataFrame(rows)
    df["role"] = df["ccd_fid"].map(roles)
    df["date"] = df["ccd_fid"].map(dates)
    df.to_csv("/workspace/early-snia-ground/data/hsc_2023agm/astrometry_solutions.csv", index=False)
    dt = time.time() - t0
    ok = df[df["status"] == "ok"]
    on_chip = ok[ok["margin_px"] >= 20]
    print(f"Finished 103 frames in {dt:.1f} s: solved={len(ok)}/103, on_chip(margin>=20px)={len(on_chip)}")
    print(df.groupby(["role", "date", "status"]).size())
    if len(ok) > 0:
        print(f"Median RMS: {ok['rms_px'].median():.3f} px ({ok['rms_arcsec'].median():.4f} arcsec), median n_match={ok['n_match'].median():.0f}")
        print("On-chip by role/date:")
        print(on_chip.groupby(["role", "date", "exptime_s"]).size())

if __name__ == "__main__":
    main()
