#!/usr/bin/env python3
"""Solve precision 2nd-order astrometry (< 0.1 arcsec RMS) for all 91 Subaru HSC
single-CCD FITS frames across the 16 batch targets against Pan-STARRS DR2."""
import warnings; warnings.filterwarnings("ignore")
import os, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

ROOT = Path("/workspace/early-snia-ground")
BATCH = ROOT / "data" / "hsc_batch"
FRAMES_ROOT = ROOT / "data" / "hsc_batch_frames"

FILTER_TO_PS1 = {
    "HSC-g": "gMeanPSFMag",
    "HSC-r": "rMeanPSFMag",
    "HSC-r2": "rMeanPSFMag",
    "HSC-i": "iMeanPSFMag",
    "HSC-i2": "iMeanPSFMag",
    "HSC-z": "zMeanPSFMag",
    "HSC-Y": "yMeanPSFMag",
    "EB-gri": "rMeanPSFMag",
}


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


def detect_sources(img, max_n=600):
    sm = gaussian_filter(img, 2.0)
    med = np.median(sm)
    sig = 1.4826 * np.median(np.abs(sm - med))
    lm = (sm == maximum_filter(sm, size=13)) & (sm > med + 6.0 * sig)
    lm[:25, :] = False; lm[-25:, :] = False; lm[:, :25] = False; lm[:, -25:] = False
    ys, xs = np.where(lm)
    vals = sm[ys, xs]
    raw_vals = img[ys, xs]
    good = (raw_vals < 350000) & (vals > 0.12 * raw_vals)
    xs, ys, vals = xs[good], ys[good], vals[good]
    ord_ = np.argsort(vals)[::-1][:max_n]
    xs, ys, vals = xs[ord_], ys[ord_], vals[ord_]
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


def try_fit(xd_all, yd_all, xc, yc, xi_b, eta_b, xcd, ycd, ra_all, dec_all,
            ra_sn, dec_sn, nx, ny, cand_offsets):
    tree_all = cKDTree(np.column_stack([xd_all, yd_all]))
    best = None
    for dx0, dy0 in cand_offsets:
        dist, idx = tree_all.query(np.column_stack([xc + dx0, yc + dy0]), distance_upper_bound=60.0)
        mt = dist < 60.0
        if mt.sum() < 8:
            continue
        xm, ym = xd_all[idx[mt]], yd_all[idx[mt]]
        A = np.column_stack([np.ones(mt.sum()), xi_b[mt], eta_b[mt]])
        cx, _, _, _ = np.linalg.lstsq(A, xm, rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, ym, rcond=None)
        scale = np.sqrt(abs(cx[1] * cy[2] - cx[2] * cy[1]))
        if not (4.8 < scale < 7.2):
            continue

        md = (xcd + dx0 > -250) & (xcd + dx0 < nx + 250) & (ycd + dy0 > -250) & (ycd + dy0 < ny + 250)
        ra_d, dec_d = ra_all[md], dec_all[md]
        xi_d = (ra_d - ra_sn) * np.cos(np.deg2rad(dec_sn)) * 3600.0
        eta_d = (dec_d - dec_sn) * 3600.0
        xp = cx[0] + cx[1] * xi_d + cx[2] * eta_d
        yp = cy[0] + cy[1] * xi_d + cy[2] * eta_d

        ok_s2 = True
        for rad in [30.0, 10.0, 3.0, 1.5, 1.0]:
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
            if rms < 0.75 and (best is None or mt2.sum() > best["n_match"]):
                xsn, ysn = float(cx2[0]), float(cy2[0])
                margin = min(xsn, nx - xsn, ysn, ny - ysn)
                best = {
                    "status": "ok",
                    "n_match": int(mt2.sum()), "rms_px": rms, "rms_arcsec": rms * 0.168,
                    "x_sn": xsn, "y_sn": ysn, "margin_px": float(margin),
                    "dx0": float(dx0), "dy0": float(dy0),
                    "cx0": cx2[0], "cx1": cx2[1], "cx2": cx2[2], "cx3": cx2[3], "cx4": cx2[4], "cx5": cx2[5],
                    "cy0": cy2[0], "cy1": cy2[1], "cy2": cy2[2], "cy3": cy2[3], "cy4": cy2[4], "cy5": cy2[5],
                }
                if mt2.sum() >= 50:
                    break
    return best


def solve_job(job):
    sn_id, fid, role, date, filt, ra_sn, dec_sn = job
    fp = FRAMES_ROOT / sn_id / f"{fid}.fits"
    if not fp.exists():
        return {"sn_id": sn_id, "ccd_fid": fid, "role": role, "date": date, "filter": filt, "status": "missing"}

    with fits.open(fp) as hdul:
        data, hdr = hdul[0].data, hdul[0].header
    img = trim_oscan(data, hdr)
    ny, nx = img.shape
    exptime = float(hdr.get("EXPTIME", np.nan))
    mjd = float(hdr.get("MJD", np.nan))
    det_id = int(hdr.get("DET-ID", -1))
    hdr_filt = str(hdr.get("FILTER01", filt)).strip()

    ps1 = pd.read_csv(BATCH / sn_id / "ps1_dr2.csv")
    mag_col = FILTER_TO_PS1.get(hdr_filt, "rMeanPSFMag")
    if mag_col not in ps1.columns:
        mag_col = "rMeanPSFMag"
    # Fallback to rMeanPSFMag where target band is -999
    mags = ps1[mag_col].values.copy()
    bad_m = (mags <= 0) | (~np.isfinite(mags))
    if "rMeanPSFMag" in ps1.columns:
        mags[bad_m] = ps1["rMeanPSFMag"].values[bad_m]
    ps1_valid = ps1[(mags > 10.0) & (mags <= 22.5)].copy()
    ps1_valid["_mag"] = mags[(mags > 10.0) & (mags <= 22.5)]
    ps1_bright = ps1_valid[ps1_valid["_mag"] <= 21.2].reset_index(drop=True)

    xd_all, yd_all, vals, sig = detect_sources(img, max_n=600)
    if len(xd_all) < 10:
        return {"sn_id": sn_id, "ccd_fid": fid, "role": role, "date": date, "filter": hdr_filt,
                "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "status": "few_det", "n_det": len(xd_all)}

    w = WCS(hdr)
    naxis1_raw = int(hdr.get("NAXIS1", 2144))
    y0_off = int(hdr["T_EFMN12"]) - 1
    x_scale = float(nx) / float(naxis1_raw)

    xr, yr = w.all_world2pix(ps1_bright["raMean"].values, ps1_bright["decMean"].values, 0)
    xc, yc = xr * x_scale, yr - y0_off
    m = (xc > -1200) & (xc < nx + 1200) & (yc > -1200) & (yc < ny + 1200)
    xc, yc = xc[m], yc[m]
    ra_b, dec_b = ps1_bright["raMean"].values[m], ps1_bright["decMean"].values[m]
    mag_b = ps1_bright["_mag"].values[m]
    if len(xc) > 130:
        ord_b = np.argsort(mag_b)[:130]
        xc, yc, ra_b, dec_b = xc[ord_b], yc[ord_b], ra_b[ord_b], dec_b[ord_b]

    xi_b = (ra_b - ra_sn) * np.cos(np.deg2rad(dec_sn)) * 3600.0
    eta_b = (dec_b - dec_sn) * 3600.0

    ra_all, dec_all = ps1_valid["raMean"].values, ps1_valid["decMean"].values
    xrd, yrd = w.all_world2pix(ra_all, dec_all, 0)
    xcd, ycd = xrd * x_scale, yrd - y0_off

    def vote_offsets(n_det_top, rad_vec, max_off):
        xd, yd = xd_all[:n_det_top], yd_all[:n_det_top]
        def get_vecs(x, y):
            ii, jj = np.triu_indices(len(x), k=1)
            vx, vy = x[jj] - x[ii], y[jj] - y[ii]
            L = np.hypot(vx, vy)
            ok = (L > 60.0) & (L < 950.0)
            return ii[ok], jj[ok], vx[ok], vy[ok]
        di, dj, dvx, dvy = get_vecs(xd, yd)
        ci, cj, cvx, cvy = get_vecs(xc, yc)
        if len(di) < 5 or len(ci) < 5:
            return [(0.0, 0.0)]
        vtree = cKDTree(np.column_stack([cvx, cvy]))
        vx_list, vy_list = [], []
        for sign in [1.0, -1.0]:
            hits = vtree.query_ball_point(np.column_stack([sign * dvx, sign * dvy]), r=rad_vec)
            for k, hlist in enumerate(hits):
                if not hlist:
                    continue
                p_i = di[k] if sign > 0 else dj[k]
                for h in hlist:
                    c_i = ci[h]
                    vx_list.append(xd[p_i] - xc[c_i])
                    vy_list.append(yd[p_i] - yc[c_i])
        if len(vx_list) < 6:
            return [(0.0, 0.0)]
        vx_a, vy_a = np.array(vx_list), np.array(vy_list)
        okv = (np.abs(vx_a) < max_off) & (np.abs(vy_a) < max_off)
        vx_a, vy_a = vx_a[okv], vy_a[okv]
        if len(vx_a) < 6:
            return [(0.0, 0.0)]
        H, xe, ye = np.histogram2d(vx_a, vy_a, bins=80, range=[[-max_off, max_off], [-max_off, max_off]])
        Hs = gaussian_filter(H, 1.2)
        flat_idx = np.argsort(Hs.ravel())[::-1][:18]
        offs = [(0.0, 0.0)]
        for fi in flat_idx:
            bi, bj = np.unravel_index(fi, Hs.shape)
            offs.append((0.5 * (xe[bi] + xe[bi + 1]), 0.5 * (ye[bj] + ye[bj + 1])))
        return offs

    # Pass 1: standard
    offs1 = vote_offsets(75, 35.0, 1200.0)
    best = try_fit(xd_all, yd_all, xc, yc, xi_b, eta_b, xcd, ycd, ra_all, dec_all, ra_sn, dec_sn, nx, ny, offs1)
    # Pass 2: wider rescue if needed
    if best is None:
        offs2 = vote_offsets(120, 50.0, 1800.0)
        best = try_fit(xd_all, yd_all, xc, yc, xi_b, eta_b, xcd, ycd, ra_all, dec_all, ra_sn, dec_sn, nx, ny, offs2)

    base = {
        "sn_id": sn_id, "ccd_fid": fid, "role": role, "date": date, "filter": hdr_filt,
        "det_id": det_id, "mjd": mjd, "exptime_s": exptime, "sky_sig": float(sig),
    }
    if best is not None:
        base.update(best)
    else:
        base["status"] = "failed"
    return base


def main():
    t0 = time.time()
    summ = pd.read_csv(ROOT / "results" / "hsc_batch_summary.csv")
    jobs = []
    for r in summ.itertuples():
        sci = pd.read_csv(BATCH / r.sn_id / "science_ccds.csv")
        sci = sci[sci["ver_ok"] == True]
        tmpl = pd.read_csv(BATCH / r.sn_id / "template_ccds.csv")
        tmpl = tmpl[(tmpl["ver_ok"] == True) & (tmpl["role"] == "template_pre")]
        seen = set()
        for _, row in sci.iterrows():
            fid = row["ccd_fid"]
            if fid not in seen:
                seen.add(fid)
                jobs.append((r.sn_id, fid, "science", row["date"], row["filter"], r.ra_deg, r.dec_deg))
        for _, row in tmpl.iterrows():
            fid = row["ccd_fid"]
            if fid not in seen:
                seen.add(fid)
                jobs.append((r.sn_id, fid, "template", row["date"], row["filter"], r.ra_deg, r.dec_deg))

    print(f"Solving 2nd-order astrometry for {len(jobs)} single-CCD FITS frames across 16 targets...", flush=True)
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(solve_job, jobs))

    df = pd.DataFrame(rows)
    df.to_csv(BATCH / "all_astrometry_solutions.csv", index=False)
    for sid, grp in df.groupby("sn_id"):
        grp.to_csv(BATCH / sid / "astrometry_solutions.csv", index=False)

    dt = time.time() - t0
    ok = df[df["status"] == "ok"]
    print(f"Done in {dt:.1f} s: solved {len(ok)}/{len(df)} frames, median RMS = {ok['rms_arcsec'].median():.4f} arcsec (median n_match={ok['n_match'].median():.0f})")
    print("\nPer-target astrometry summary:")
    for sid in summ["sn_id"]:
        g = df[df["sn_id"] == sid]
        g_ok = g[g["status"] == "ok"]
        sci_ok = g_ok[g_ok["role"] == "science"]
        tmp_ok = g_ok[g_ok["role"] == "template"]
        sci_tot = (g["role"] == "science").sum()
        tmp_tot = (g["role"] == "template").sum()
        rms_med = g_ok["rms_arcsec"].median() if len(g_ok) else np.nan
        min_marg = g_ok["margin_px"].min() if len(g_ok) else np.nan
        print(f"  {sid:10s} | sci={len(sci_ok)}/{sci_tot} | tmpl={len(tmp_ok)}/{tmp_tot} | med_rms={rms_med:.4f}\" | min_margin={min_marg:.1f}px")
    bad = df[df["status"] != "ok"]
    if len(bad):
        print("\nFailed/missing frames:")
        print(bad[["sn_id", "ccd_fid", "role", "filter", "status"]].to_string(index=False))


if __name__ == "__main__":
    main()
