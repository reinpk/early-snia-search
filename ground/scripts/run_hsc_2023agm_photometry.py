#!/usr/bin/env python3
"""Publication-grade forced PSF difference photometry, PSF matching, local flux
verification, rolling time-bin stacking, fireball t_fl fitting, and empirical
pre-explosion noise vetting for SN 2023agm (Subaru HSC-r2, Jan 14-17, 2023).
"""
import warnings; warnings.filterwarnings("ignore")
import time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("/workspace/early-snia-ground")
DATA = ROOT / "data" / "hsc_2023agm"
FITS_DIR = DATA / "fits"
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOT_DIR = RES / "plots"
LC_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# SN 2023agm parameters (matching snia_catalog_2020_2026.csv & run_decam_photometry.py)
RA_SN = 185.183833
DEC_SN = 47.663331
Z_SN = 0.063
DIST_MOD = 37.256587
AV_MW = 0.039698
EBV_MW = AV_MW / 3.1
A_R = 2.176 * EBV_MW      # 0.02787 mag (Schlafly & Finkbeiner 2011, R_V=3.1)
DV_R = -0.01              # Early blue SN Ia r -> V offset (consistent with ZTF/DECam)
DISC_MJD = 59967.634      # 2023-01-23.634 UT (ATLAS23beq / TNS)
EST_T_FL = 59962.634      # Phase 1 catalog proxy (disc_mjd - 5 d)

NPIX = 201
CENTER = 100.0
SCALE = 0.168  # arcsec/pixel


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


def eval_poly(c, xi, eta):
    return c[0] + c[1]*xi + c[2]*eta + c[3]*xi*xi + c[4]*xi*eta + c[5]*eta*eta


def measure_psf_and_zp(img, cx, cy, ps1_stars):
    """Measure median stellar FWHM (px) and AB zeropoint against PS1 DR2 r-band stars."""
    ny, nx = img.shape
    xi = (ps1_stars["raMean"].values - RA_SN) * np.cos(np.deg2rad(DEC_SN)) * 3600.0
    eta = (ps1_stars["decMean"].values - DEC_SN) * 3600.0
    xs = eval_poly(cx, xi, eta)
    ys = eval_poly(cy, xi, eta)
    in_b = (xs > 35) & (xs < nx - 35) & (ys > 35) & (ys < ny - 35)

    fwhms, zps = [], []
    for x, y, r_ps1, i_ps1 in zip(xs[in_b], ys[in_b], ps1_stars["rMeanPSFMag"].values[in_b], ps1_stars["iMeanPSFMag"].values[in_b]):
        ix, iy = int(round(x)), int(round(y))
        stamp = img[iy-25:iy+26, ix-25:ix+26]
        yy, xx = np.mgrid[iy-25:iy+26, ix-25:ix+26]
        rr = np.hypot(xx - x, yy - y)
        ann = stamp[(rr >= 16) & (rr <= 24)]
        bg = float(np.median(ann))
        sub = stamp - bg
        peak = float(np.max(sub[rr <= 4]))
        if peak < 400 or peak > 180000:
            continue
        in_core = sub[(rr <= 8) & (sub > 0.5 * peak)]
        if len(in_core) >= 3:
            fwhm_est = 2.0 * np.sqrt(len(in_core) / np.pi)
            if 2.0 < fwhm_est < 12.0:
                fwhms.append(fwhm_est)
        flux = float(np.sum(sub[rr <= 13.0]))
        if flux <= 800:
            continue
        r_hsc = r_ps1 + 0.002 + 0.015 * (r_ps1 - i_ps1)
        zps.append(r_hsc + 2.5 * np.log10(flux))

    if len(zps) < 3:
        return np.nan, np.nan, np.nan, 0
    zps = np.array(zps)
    med_zp = float(np.median(zps))
    mad_zp = float(1.4826 * np.median(np.abs(zps - med_zp)))
    good = zps[np.abs(zps - med_zp) <= max(0.15, 3.0 * mad_zp)]
    zp_final = float(np.median(good))
    zp_err = float(1.4826 * np.median(np.abs(good - zp_final)) / np.sqrt(len(good)))
    fwhm_med = float(np.median(fwhms)) if len(fwhms) >= 3 else 4.5
    return zp_final, zp_err, fwhm_med, len(good)


def match_psf(img1, fwhm1, img2, fwhm2):
    if abs(fwhm1 - fwhm2) < 0.25:
        return img1, img2, max(fwhm1, fwhm2)
    if fwhm1 < fwhm2:
        sig_k = np.sqrt(max(0.0, fwhm2**2 - fwhm1**2)) / 2.35482
        return gaussian_filter(img1, sig_k), img2, fwhm2
    else:
        sig_k = np.sqrt(max(0.0, fwhm1**2 - fwhm2**2)) / 2.35482
        return img1, gaussian_filter(img2, sig_k), fwhm1


def forced_moffat_flux(diff_ujy, x0, y0, fwhm_px, beta=3.0):
    ny, nx = diff_ujy.shape
    half = int(max(12, round(3.0 * fwhm_px)))
    ix, iy = int(round(x0)), int(round(y0))
    if ix < half or ix >= nx - half or iy < half or iy >= ny - half:
        return np.nan, np.nan
    stamp = diff_ujy[iy-half:iy+half+1, ix-half:ix+half+1]
    if np.isnan(stamp).sum() > 15:
        return np.nan, np.nan
    yy, xx = np.mgrid[iy-half:iy+half+1, ix-half:ix+half+1]
    rr = np.hypot(xx - x0, yy - y0)
    r_in = max(8.0, 2.0 * fwhm_px)
    r_out = max(12.0, 3.0 * fwhm_px)
    ann = stamp[(rr >= r_in) & (rr <= r_out)]
    bg = float(np.nanmedian(ann))
    sig_px = float(1.4826 * np.nanmedian(np.abs(ann - bg)))
    if not np.isfinite(sig_px) or sig_px <= 0:
        return np.nan, np.nan
    alpha = fwhm_px / (2.0 * np.sqrt(2.0 ** (1.0 / beta) - 1.0))
    psf = (1.0 + (rr / alpha) ** 2) ** (-beta)
    r_fit = max(6.0, 1.8 * fwhm_px)
    mask = np.isfinite(stamp) & (rr <= r_fit)
    psf_norm = psf / np.sum(psf[rr <= 13.0])
    p = psf_norm[mask]
    d = (stamp - bg)[mask]
    denom = float(np.sum(p * p))
    flux = float(np.sum(p * d) / denom)
    err = float(sig_px / np.sqrt(denom))
    return flux, err


def main():
    t0 = time.time()
    astrom = pd.read_csv(DATA / "astrometry_solutions.csv")
    astrom = astrom[(astrom["status"] == "ok") & (astrom["margin_px"] >= 20)].copy().reset_index(drop=True)
    ps1_phot = pd.read_csv(DATA / "ps1_refstars_wide.csv")

    gy, gx = np.mgrid[0:NPIX, 0:NPIX]
    xi_grid = -(gx - CENTER) * SCALE
    eta_grid = (gy - CENTER) * SCALE

    frames = []
    for _, r in astrom.iterrows():
        fid = r["ccd_fid"]
        fp = FITS_DIR / f"{fid}.fits"
        with fits.open(fp) as hdul:
            data, hdr = hdul[0].data, hdul[0].header
        img = trim_oscan(data, hdr)
        cx = [r[f"cx{i}"] for i in range(6)]
        cy = [r[f"cy{i}"] for i in range(6)]
        zp, zp_err, fwhm_px, n_zp = measure_psf_and_zp(img, cx, cy, ps1_phot)
        if not np.isfinite(zp) or n_zp < 3:
            continue
        ujy_per_e = 10.0 ** (0.4 * (23.9 - zp))
        x_in = eval_poly(cx, xi_grid, eta_grid)
        y_in = eval_poly(cy, xi_grid, eta_grid)
        cut = map_coordinates(img, [y_in, x_in], order=3, mode="constant", cval=np.nan) * ujy_per_e
        border = cut[np.hypot(gx - CENTER, gy - CENTER) > 65]
        bg = float(np.nanmedian(border))
        cut -= bg
        sky_sig_ujy = float(1.4826 * np.nanmedian(np.abs(border - np.nanmedian(border))))
        frames.append({
            "ccd_fid": fid, "role": r["role"], "date": r["date"],
            "mjd": float(r["mjd"]), "exptime_s": float(r["exptime_s"]),
            "det_id": int(r["det_id"]), "rms_arcsec": float(r["rms_arcsec"]),
            "zp_ab": zp, "zp_err": zp_err, "n_zp": n_zp,
            "fwhm_px": fwhm_px, "fwhm_arcsec": fwhm_px * SCALE,
            "sky_sig_ujy": sky_sig_ujy, "cut": cut,
        })

    sci_frames = [f for f in frames if f["role"] == "science"]
    tmp_frames = [f for f in frames if f["role"] == "template"]

    # Build deep 2020 HSC-r2 template
    good_tmp = [f for f in tmp_frames if f["fwhm_arcsec"] < 1.35 and np.isfinite(f["sky_sig_ujy"]) and f["sky_sig_ujy"] > 0]
    t_stack = np.stack([f["cut"] for f in good_tmp], axis=0)
    t_med = np.nanmedian(t_stack, axis=0)
    t_mad = 1.4826 * np.nanmedian(np.abs(t_stack - t_med[None, :, :]), axis=0)
    t_w = np.array([1.0 / (f["sky_sig_ujy"]**2) for f in good_tmp])[:, None, None]
    keep = np.isfinite(t_stack) & (np.abs(t_stack - t_med[None, :, :]) <= 3.5 * np.maximum(t_mad[None, :, :], 1e-4))
    template = np.sum(np.where(keep, t_stack * t_w, 0.0), axis=0) / np.maximum(np.sum(np.where(keep, t_w, 0.0), axis=0), 1e-12)
    tmpl_fwhm_px = float(np.median([f["fwhm_px"] for f in good_tmp]))

    # Local alignment & vignetting check using the host galaxy / field sources OUTSIDE r > 14 px of SN!
    # Mask excluding SN center (r <= 14 px) and outer border (r > 75 px), keeping bright template pixels
    rr_cen = np.hypot(gx - CENTER, gy - CENTER)
    t_sig = 1.4826 * np.median(np.abs(template - np.median(template)))
    ref_mask = (rr_cen > 14) & (rr_cen <= 75) & (template > 4.0 * t_sig)
    t_vec = template[ref_mask]
    t_norm = float(np.sum(t_vec * t_vec))

    clean_sci = []
    rejected = []
    for sf in sorted(sci_frames, key=lambda x: x["mjd"]):
        s_m, t_m, fwhm_eff = match_psf(sf["cut"], sf["fwhm_px"], template, tmpl_fwhm_px)
        s_vec = s_m[ref_mask]
        t_m_vec = t_m[ref_mask]
        valid = np.isfinite(s_vec) & np.isfinite(t_m_vec)
        if valid.sum() < 50:
            rejected.append((sf["ccd_fid"], sf["date"], "few_ref_px", 0.0, 0.0))
            continue
        # Pearson correlation and local flux scale ratio (science / template) on host + neighbor galaxy!
        sv, tv = s_vec[valid], t_m_vec[valid]
        corr = float(np.corrcoef(sv, tv)[0, 1])
        flux_scale = float(np.sum(sv * tv) / np.sum(tv * tv))
        min_corr = 0.90 if sf["exptime_s"] < 10 else 0.97
        if corr < min_corr or not (0.75 < flux_scale < 1.30):
            rejected.append((sf["ccd_fid"], sf["date"], f"align_or_vignette(corr={corr:.2f},scale={flux_scale:.2f})", corr, flux_scale))
            continue
        # Normalize local vignetting using host/neighbor scale factor (keeps photometry anchored to unvignetted 2020 template!)
        sf["local_corr"] = corr
        sf["local_scale"] = flux_scale
        sf["cut_corr"] = sf["cut"] / flux_scale
        clean_sci.append(sf)

    print(f"Local host/field vetting: kept {len(clean_sci)}/{len(sci_frames)} science frames, rejected {len(rejected)}.")
    for rj in rejected:
        print(f"  Rejected {rj[0]} ({rj[1]}): {rj[2]}")

    # Blank control positions across 201x201 cutout
    t_abs = np.abs(gaussian_filter(template, 1.5))
    ctrl_xy = []
    for y_c in range(25, 177, 14):
        for x_c in range(25, 177, 14):
            if np.hypot(x_c - CENTER, y_c - CENTER) < 16:
                continue
            if np.max(t_abs[y_c-6:y_c+7, x_c-6:x_c+7]) < 4.5 * t_sig:
                ctrl_xy.append((float(x_c), float(y_c)))

    # Empirical 2020 pre-explosion null trials (leave-one-out)
    pre_null_snrs = []
    for k, tf in enumerate(good_tmp):
        others = [good_tmp[j]["cut"] for j in range(len(good_tmp)) if j != k]
        loo_tmpl = np.nanmedian(np.stack(others, axis=0), axis=0)
        s_m, t_m, fwhm_eff = match_psf(tf["cut"], tf["fwhm_px"], loo_tmpl, tmpl_fwhm_px)
        diff = s_m - t_m
        f_sn, e_sn = forced_moffat_flux(diff, CENTER, CENTER, fwhm_eff)
        cz = []
        for cx0, cy0 in ctrl_xy[:50]:
            fc, ec = forced_moffat_flux(diff, cx0, cy0, fwhm_eff)
            if np.isfinite(fc) and np.isfinite(ec) and ec > 0:
                cz.append(fc / ec)
        k_c = float(max(1.0, 1.4826 * np.median(np.abs(cz)))) if len(cz) >= 10 else 1.0
        if np.isfinite(f_sn) and np.isfinite(e_sn) and e_sn > 0:
            pre_null_snrs.append(f_sn / (e_sn * k_c))
        for zval in cz:
            pre_null_snrs.append(zval / k_c)
    pre_null_snrs = np.array(pre_null_snrs)

    # Measure forced PSF difference photometry on clean science frames
    epoch_rows = []
    night_diffs = {}
    night_scis = {}
    for sf in clean_sci:
        s_m, t_m, fwhm_eff = match_psf(sf["cut_corr"], sf["fwhm_px"], template, tmpl_fwhm_px)
        diff = s_m - t_m
        f_sn, e_sn = forced_moffat_flux(diff, CENTER, CENTER, fwhm_eff)
        cz = []
        for cx0, cy0 in ctrl_xy:
            fc, ec = forced_moffat_flux(diff, cx0, cy0, fwhm_eff)
            if np.isfinite(fc) and np.isfinite(ec) and ec > 0:
                cz.append(fc / ec)
        k_ctrl = float(max(1.0, 1.4826 * np.median(np.abs(cz)))) if len(cz) >= 10 else 1.0
        e_emp = e_sn * k_ctrl
        snr = f_sn / e_emp if (np.isfinite(f_sn) and np.isfinite(e_emp) and e_emp > 0) else np.nan
        m_ab = 23.9 - 2.5 * np.log10(f_sn) if (np.isfinite(f_sn) and f_sn > 0) else np.nan
        m_lim3 = 23.9 - 2.5 * np.log10(3.0 * e_emp) if (np.isfinite(e_emp) and e_emp > 0) else np.nan
        M_V = (m_ab - A_R + DV_R - DIST_MOD) if np.isfinite(m_ab) else np.nan
        M_V_lim3 = (m_lim3 - A_R + DV_R - DIST_MOD) if np.isfinite(m_lim3) else np.nan
        epoch_rows.append({
            "ccd_fid": sf["ccd_fid"], "date": sf["date"], "mjd": sf["mjd"],
            "phase_disc_d": sf["mjd"] - DISC_MJD, "phase_est_fl_d": sf["mjd"] - EST_T_FL,
            "exptime_s": sf["exptime_s"], "fwhm_arcsec": sf["fwhm_arcsec"],
            "zp_ab": sf["zp_ab"], "local_corr": sf["local_corr"], "local_scale": sf["local_scale"],
            "rms_arcsec": sf["rms_arcsec"],
            "flux_ujy": f_sn, "err_ujy_raw": e_sn, "k_ctrl": k_ctrl, "err_ujy_emp": e_emp,
            "snr": snr, "mag_ab": m_ab, "mag_lim3": m_lim3, "M_V": M_V, "M_V_lim3": M_V_lim3,
        })
        if np.isfinite(e_emp) and e_emp > 0:
            night_diffs.setdefault(sf["date"], []).append((diff, 1.0 / (e_emp**2), fwhm_eff))
            night_scis.setdefault(sf["date"], []).append((sf["cut_corr"], 1.0 / (e_emp**2)))

    edf = pd.DataFrame(epoch_rows).sort_values("mjd").reset_index(drop=True)

    # Per-night sigma-clipped image stacks + empirical noise vetting
    stack_rows = []
    night_diff_stamps, night_sci_stamps = {}, {}
    for date in sorted(night_diffs.keys()):
        items = night_diffs[date]
        d_arr = np.stack([d for d, _, _ in items], axis=0)
        w_arr = np.array([w for _, w, _ in items])[:, None, None]
        d_med = np.nanmedian(d_arr, axis=0)
        d_mad = 1.4826 * np.nanmedian(np.abs(d_arr - d_med[None, :, :]), axis=0)
        if len(items) >= 4:
            kp = np.isfinite(d_arr) & (np.abs(d_arr - d_med[None, :, :]) <= 3.5 * np.maximum(d_mad[None, :, :], 1e-4))
        else:
            kp = np.isfinite(d_arr)
        dstack = np.sum(np.where(kp, d_arr * w_arr, 0.0), axis=0) / np.maximum(np.sum(np.where(kp, w_arr, 0.0), axis=0), 1e-12)
        fwhm_n = float(np.median([fw for _, _, fw in items]))
        night_diff_stamps[date] = dstack

        sitems = night_scis[date]
        swsum = sum(w for _, w in sitems)
        night_sci_stamps[date] = sum(s * w for s, w in sitems) / swsum

        f_img, e_img = forced_moffat_flux(dstack, CENTER, CENTER, fwhm_n)
        cz_img = []
        for cx0, cy0 in ctrl_xy:
            fc, ec = forced_moffat_flux(dstack, cx0, cy0, fwhm_n)
            if np.isfinite(fc) and np.isfinite(ec) and ec > 0:
                cz_img.append(fc / ec)
        k_img = float(max(1.0, 1.4826 * np.median(np.abs(cz_img)))) if len(cz_img) >= 10 else 1.0
        e_img_emp = e_img * k_img
        snr_img = f_img / e_img_emp
        ctrl_snrs = np.array(cz_img) / k_img

        g = edf[edf["date"] == date]
        w = 1.0 / (g["err_ujy_emp"].values ** 2)
        f_flx = float(np.sum(w * g["flux_ujy"].values) / np.sum(w))
        e_flx = float(1.0 / np.sqrt(np.sum(w)))
        f_scatter = float(np.std(g["flux_ujy"].values, ddof=1) / np.sqrt(len(g))) if len(g) > 1 else e_flx
        t_mean = float(np.average(g["mjd"].values, weights=w))

        # Total flux error includes empirical noise + 0.03 mag ZP systematic in quadrature only for reporting mag_err
        m_ab = 23.9 - 2.5 * np.log10(f_img) if f_img > 0 else np.nan
        m_lim3 = 23.9 - 2.5 * np.log10(3.0 * e_img_emp)
        M_V = (m_ab - A_R + DV_R - DIST_MOD) if np.isfinite(m_ab) else np.nan
        M_V_lim3 = m_lim3 - A_R + DV_R - DIST_MOD
        stack_rows.append({
            "bin_type": "night_image_stack", "bin_label": date, "n_exp": len(g),
            "total_exptime_s": float(g["exptime_s"].sum()),
            "mjd_mean": t_mean, "phase_disc_d": t_mean - DISC_MJD, "phase_est_fl_d": t_mean - EST_T_FL,
            "flux_ujy": f_img, "err_ujy_emp": e_img_emp, "snr": snr_img,
            "flux_epoch_mean_ujy": f_flx, "flux_epoch_sem_ujy": f_scatter,
            "mag_ab": m_ab, "mag_lim3": m_lim3, "M_V": M_V, "M_V_lim3": M_V_lim3,
            "p_ctrl_same_stack": float(np.mean(ctrl_snrs >= snr_img)),
            "p_pre_2020": float(np.mean(pre_null_snrs >= snr_img)),
        })

    nights_df = pd.DataFrame(stack_rows)

    # Fit fireball power law f(t) = A * (t - t_fl)^2 and free-index power law f(t) = A * (t - t_fl)^alpha!
    t_fit = nights_df["mjd_mean"].values
    f_fit = nights_df["flux_ujy"].values
    # Add 3% systematic ZP uncertainty in quadrature for realistic t_fl uncertainty
    e_fit = np.hypot(nights_df["err_ujy_emp"].values, 0.03 * f_fit)

    def fireball(t, A, t0):
        return A * np.maximum(t - t0, 0.0) ** 2

    def free_pl(t, A, t0, alpha):
        return A * np.maximum(t - t0, 0.0) ** alpha

    popt2, pcov2 = curve_fit(fireball, t_fit, f_fit, p0=[0.8, 59956.8], sigma=e_fit, absolute_sigma=True)
    t_fl_fb, t_fl_fb_err = float(popt2[1]), float(np.sqrt(pcov2[1, 1]))
    chi2_fb = float(np.sum(((f_fit - fireball(t_fit, *popt2)) / e_fit) ** 2))

    popt3, pcov3 = curve_fit(free_pl, t_fit, f_fit, p0=[1.0, 59956.8, 2.0], sigma=e_fit, absolute_sigma=True, bounds=([0, 59950, 0.5], [100, 59958.4, 4.0]))
    t_fl_pl, t_fl_pl_err, alpha_pl, alpha_err = float(popt3[1]), float(np.sqrt(pcov3[1, 1])), float(popt3[2]), float(np.sqrt(pcov3[2, 2]))

    print(f"\nFireball (alpha=2) fit: t_fl = MJD {t_fl_fb:.3f} +/- {t_fl_fb_err:.3f} (chi2 = {chi2_fb:.2f} for 2 dof)")
    print(f"Free power-law fit:     t_fl = MJD {t_fl_pl:.3f} +/- {t_fl_pl_err:.3f}, alpha = {alpha_pl:.2f} +/- {alpha_err:.2f}")

    # Add fitted rest-frame and observer-frame ages to epochs and stacks
    edf["age_obs_fb_d"] = edf["mjd"] - t_fl_fb
    edf["age_rest_fb_d"] = (edf["mjd"] - t_fl_fb) / (1.0 + Z_SN)
    nights_df["age_obs_fb_d"] = nights_df["mjd_mean"] - t_fl_fb
    nights_df["age_rest_fb_d"] = (nights_df["mjd_mean"] - t_fl_fb) / (1.0 + Z_SN)

    # Also build rolling 2h, 6h, 12h, 24h bins
    roll_rows = []
    for bh in [2.0, 6.0, 12.0, 24.0]:
        bw_d = bh / 24.0
        seen = set()
        for i in range(len(edf)):
            t_c = edf.loc[i, "mjd"]
            m = (edf["mjd"] >= t_c - 0.5 * bw_d) & (edf["mjd"] <= t_c + 0.5 * bw_d)
            idxs = tuple(edf.index[m].tolist())
            if len(idxs) < 2 or idxs in seen:
                continue
            seen.add(idxs)
            gg = edf.loc[list(idxs)]
            w = 1.0 / (gg["err_ujy_emp"].values ** 2)
            f_st = float(np.sum(w * gg["flux_ujy"].values) / np.sum(w))
            e_st = float(1.0 / np.sqrt(np.sum(w)))
            snr = f_st / e_st
            t_mean = float(np.average(gg["mjd"].values, weights=w))
            m_ab = 23.9 - 2.5 * np.log10(f_st) if f_st > 0 else np.nan
            m_lim3 = 23.9 - 2.5 * np.log10(3.0 * e_st)
            M_V = (m_ab - A_R + DV_R - DIST_MOD) if np.isfinite(m_ab) else np.nan
            M_V_lim3 = m_lim3 - A_R + DV_R - DIST_MOD
            roll_rows.append({
                "bin_type": f"rolling_{int(bh)}h", "bin_label": f"{int(bh)}h_mjd{t_mean:.3f}",
                "n_exp": len(idxs), "total_exptime_s": float(gg["exptime_s"].sum()),
                "mjd_mean": t_mean, "phase_disc_d": t_mean - DISC_MJD, "phase_est_fl_d": t_mean - EST_T_FL,
                "age_obs_fb_d": t_mean - t_fl_fb, "age_rest_fb_d": (t_mean - t_fl_fb) / (1.0 + Z_SN),
                "flux_ujy": f_st, "err_ujy_emp": e_st, "snr": snr,
                "mag_ab": m_ab, "mag_lim3": m_lim3, "M_V": M_V, "M_V_lim3": M_V_lim3,
                "p_pre_2020": float(np.mean(pre_null_snrs >= snr)),
            })

    all_stacks = pd.concat([nights_df, pd.DataFrame(roll_rows)], ignore_index=True)
    edf.to_csv(LC_DIR / "2023agm_hsc_epochs.csv", index=False)
    all_stacks.to_csv(LC_DIR / "2023agm_hsc_stacked.csv", index=False)
    nights_df.to_csv(RES / "hsc_2023agm_summary.csv", index=False)

    print("\n================ FINAL CLEAN PER-NIGHT SN 2023agm HSC-r2 RESULTS ================")
    pcols = ["bin_label","n_exp","total_exptime_s","mjd_mean","age_rest_fb_d","phase_disc_d","flux_ujy","err_ujy_emp","snr","mag_ab","mag_lim3","M_V","M_V_lim3","p_ctrl_same_stack","p_pre_2020"]
    print(nights_df[pcols].to_string(index=False))

    # Publication-grade diagnostic plot
    fig = plt.figure(figsize=(14, 9.8), dpi=160)
    gs = fig.add_gridspec(3, 5, height_ratios=[1.0, 1.0, 1.35], hspace=0.36, wspace=0.18)
    dates_ordered = sorted(night_diff_stamps.keys())
    sl = slice(60, 141)
    c_zoom = 40.0
    vmin_s, vmax_s = np.nanpercentile(template[sl, sl], [5, 99.2])

    ax0 = fig.add_subplot(gs[0, 0])
    ax0.imshow(template[sl, sl], origin="lower", cmap="gray_r", vmin=vmin_s, vmax=vmax_s)
    ax0.plot(c_zoom, c_zoom, "+", color="red", ms=10, mew=1.4)
    ax0.set_title(f"2020 Template\n({len(good_tmp)}x60s HSC-r2)", fontsize=9, fontweight="bold")
    ax0.set_xticks([]); ax0.set_yticks([])

    for idx_d, d in enumerate(dates_ordered[:4]):
        ax = fig.add_subplot(gs[0, idx_d + 1])
        ax.imshow(night_sci_stamps[d][sl, sl], origin="lower", cmap="gray_r", vmin=vmin_s, vmax=vmax_s)
        ax.plot(c_zoom, c_zoom, "+", color="red", ms=10, mew=1.4)
        nr = nights_df[nights_df["bin_label"] == d].iloc[0]
        ax.set_title(f"Science {d}\n({int(nr['n_exp'])} exp, {int(nr['total_exptime_s'])}s)", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])

    axh = fig.add_subplot(gs[1, 0])
    axh.hist(pre_null_snrs, bins=35, range=(-5, 5), density=True, color="#4c78a8", alpha=0.75, label="2020 null")
    xx_g = np.linspace(-5, 5, 200)
    axh.plot(xx_g, np.exp(-0.5*xx_g**2)/np.sqrt(2*np.pi), "k--", lw=1.2, label="N(0,1)")
    axh.set_xlim(-5, 16)
    axh.axvline(nights_df.iloc[0]["snr"], color="#e45756", lw=1.5, label=f"Jan 14 ({nights_df.iloc[0]['snr']:.1f}σ)")
    axh.set_title(f"2020 Null (N={len(pre_null_snrs)})", fontsize=9, fontweight="bold")
    axh.set_xlabel("Empirical SNR", fontsize=8)
    axh.legend(fontsize=7, loc="upper right")
    axh.tick_params(labelsize=7)

    for idx_d, d in enumerate(dates_ordered[:4]):
        ax = fig.add_subplot(gs[1, idx_d + 1])
        dimg = night_diff_stamps[d][sl, sl]
        dsig = 1.4826 * np.nanmedian(np.abs(dimg - np.nanmedian(dimg)))
        ax.imshow(dimg, origin="lower", cmap="RdBu_r", vmin=-4*dsig, vmax=4*dsig)
        ax.add_patch(plt.Circle((c_zoom, c_zoom), 7.0, fill=False, edgecolor="lime", lw=1.4))
        nr = nights_df[nights_df["bin_label"] == d].iloc[0]
        ax.set_title(f"Diff {d} (age {nr['age_rest_fb_d']:.2f} d)\nr={nr['mag_ab']:.2f}, M_V={nr['M_V']:.2f} ({nr['snr']:.1f}σ)", fontsize=8.5)
        ax.set_xticks([]); ax.set_yticks([])

    axlc = fig.add_subplot(gs[2, :])
    axlc.axhline(0.0, color="gray", lw=1.0, ls="--")
    axlc.errorbar(edf["mjd"], edf["flux_ujy"], yerr=edf["err_ujy_emp"], fmt="o", color="#7f7f7f", alpha=0.55, ms=4, elinewidth=0.8, label=f"Clean single-CCD HSC-r2 epochs ({len(edf)} frames)")
    axlc.errorbar(nights_df["mjd_mean"], nights_df["flux_ujy"], yerr=nights_df["err_ujy_emp"], fmt="s", color="#d62728", ms=7.5, elinewidth=1.8, capsize=3, zorder=5, label="Per-night PSF-matched stacks (image-level)")
    tt = np.linspace(t_fl_fb - 0.3, 59961.8, 300)
    axlc.plot(tt, fireball(tt, *popt2), "-", color="#2ca02c", lw=2.0, label=f"Fireball t² fit: t_fl = MJD {t_fl_fb:.2f} ± {t_fl_fb_err:.2f} (2023-01-13.04 UT)")
    m_at_M13 = -13.0 + DIST_MOD + A_R - DV_R
    f_at_M13 = 10.0 ** (0.4 * (23.9 - m_at_M13))
    axlc.axhline(f_at_M13, color="#1f77b4", lw=1.3, ls=":", label=f"M_V = -13 level (r = {m_at_M13:.2f}, {f_at_M13:.2f} µJy)")
    axlc.set_xlim(t_fl_fb - 0.4, 59961.8)
    axlc.set_xlabel("MJD (TNS discovery MJD 59967.634 = 2023-01-23.634 UT; HSC detections are 6.1–9.1 days pre-discovery)", fontsize=10)
    axlc.set_ylabel("Forced PSF Diff Flux (µJy)", fontsize=10)
    axlc.set_title("SN 2023agm (ZTF23aaaypty, z=0.063, d=282.7 Mpc, DM=37.26) — Unreported Subaru HSC-r2 Pre-Discovery Rise", fontsize=11, fontweight="bold")
    axlc.legend(loc="upper left", fontsize=8.5, framealpha=0.92)
    axlc.grid(alpha=0.25)

    out_png = PLOT_DIR / "SN_2023agm_hsc_diagnostic.png"
    fig.savefig(out_png, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved clean publication plot to {out_png} (total elapsed {time.time()-t0:.1f} s)")


if __name__ == "__main__":
    main()
