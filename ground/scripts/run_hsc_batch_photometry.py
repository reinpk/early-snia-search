#!/usr/bin/env python3
"""Batch forced PSF difference photometry, rolling <12 h stacking, empirical
pre-explosion noise vetting, and M_V conversion for all 16 Subaru HSC early Ia
candidates (2020-2026). Reuses the SN 2023agm methodology.
"""
import warnings; warnings.filterwarnings("ignore")
import sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import map_coordinates, gaussian_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/workspace/early-snia-ground/scripts")
from hsc_batch_rescue_astrometry import trim_oscan_safe

ROOT = Path("/workspace/early-snia-ground")
BATCH = ROOT / "data" / "hsc_batch"
FRAMES_ROOT = ROOT / "data" / "hsc_batch_frames"
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOT_DIR = RES / "plots"
LC_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

NPIX = 201
CENTER = 100.0
SCALE = 0.168  # arcsec/pixel

# Schlafly & Finkbeiner (2011) R_V = 3.1 extinction coefficients A_band / E(B-V)
EXT_COEFF = {
    "HSC-g": 3.237,
    "HSC-r": 2.176,
    "HSC-r2": 2.176,
    "HSC-i": 1.595,
    "HSC-i2": 1.595,
    "HSC-z": 1.217,
    "HSC-Y": 1.063,
    "EB-gri": 2.300,
}

# Early blue SN Ia band -> V offset (consistent with ZTF/DECam/2023agm pipeline)
BAND_TO_V = {
    "HSC-g": -0.01,
    "HSC-r": -0.01,
    "HSC-r2": -0.01,
    "HSC-i": +0.15,
    "HSC-i2": +0.15,
    "HSC-z": +0.30,
    "HSC-Y": +0.40,
    "EB-gri": 0.00,
}


def eval_poly(c, xi, eta):
    return c[0] + c[1]*xi + c[2]*eta + c[3]*xi*xi + c[4]*xi*eta + c[5]*eta*eta


def ps1_to_hsc_mag(ps1, filt):
    g = ps1["gMeanPSFMag"].values.astype(float)
    r = ps1["rMeanPSFMag"].values.astype(float)
    i = ps1["iMeanPSFMag"].values.astype(float)
    z = ps1["zMeanPSFMag"].values.astype(float)
    y = ps1["yMeanPSFMag"].values.astype(float)
    def ok(arr): return np.isfinite(arr) & (arr > 12.0) & (arr < 22.0)
    if filt == "HSC-g":
        m = np.where(ok(g) & ok(r), g - 0.074 * (g - r), np.where(ok(g), g, np.nan))
    elif filt in ("HSC-r2", "HSC-r"):
        m = np.where(ok(r) & ok(i), r + 0.002 + 0.015 * (r - i), np.where(ok(r), r, np.nan))
    elif filt in ("HSC-i2", "HSC-i"):
        m = np.where(ok(i) & ok(r), i + 0.001 + 0.015 * (r - i), np.where(ok(i), i, np.nan))
    elif filt == "HSC-z":
        m = np.where(ok(z) & ok(i), z - 0.006 - 0.036 * (i - z), np.where(ok(z), z, np.nan))
    elif filt == "HSC-Y":
        m = np.where(ok(y) & ok(z), y + 0.005 + 0.030 * (z - y), np.where(ok(y), y, np.nan))
    else:  # EB-gri
        m = np.where(ok(r), r, np.nan)
    return m


def measure_psf_and_zp(img, valid, cx, cy, ps1, ra_sn, dec_sn, filt):
    ny, nx = img.shape
    hsc_m = ps1_to_hsc_mag(ps1, filt)
    # Compact star selection where Kron mag available
    r_psf = ps1["rMeanPSFMag"].values.astype(float)
    r_kron = ps1["rMeanKronMag"].values.astype(float)
    is_star = np.where((r_psf > 12) & (r_kron > 12), (r_psf - r_kron) < 0.18, True)
    good_cat = np.isfinite(hsc_m) & (hsc_m > 15.0) & (hsc_m < 21.2) & is_star

    ra = ps1["raMean"].values[good_cat]
    dec = ps1["decMean"].values[good_cat]
    mags = hsc_m[good_cat]

    xi = (ra - ra_sn) * np.cos(np.deg2rad(dec_sn)) * 3600.0
    eta = (dec - dec_sn) * 3600.0
    xs = eval_poly(cx, xi, eta)
    ys = eval_poly(cy, xi, eta)
    in_b = (xs > 35) & (xs < nx - 35) & (ys > 35) & (ys < ny - 35)

    fwhms, zps = [], []
    for x, y, m_hsc in zip(xs[in_b], ys[in_b], mags[in_b]):
        ix, iy = int(round(x)), int(round(y))
        vstamp = valid[iy-25:iy+26, ix-25:ix+26]
        if vstamp.mean() < 0.99:
            continue
        stamp = img[iy-25:iy+26, ix-25:ix+26]
        yy, xx = np.mgrid[iy-25:iy+26, ix-25:ix+26]
        rr = np.hypot(xx - x, yy - y)
        ann = stamp[(rr >= 16) & (rr <= 24)]
        bg = float(np.median(ann))
        sub = stamp - bg
        peak = float(np.max(sub[rr <= 4]))
        if peak < 250 or peak > 220000:
            continue
        in_core = sub[(rr <= 8) & (sub > 0.5 * peak)]
        if len(in_core) >= 3:
            fwhm_est = 2.0 * np.sqrt(len(in_core) / np.pi)
            if 2.0 < fwhm_est < 13.0:
                fwhms.append(fwhm_est)
        flux = float(np.sum(sub[rr <= 13.0]))
        if flux <= 600:
            continue
        zps.append(m_hsc + 2.5 * np.log10(flux))

    if len(zps) < 3:
        return np.nan, np.nan, np.nan, len(zps)
    zps = np.array(zps)
    med_zp = float(np.median(zps))
    mad_zp = float(1.4826 * np.median(np.abs(zps - med_zp)))
    good = zps[np.abs(zps - med_zp) <= max(0.18, 3.0 * mad_zp)]
    zp_final = float(np.median(good))
    zp_err = float(1.4826 * np.median(np.abs(good - zp_final)) / np.sqrt(len(good)))
    fwhm_med = float(np.median(fwhms)) if len(fwhms) >= 3 else 4.5
    return zp_final, zp_err, fwhm_med, len(good)


def match_psf(img1, fwhm1, img2, fwhm2):
    if abs(fwhm1 - fwhm2) < 0.25:
        return img1, img2, max(fwhm1, fwhm2)
    if fwhm1 < fwhm2:
        sig_k = np.sqrt(max(0.0, fwhm2**2 - fwhm1**2)) / 2.35482
        return gaussian_filter(np.nan_to_num(img1, nan=0.0), sig_k), img2, fwhm2
    else:
        sig_k = np.sqrt(max(0.0, fwhm1**2 - fwhm2**2)) / 2.35482
        return img1, gaussian_filter(np.nan_to_num(img2, nan=0.0), sig_k), fwhm1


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


def find_control_positions(ref_img):
    sig = float(1.4826 * np.nanmedian(np.abs(ref_img - np.nanmedian(ref_img))))
    t_abs = np.abs(gaussian_filter(np.nan_to_num(ref_img, nan=0.0), 1.5))
    for mult in [4.5, 8.0, 15.0]:
        ctrl = []
        for y_c in range(25, 177, 14):
            for x_c in range(25, 177, 14):
                if np.hypot(x_c - CENTER, y_c - CENTER) < 16:
                    continue
                if np.max(t_abs[y_c-6:y_c+7, x_c-6:x_c+7]) < mult * sig:
                    ctrl.append((float(x_c), float(y_c)))
        if len(ctrl) >= 20:
            return ctrl
    return ctrl


def measure_with_controls(img_ujy, fwhm_eff, ctrl_xy):
    f_sn, e_sn = forced_moffat_flux(img_ujy, CENTER, CENTER, fwhm_eff)
    cz = []
    for cx0, cy0 in ctrl_xy:
        fc, ec = forced_moffat_flux(img_ujy, cx0, cy0, fwhm_eff)
        if np.isfinite(fc) and np.isfinite(ec) and ec > 0:
            cz.append(fc / ec)
    k_ctrl = float(max(1.0, 1.4826 * np.median(np.abs(cz)))) if len(cz) >= 10 else 1.0
    e_emp = e_sn * k_ctrl if np.isfinite(e_sn) else np.nan
    snr = f_sn / e_emp if (np.isfinite(f_sn) and np.isfinite(e_emp) and e_emp > 0) else np.nan
    return f_sn, e_sn, k_ctrl, e_emp, snr, np.array(cz) / k_ctrl if len(cz) else np.array([])


def group_12h_bins(frames_list):
    """Group sorted frames into rolling < 12 h (0.5 d) clusters."""
    if not frames_list:
        return []
    fs = sorted(frames_list, key=lambda x: x["mjd"])
    bins = [[fs[0]]]
    for f in fs[1:]:
        if f["mjd"] - bins[-1][0]["mjd"] <= 0.5:
            bins[-1].append(f)
        else:
            bins.append([f])
    return bins


def save_diagnostic_plot(sn_id, iau_name, filt, bin_label, sci_stamp, tmpl_stamp, diff_stamp, info_str):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=130)
    sl = slice(50, 151)  # 101x101 = 17"x17"
    titles = ["Science (stack)", "Pre-explosion Template", "Difference (Sci - Tmpl)"]
    stamps = [sci_stamp[sl, sl], tmpl_stamp[sl, sl], diff_stamp[sl, sl]]
    for ax, st, title in zip(axes, stamps, titles):
        med = np.nanmedian(st)
        sig = 1.4826 * np.nanmedian(np.abs(st - med))
        vmin, vmax = med - 3 * sig, med + 8 * sig
        ax.imshow(st, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax)
        circ = plt.Circle((50, 50), 6.0, fill=False, edgecolor="red", lw=1.4)
        ax.add_patch(circ)
        ax.set_title(title, fontsize=9.5)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"{iau_name} ({filt}, {bin_label}) — {info_str}", fontsize=10, fontweight="bold")
    fig.tight_layout()
    out = PLOT_DIR / f"SN_{sn_id}_{filt.replace('-', '')}_{bin_label}_diag.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def process_target(meta_row):
    sn_id = meta_row.sn_id
    iau_name = meta_row.iau_name
    ra_sn = float(meta_row.ra_deg)
    dec_sn = float(meta_row.dec_deg)
    z = float(meta_row.z)
    dist_mpc = float(meta_row.dist_mpc)
    dm = float(meta_row.dist_mod)
    av_mw = float(meta_row.av_mw)
    ebv = av_mw / 3.1
    disc_mjd = float(meta_row.disc_mjd)
    est_t_fl = float(meta_row.est_t_fl_mjd)

    ast_path = BATCH / sn_id / "astrometry_solutions.csv"
    if not ast_path.exists():
        return [], [], {"iau_name": iau_name, "sn_id": sn_id, "status": "no_astrom_file"}
    ast = pd.read_csv(ast_path)
    ok_ast = ast[(ast["status"] == "ok") & (ast["margin_px"] >= 15.0)].copy()

    if len(ok_ast[ok_ast["role"] == "science"]) == 0:
        non_ok = ast[ast["role"] == "science"]["status"].value_counts().to_dict()
        return [], [], {"iau_name": iau_name, "sn_id": sn_id, "status": f"no_valid_sci_frames({non_ok})"}

    ps1 = pd.read_csv(BATCH / sn_id / "ps1_dr2.csv")
    gy, gx = np.mgrid[0:NPIX, 0:NPIX]
    xi_grid = -(gx - CENTER) * SCALE
    eta_grid = (gy - CENTER) * SCALE

    # Extract calibrated cutouts for all valid frames
    frames = []
    for _, r in ok_ast.iterrows():
        fid = r["ccd_fid"]
        filt = str(r["filter"]).strip()
        fp = FRAMES_ROOT / sn_id / f"{fid}.fits"
        if not fp.exists():
            continue
        with fits.open(fp) as hdul:
            data, hdr = hdul[0].data, hdul[0].header
        img, valid = trim_oscan_safe(data, hdr)
        cx = [float(r[f"cx{i}"]) for i in range(6)]
        cy = [float(r[f"cy{i}"]) for i in range(6)]
        zp, zp_err, fwhm_px, n_zp = measure_psf_and_zp(img, valid, cx, cy, ps1, ra_sn, dec_sn, filt)
        if not np.isfinite(zp) or n_zp < 3:
            continue
        ujy_per_e = 10.0 ** (0.4 * (23.9 - zp))
        x_in = eval_poly(cx, xi_grid, eta_grid)
        y_in = eval_poly(cy, xi_grid, eta_grid)
        img_nan = np.where(valid, img, np.nan)
        cut = map_coordinates(np.nan_to_num(img_nan, nan=0.0), [y_in, x_in], order=3, mode="constant", cval=np.nan) * ujy_per_e
        vcut = map_coordinates(valid.astype(float), [y_in, x_in], order=1, mode="constant", cval=0.0)
        cut = np.where(vcut > 0.95, cut, np.nan)
        # Ensure SN center has valid pixels
        if np.isnan(cut[90:111, 90:111]).sum() > 20:
            continue
        border = cut[np.hypot(gx - CENTER, gy - CENTER) > 65]
        bg = float(np.nanmedian(border))
        cut -= bg
        sky_sig_ujy = float(1.4826 * np.nanmedian(np.abs(border - np.nanmedian(border))))
        if not np.isfinite(sky_sig_ujy) or sky_sig_ujy <= 0:
            continue
        frames.append({
            "ccd_fid": fid, "role": r["role"], "date": r["date"], "filter": filt,
            "mjd": float(r["mjd"]), "exptime_s": float(r["exptime_s"]),
            "det_id": int(r["det_id"]), "rms_arcsec": float(r["rms_arcsec"]),
            "zp_ab": zp, "zp_err": zp_err, "n_zp": n_zp,
            "fwhm_px": fwhm_px, "fwhm_arcsec": fwhm_px * SCALE,
            "sky_sig_ujy": sky_sig_ujy, "cut": cut,
        })

    sci_all = [f for f in frames if f["role"] == "science"]
    tmp_all = [f for f in frames if f["role"] == "template"]
    if not sci_all:
        return [], [], {"iau_name": iau_name, "sn_id": sn_id, "status": "zp_or_cutout_failed"}

    epoch_rows = []
    stack_rows = []

    for filt in sorted(set(f["filter"] for f in sci_all)):
        A_b = EXT_COEFF.get(filt, 2.2) * ebv
        dV = BAND_TO_V.get(filt, 0.0)
        s_list = sorted([f for f in sci_all if f["filter"] == filt], key=lambda x: x["mjd"])
        t_list = sorted([f for f in tmp_all if f["filter"] == filt], key=lambda x: x["mjd"])
        has_tmpl = len(t_list) >= 1

        if has_tmpl:
            if len(t_list) >= 2:
                t_stack = np.stack([f["cut"] for f in t_list], axis=0)
                t_med = np.nanmedian(t_stack, axis=0)
                t_mad = 1.4826 * np.nanmedian(np.abs(t_stack - t_med[None, :, :]), axis=0)
                t_w = np.array([1.0 / (f["sky_sig_ujy"]**2) for f in t_list])[:, None, None]
                keep = np.isfinite(t_stack) & (np.abs(t_stack - t_med[None, :, :]) <= 3.5 * np.maximum(t_mad[None, :, :], 1e-4))
                template = np.sum(np.where(keep, t_stack * t_w, 0.0), axis=0) / np.maximum(np.sum(np.where(keep, t_w, 0.0), axis=0), 1e-12)
                tmpl_fwhm_px = float(np.median([f["fwhm_px"] for f in t_list]))
            else:
                template = t_list[0]["cut"].copy()
                tmpl_fwhm_px = float(t_list[0]["fwhm_px"])

            ctrl_xy = find_control_positions(template)

            # Empirical leave-one-out pre-explosion null trials when n_tmpl >= 2
            pre_null_snrs = []
            pre_sn_snrs = []
            if len(t_list) >= 2:
                for k, tf in enumerate(t_list):
                    others = [t_list[j]["cut"] for j in range(len(t_list)) if j != k]
                    loo_tmpl = np.nanmedian(np.stack(others, axis=0), axis=0)
                    loo_fwhm = float(np.median([t_list[j]["fwhm_px"] for j in range(len(t_list)) if j != k]))
                    s_m, t_m, fwhm_eff = match_psf(tf["cut"], tf["fwhm_px"], loo_tmpl, loo_fwhm)
                    diff_t = s_m - t_m
                    _, _, _, _, snr_t, cz_t = measure_with_controls(diff_t, fwhm_eff, ctrl_xy)
                    if np.isfinite(snr_t):
                        pre_sn_snrs.append(snr_t)
                        pre_null_snrs.append(snr_t)
                    for zv in cz_t:
                        pre_null_snrs.append(zv)
            pre_null_snrs = np.array(pre_null_snrs)
            pre_sn_max = float(np.max(np.abs(pre_sn_snrs))) if len(pre_sn_snrs) else np.nan
            snr_thresh = max(5.0, (pre_sn_max + 1.0) if np.isfinite(pre_sn_max) else 5.0)
            method_note = f"diff_imaged(n_tmpl={len(t_list)})"
        else:
            template = None
            tmpl_fwhm_px = np.nan
            ctrl_xy = find_control_positions(s_list[0]["cut"])
            pre_null_snrs = np.array([])
            pre_sn_max = np.nan
            snr_thresh = 5.0
            method_note = "no_template_not_diff_imaged"

        # Per-epoch measurements
        prepared_for_stack = []
        for sf in s_list:
            if has_tmpl:
                s_m, t_m, fwhm_eff = match_psf(sf["cut"], sf["fwhm_px"], template, tmpl_fwhm_px)
                meas_img = s_m - t_m
            else:
                meas_img = sf["cut"]
                fwhm_eff = sf["fwhm_px"]

            f_sn, e_sn, k_ctrl, e_emp, snr, cz_norm = measure_with_controls(meas_img, fwhm_eff, ctrl_xy)
            age_rest_fl = (sf["mjd"] - est_t_fl) / (1.0 + z)
            age_rest_disc = (sf["mjd"] - disc_mjd) / (1.0 + z)
            m_ab = 23.9 - 2.5 * np.log10(f_sn) if (np.isfinite(f_sn) and f_sn > 0) else np.nan
            m_lim5 = 23.9 - 2.5 * np.log10(5.0 * e_emp) if (np.isfinite(e_emp) and e_emp > 0) else np.nan
            M_V = (m_ab - A_b + dV - dm) if np.isfinite(m_ab) else np.nan
            M_V_lim5 = (m_lim5 - A_b + dV - dm) if np.isfinite(m_lim5) else np.nan

            # Empirical p-value
            null_pool = pre_null_snrs if len(pre_null_snrs) >= 20 else cz_norm
            p_emp = float((np.sum(null_pool >= snr) + 1) / (len(null_pool) + 1)) if (np.isfinite(snr) and len(null_pool) > 0) else np.nan

            if not has_tmpl:
                flag = "no_template_provisional"
            elif np.isfinite(snr) and snr >= snr_thresh:
                if age_rest_fl < 2.0 and np.isfinite(M_V) and M_V > -13.0:
                    flag = "STRICT_CANDIDATE"
                elif age_rest_fl < 2.0:
                    flag = "early_bright_detection"
                else:
                    flag = "detection_ge2d"
            else:
                flag = "upper_limit"

            epoch_rows.append({
                "iau_name": iau_name, "sn_id": sn_id, "ccd_fid": sf["ccd_fid"],
                "date": sf["date"], "mjd": sf["mjd"], "filter": filt,
                "exptime_s": sf["exptime_s"], "fwhm_arcsec": sf["fwhm_arcsec"],
                "zp_ab": sf["zp_ab"], "n_zp": sf["n_zp"], "rms_arcsec": sf["rms_arcsec"],
                "has_template": has_tmpl, "n_tmpl": len(t_list), "method": method_note,
                "age_rest_fl_d": age_rest_fl, "age_rest_disc_d": age_rest_disc,
                "flux_ujy": f_sn, "err_ujy_raw": e_sn, "k_ctrl": k_ctrl, "err_ujy_emp": e_emp,
                "snr": snr, "snr_thresh": snr_thresh, "p_emp": p_emp,
                "mag_ab": m_ab, "mag_lim5": m_lim5, "M_V": M_V, "M_V_lim5": M_V_lim5,
                "flag": flag,
            })
            if np.isfinite(e_emp) and e_emp > 0:
                prepared_for_stack.append({
                    **sf, "meas_img": meas_img, "w": 1.0 / (e_emp**2), "fwhm_eff": fwhm_eff
                })

        # Rolling <12 h stacks
        for b_idx, grp in enumerate(group_12h_bins(prepared_for_stack), 1):
            w_arr = np.array([g["w"] for g in grp])
            mjd_mean = float(np.sum([g["mjd"] * g["w"] for g in grp]) / np.sum(w_arr))
            date_lbl = grp[0]["date"]
            fwhm_eff = float(np.median([g["fwhm_eff"] for g in grp]))
            imgs = np.stack([g["meas_img"] for g in grp], axis=0)
            ww = w_arr[:, None, None]
            valid_m = np.isfinite(imgs)
            stack_img = np.sum(np.where(valid_m, imgs * ww, 0.0), axis=0) / np.maximum(np.sum(np.where(valid_m, ww, 0.0), axis=0), 1e-12)

            sci_imgs = np.stack([g["cut"] for g in grp], axis=0)
            sci_stack = np.sum(np.where(np.isfinite(sci_imgs), sci_imgs * ww, 0.0), axis=0) / np.maximum(np.sum(np.where(np.isfinite(sci_imgs), ww, 0.0), axis=0), 1e-12)

            f_sn, e_sn, k_ctrl, e_emp, snr, cz_norm = measure_with_controls(stack_img, fwhm_eff, ctrl_xy)
            age_rest_fl = (mjd_mean - est_t_fl) / (1.0 + z)
            age_rest_disc = (mjd_mean - disc_mjd) / (1.0 + z)
            m_ab = 23.9 - 2.5 * np.log10(f_sn) if (np.isfinite(f_sn) and f_sn > 0) else np.nan
            m_lim5 = 23.9 - 2.5 * np.log10(5.0 * e_emp) if (np.isfinite(e_emp) and e_emp > 0) else np.nan
            M_V = (m_ab - A_b + dV - dm) if np.isfinite(m_ab) else np.nan
            M_V_lim5 = (m_lim5 - A_b + dV - dm) if np.isfinite(m_lim5) else np.nan

            null_pool = pre_null_snrs if len(pre_null_snrs) >= 20 else cz_norm
            p_emp = float((np.sum(null_pool >= snr) + 1) / (len(null_pool) + 1)) if (np.isfinite(snr) and len(null_pool) > 0) else np.nan

            if not has_tmpl:
                flag = "no_template_provisional"
            elif np.isfinite(snr) and snr >= snr_thresh:
                if age_rest_fl < 2.0 and np.isfinite(M_V) and M_V > -13.0:
                    flag = "STRICT_CANDIDATE"
                elif age_rest_fl < 2.0:
                    flag = "early_bright_detection"
                else:
                    flag = "detection_ge2d"
            else:
                flag = "upper_limit"

            diag_png = ""
            if has_tmpl and np.isfinite(snr) and snr >= 3.5:
                info_str = f"SNR={snr:.1f}, mag={m_ab:.2f}, M_V={M_V:.2f}, age_fl={age_rest_fl:.2f}d [{flag}]"
                diag_png = save_diagnostic_plot(sn_id, iau_name, filt, f"{date_lbl}_b{b_idx}", sci_stack, template, stack_img, info_str)

            stack_rows.append({
                "iau_name": iau_name, "sn_id": sn_id, "bin_label": f"{date_lbl}_b{b_idx}",
                "mjd_mean": mjd_mean, "mjd_span_h": (grp[-1]["mjd"] - grp[0]["mjd"]) * 24.0,
                "filter": filt, "n_exp": len(grp), "total_exptime_s": sum(g["exptime_s"] for g in grp),
                "has_template": has_tmpl, "n_tmpl": len(t_list), "method": method_note,
                "pre_sn_max_abs_snr": pre_sn_max, "snr_thresh": snr_thresh,
                "age_rest_fl_d": age_rest_fl, "age_rest_disc_d": age_rest_disc,
                "flux_ujy": f_sn, "err_ujy_raw": e_sn, "k_ctrl": k_ctrl, "err_ujy_emp": e_emp,
                "snr": snr, "p_emp": p_emp,
                "mag_ab": m_ab, "mag_lim5": m_lim5, "M_V": M_V, "M_V_lim5": M_V_lim5,
                "flag": flag, "diag_png": diag_png,
            })

    if epoch_rows:
        pd.DataFrame(epoch_rows).to_csv(LC_DIR / f"{sn_id}_hsc_epochs.csv", index=False)
    if stack_rows:
        pd.DataFrame(stack_rows).to_csv(LC_DIR / f"{sn_id}_hsc_stacked.csv", index=False)

    return epoch_rows, stack_rows, {"iau_name": iau_name, "sn_id": sn_id, "status": "reduced",
                                    "n_epochs": len(epoch_rows), "n_stacks": len(stack_rows)}


def main():
    t0 = time.time()
    summ = pd.read_csv(RES / "hsc_batch_summary.csv")
    all_epochs, all_stacks, target_status = [], [], []
    for r in summ.itertuples():
        ep, st, info = process_target(r)
        all_epochs.extend(ep)
        all_stacks.extend(st)
        target_status.append(info)
        print(f"[{r.iau_name:11s}] {info['status']} (epochs={info.get('n_epochs', 0)}, stacks={info.get('n_stacks', 0)})", flush=True)

    edf = pd.DataFrame(all_epochs)
    sdf = pd.DataFrame(all_stacks)
    edf.to_csv(RES / "hsc_batch_photometry_epochs.csv", index=False)
    sdf.to_csv(RES / "hsc_batch_photometry_summary.csv", index=False)

    print(f"\nFinished all 16 targets in {time.time()-t0:.1f} s.")
    print("\n=== STACKED (<12h BIN) PHOTOMETRY SUMMARY ===")
    cols = ["iau_name", "filter", "bin_label", "n_exp", "has_template", "n_tmpl",
            "age_rest_fl_d", "snr", "snr_thresh", "mag_ab", "mag_lim5", "M_V", "M_V_lim5", "flag"]
    print(sdf[cols].to_string(index=False))


if __name__ == "__main__":
    main()
