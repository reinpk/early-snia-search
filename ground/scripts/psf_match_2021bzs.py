#!/usr/bin/env python3
"""Test PSF-matched subtraction (Gaussian seeing match + Alard-Lupton basis kernel) on SN 2021bzs.

Compares direct subtraction vs Gaussian seeing-matched subtraction vs fitted
multi-Gaussian + astrometric-shift basis kernel on the bright host core of SN 2021bzs.

Output:
  results/SN2021bzs_psf_match.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, shift
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_decam_photometry as dp

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CUT_DIR = ROOT / "data" / "decam_cutouts" / "2021bzs"


def fit_alard_kernel_sub(sci, ref, fwhm_sci, fwhm_ref, mask_center_r=5.0):
    """Fit linear combination of Gaussian-blurred + x/y-shifted reference images to match sci."""
    ny, nx = sci.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - cx, yy - cy)

    # Fit region: host galaxy + surrounding field (r <= 45 px), masking central SN core
    fit_mask = (r <= 45.0) & (r >= mask_center_r) & np.isfinite(sci) & np.isfinite(ref)
    if np.sum(fit_mask) < 200:
        return sci - ref, np.nan

    ref_clean = np.nan_to_num(ref, nan=0.0)
    # Build basis: ref itself, 3 Gaussian convolutions, x/y numerical gradients (sub-pixel shift), constant + linear bg
    gy, gx = np.gradient(ref_clean)
    sigmas = [0.8, 1.6, 3.0]
    basis = [ref_clean, gx, gy] + [gaussian_filter(ref_clean, s) for s in sigmas]
    basis += [np.ones_like(ref_clean), (xx - cx) / 50.0, (yy - cy) / 50.0]

    X = np.column_stack([b[fit_mask] for b in basis])
    y = sci[fit_mask]

    # Robust iteratively reweighted least squares (3 iterations, Huber-like clipping)
    w = np.ones_like(y)
    coef = None
    for _ in range(3):
        Xw = X * w[:, None]
        yw = y * w
        coef, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        resid = y - X @ coef
        mad = 1.4826 * np.median(np.abs(resid))
        w = np.where(np.abs(resid) < 3.0 * max(mad, 1e-6), 1.0, 0.1)

    model = sum(c * b for c, b in zip(coef, basis))
    diff = sci - model
    diff[~np.isfinite(sci) | ~np.isfinite(ref)] = np.nan
    # Effective flux scale of the kernel (sum of ref + Gaussian weights)
    flux_scale = float(coef[0] + sum(coef[3:3 + len(sigmas)]))
    return diff, flux_scale


def gaussian_match_sub(sci, ref, fwhm_sci, fwhm_ref):
    """Convolve the sharper image with a Gaussian kernel to match the broader seeing FWHM."""
    sci_c = np.nan_to_num(sci, nan=0.0)
    ref_c = np.nan_to_num(ref, nan=0.0)
    if fwhm_sci > fwhm_ref + 0.15:
        sig = np.sqrt(max(fwhm_sci**2 - fwhm_ref**2, 0.0)) / 2.35482
        ref_m = gaussian_filter(ref_c, sig)
        diff = sci_c - ref_m
        fwhm_eff = fwhm_sci
    elif fwhm_ref > fwhm_sci + 0.15:
        sig = np.sqrt(max(fwhm_ref**2 - fwhm_sci**2, 0.0)) / 2.35482
        sci_m = gaussian_filter(sci_c, sig)
        diff = sci_m - ref_c
        fwhm_eff = fwhm_ref
    else:
        diff = sci_c - ref_c
        fwhm_eff = max(fwhm_sci, fwhm_ref)
    diff[~np.isfinite(sci) | ~np.isfinite(ref)] = np.nan
    return diff, fwhm_eff


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
    row = cat[cat.iau_name == "SN 2021bzs"].iloc[0]
    ra, dec = float(row.ra_deg), float(row.dec_deg)
    dist_mod, ebv_mw = float(row.dist_mod), float(row.ebv_mw)
    grid_wcs = dp.build_common_wcs(ra, dec, npix=161)

    frames = []
    for p in sorted(CUT_DIR.glob("*.fits")):
        res = dp.resample_to_grid(p, grid_wcs, npix=161)
        if res is not None:
            frames.append(res)

    print(f"Loaded {len(frames)} cached DECam cutouts for SN 2021bzs")
    by_band = {}
    for f in frames:
        by_band.setdefault(f["band"], []).append(f)

    # Control positions for empirical noise
    cx, cy = 80.0, 80.0
    angles = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    ctrl_xy = [(cx + 28.0 * np.cos(a), cy + 28.0 * np.sin(a)) for a in angles]

    rows = []
    yy, xx = np.mgrid[0:161, 0:161]
    r_core = np.hypot(xx - cx, yy - cy) <= 12.0

    for band, flist in sorted(by_band.items()):
        flist = sorted(flist, key=lambda x: x["mjd"])
        if len(flist) < 2:
            continue
        # Leave-one-out pre-explosion median reference (using earliest frames < MJD 59246)
        pre_frames = [f for f in flist if f["mjd"] < 59246.0]
        if len(pre_frames) < 2:
            pre_frames = flist[:max(1, len(flist) // 2)]
        for f in flist:
            ref_pool = [r for r in pre_frames if r["md5"] != f["md5"]]
            if not ref_pool:
                continue
            ref_img = np.nanmedian(np.stack([r["img_ujy"] for r in ref_pool], axis=0), axis=0)
            ref_fwhm = float(np.median([r["fwhm_pix"] for r in ref_pool]))

            # 1) Direct subtraction
            d_dir = f["img_ujy"] - ref_img
            # 2) Gaussian seeing-matched subtraction
            d_gau, fwhm_eff = gaussian_match_sub(f["img_ujy"], ref_img, f["fwhm_pix"], ref_fwhm)
            # 3) Fitted Alard-Lupton basis kernel subtraction
            d_al, fscale = fit_alard_kernel_sub(f["img_ujy"], ref_img, f["fwhm_pix"], ref_fwhm)

            psf = dp.make_moffat_psf(fwhm_eff, size=25)
            out_r = {"band": band, "mjd": f["mjd"], "fwhm_sci": f["fwhm_pix"], "fwhm_ref": ref_fwhm, "al_flux_scale": fscale}
            for tag, diff in [("direct", d_dir), ("gauss", d_gau), ("alard", d_al)]:
                flx, err, _ = dp.forced_psf_grid(diff, psf, cx, cy)
                c_snrs = []
                for ux, uy in ctrl_xy:
                    cf, ce, _ = dp.forced_psf_grid(diff, psf, ux, uy)
                    if np.isfinite(cf) and np.isfinite(ce) and ce > 0:
                        c_snrs.append(cf / ce)
                k_ctrl = max(1.0, 1.4826 * float(np.median(np.abs(c_snrs)))) if len(c_snrs) >= 6 else 1.0
                err_emp = err * k_ctrl if np.isfinite(err) else np.nan
                snr = flx / err_emp if (np.isfinite(flx) and np.isfinite(err_emp) and err_emp > 0) else np.nan
                core_rms = float(np.nanstd(diff[r_core]))
                # 3-sigma M_V limit
                lim3_ujy = 3.0 * err_emp if np.isfinite(err_emp) else np.nan
                if np.isfinite(lim3_ujy) and lim3_ujy > 0:
                    m_lim = -2.5 * np.log10(lim3_ujy) + 23.9
                    M_V_lim = m_lim - dist_mod - dp.EXT_COEFF[band] * ebv_mw + dp.BAND_TO_V[band]
                else:
                    M_V_lim = np.nan
                out_r[f"{tag}_flux_ujy"] = flx
                out_r[f"{tag}_err_emp"] = err_emp
                out_r[f"{tag}_snr"] = snr
                out_r[f"{tag}_core_rms_ujy"] = core_rms
                out_r[f"{tag}_M_V_lim3"] = M_V_lim
            rows.append(out_r)

    df = pd.DataFrame(rows)
    df.to_csv(RES / "SN2021bzs_psf_match.csv", index=False)
    print("\n=== SN 2021bzs PSF-MATCHED SUBTRACTION SUMMARY ===")
    for band, g in df.groupby("band"):
        print(f"Band {band} (n={len(g)} epochs):")
        for tag in ["direct", "gauss", "alard"]:
            med_rms = g[f"{tag}_core_rms_ujy"].median()
            med_abs_snr = g[f"{tag}_snr"].abs().median()
            max_snr = g[f"{tag}_snr"].max()
            med_lim = g[f"{tag}_M_V_lim3"].median()
            print(f"  {tag:6s}: median host-core RMS={med_rms:7.3f} uJy/px, median |SNR|={med_abs_snr:5.2f}, max SNR={max_snr:6.2f}, median 3sig M_V lim={med_lim:6.2f}")


if __name__ == "__main__":
    main()
