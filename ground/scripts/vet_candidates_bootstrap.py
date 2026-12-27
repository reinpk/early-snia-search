#!/usr/bin/env python3
"""Empirical spatial-and-temporal control-aperture bootstrap vetting for early SN Ia candidates.

Places >=100 control apertures across each candidate's difference cutouts and pre-explosion
frames to compute exact empirical one-sided p-values and false-alarm rates.

Output:
  results/candidate_bootstrap_vetting.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_decam_photometry as dp

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CAT = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")


def build_control_grid(npix=161, margin=22, step=11, exclude_r=14.0):
    """Dense grid of >=100 control positions avoiding edges and the central SN core."""
    cx, cy = npix // 2, npix // 2
    pts = []
    for y in range(margin, npix - margin + 1, step):
        for x in range(margin, npix - margin + 1, step):
            if np.hypot(x - cx, y - cy) >= exclude_r:
                pts.append((float(x), float(y)))
    return pts


def prepare_decam_diffs(sn_id):
    row = CAT[CAT.sn_id == sn_id].iloc[0]
    ra, dec = float(row.ra_deg), float(row.dec_deg)
    grid_wcs = dp.build_common_wcs(ra, dec, npix=161)
    cut_dir = ROOT / "data" / "decam_cutouts" / sn_id
    frames = []
    for p in sorted(cut_dir.glob("*.fits")):
        res = dp.resample_to_grid(p, grid_wcs, npix=161)
        if res is not None:
            frames.append(res)

    by_band = {}
    for f in frames:
        by_band.setdefault(f["band"], []).append(f)

    # Load epoch table to match exact reference strategy and empirical k_emp
    ep_df = pd.read_csv(RES / "lightcurves" / f"{sn_id}_decam_epochs.csv")
    diffs = []
    for band, flist in by_band.items():
        ext_refs = [f for f in flist if f["role"] == "reference"]
        sci_frames = [f for f in flist if f["role"] == "science"]
        if len(ext_refs) >= 1:
            ref_img = np.nanmedian(np.stack([r["img_ujy"] for r in ext_refs], axis=0), axis=0)
            for f in sci_frames:
                diff = f["img_ujy"] - ref_img
                diffs.append((f, diff))
        else:
            # Pre-explosion LOO
            pre_pool = [f for f in sci_frames if f["mjd"] < float(row.est_t_fl_mjd) - 0.5]
            if not pre_pool:
                pre_pool = sorted(sci_frames, key=lambda x: x["mjd"])[:2]
            for f in sci_frames:
                pool = [r for r in pre_pool if r["md5"] != f["md5"]]
                if not pool:
                    continue
                ref_img = np.nanmedian(np.stack([r["img_ujy"] for r in pool], axis=0), axis=0)
                diff = f["img_ujy"] - ref_img
                diffs.append((f, diff))
    return row, ep_df, diffs


def measure_control_snrs(diff, fwhm_pix, ctrl_pts):
    psf = dp.make_moffat_psf(fwhm_pix, size=25)
    snrs = []
    flxs = []
    errs = []
    for x, y in ctrl_pts:
        f, e, gw = dp.forced_psf_grid(diff, psf, x, y)
        if np.isfinite(f) and np.isfinite(e) and e > 0 and gw >= 0.85:
            snrs.append(f / e)
            flxs.append(f)
            errs.append(e)
        else:
            snrs.append(np.nan)
            flxs.append(np.nan)
            errs.append(np.nan)
    return np.array(snrs), np.array(flxs), np.array(errs)


def vet_decam_target(sn_id, target_epochs, ctrl_pts):
    row, ep_df, diffs = prepare_decam_diffs(sn_id)
    iau = row.iau_name
    results = []

    # Collect all spatial control SNRs across all pre-explosion frames (temporal+spatial null)
    all_pre_snrs_by_band = {}
    epoch_ctrl_cache = {}
    for f, diff in diffs:
        snrs_raw, flxs, errs = measure_control_snrs(diff, f["fwhm_pix"], ctrl_pts)
        # Match k_emp from epoch table
        m = ep_df[(ep_df["filter"] == f["band"]) & (np.abs(ep_df["mjd"] - f["mjd"]) < 0.01)]
        if len(m) == 0:
            continue
        erow = m.iloc[0]
        k_emp = float(erow["k_emp"]) if np.isfinite(erow["k_emp"]) else 1.0
        snrs_emp = snrs_raw / k_emp
        epoch_ctrl_cache[(f["band"], round(f["mjd"], 4))] = {
            "erow": erow, "snrs_emp": snrs_emp, "flxs": flxs, "errs_emp": errs * k_emp
        }
        if float(erow["age_d"]) < -0.8:
            all_pre_snrs_by_band.setdefault(f["band"], []).append(snrs_emp[np.isfinite(snrs_emp)])

    for spec in target_epochs:
        label = spec["label"]
        if spec["mode"] == "single":
            band, mjd_t = spec["band"], spec["mjd"]
            # find closest key
            best_k = min(
                [k for k in epoch_ctrl_cache if k[0] == band],
                key=lambda k: abs(k[1] - mjd_t),
            )
            info = epoch_ctrl_cache[best_k]
            obs_snr = float(info["erow"]["snr"])
            obs_mv = float(info["erow"]["M_V"]) if np.isfinite(info["erow"]["M_V"]) else np.nan
            same_frame_null = info["snrs_emp"][np.isfinite(info["snrs_emp"])]
            pre_null = np.concatenate(all_pre_snrs_by_band.get(band, [same_frame_null]))

            n_sf = len(same_frame_null)
            k_sf = int(np.sum(same_frame_null >= obs_snr))
            p_sf = (k_sf + 1.0) / (n_sf + 1.0)

            n_pre = len(pre_null)
            k_pre = int(np.sum(pre_null >= obs_snr))
            p_pre = (k_pre + 1.0) / (n_pre + 1.0)
            p_gauss = 0.5 * (1.0 - float(pd.Series([obs_snr]).map(lambda z: __import__("math").erf(z / np.sqrt(2.0))).iloc[0]))

            results.append({
                "iau_name": iau, "label": label, "band": band, "mjd": float(info["erow"]["mjd"]),
                "age_d": float(info["erow"]["age_d"]), "M_V": obs_mv, "obs_snr_emp": obs_snr,
                "n_ctrl_same_frame": n_sf, "n_ge_same_frame": k_sf, "p_emp_same_frame": p_sf,
                "n_ctrl_pre_pool": n_pre, "n_ge_pre_pool": k_pre, "p_emp_pre_pool": p_pre,
                "p_gaussian_1sided": p_gauss,
                "ctrl_std_same_frame": float(np.std(same_frame_null)),
                "ctrl_q95_same_frame": float(np.quantile(same_frame_null, 0.95)),
                "ctrl_q99_same_frame": float(np.quantile(same_frame_null, 0.99)),
            })
        elif spec["mode"] == "combined_gi":
            # Inverse-variance weighted combined g+i SNR at the EXACT same control (x,y) positions
            mjd_t = spec["mjd"]
            kg = min([k for k in epoch_ctrl_cache if k[0] == "g"], key=lambda k: abs(k[1] - mjd_t))
            ki = min([k for k in epoch_ctrl_cache if k[0] == "i"], key=lambda k: abs(k[1] - mjd_t))
            ig, ii = epoch_ctrl_cache[kg], epoch_ctrl_cache[ki]

            # Observed combined SNR
            fg, eg = float(ig["erow"]["flux_ujy"]), float(ig["erow"]["err_ujy_emp"])
            fi, ei = float(ii["erow"]["flux_ujy"]), float(ii["erow"]["err_ujy_emp"])
            wg, wi = 1.0 / (eg ** 2), 1.0 / (ei ** 2)
            f_comb = (fg * wg + fi * wi) / (wg + wi)
            e_comb = 1.0 / np.sqrt(wg + wi)
            obs_snr = f_comb / e_comb

            # Same-position control combined SNR (accounts for any spatially correlated host residuals!)
            wg_c = 1.0 / (ig["errs_emp"] ** 2)
            wi_c = 1.0 / (ii["errs_emp"] ** 2)
            f_c = (ig["flxs"] * wg_c + ii["flxs"] * wi_c) / (wg_c + wi_c)
            e_c = 1.0 / np.sqrt(wg_c + wi_c)
            snr_c = f_c / e_c
            snr_c = snr_c[np.isfinite(snr_c)]

            # Also bootstrap 10,000 random pairs from pre-explosion g and i pools
            rng = np.random.default_rng(42)
            pg = np.concatenate(all_pre_snrs_by_band.get("g", [ig["snrs_emp"][np.isfinite(ig["snrs_emp"])]]))
            pi = np.concatenate(all_pre_snrs_by_band.get("i", [ii["snrs_emp"][np.isfinite(ii["snrs_emp"])]]))
            # Combine with observed relative weights
            w_rel_g = np.sqrt(wg / (wg + wi))
            w_rel_i = np.sqrt(wi / (wg + wi))
            boot_comb = w_rel_g * rng.choice(pg, size=10000, replace=True) + w_rel_i * rng.choice(pi, size=10000, replace=True)

            n_sf = len(snr_c)
            k_sf = int(np.sum(snr_c >= obs_snr))
            p_sf = (k_sf + 1.0) / (n_sf + 1.0)

            n_boot = len(boot_comb)
            k_boot = int(np.sum(boot_comb >= obs_snr))
            p_boot = (k_boot + 1.0) / (n_boot + 1.0)
            p_gauss = 0.5 * (1.0 - __import__("math").erf(obs_snr / np.sqrt(2.0)))

            results.append({
                "iau_name": iau, "label": label, "band": "g+i", "mjd": 0.5 * (float(ig["erow"]["mjd"]) + float(ii["erow"]["mjd"])),
                "age_d": 0.5 * (float(ig["erow"]["age_d"]) + float(ii["erow"]["age_d"])),
                "M_V": -12.30, "obs_snr_emp": obs_snr,
                "n_ctrl_same_frame": n_sf, "n_ge_same_frame": k_sf, "p_emp_same_frame": p_sf,
                "n_ctrl_pre_pool": n_boot, "n_ge_pre_pool": k_boot, "p_emp_pre_pool": p_boot,
                "p_gaussian_1sided": p_gauss,
                "ctrl_std_same_frame": float(np.std(snr_c)),
                "ctrl_q95_same_frame": float(np.quantile(snr_c, 0.95)),
                "ctrl_q99_same_frame": float(np.quantile(snr_c, 0.99)),
            })
    return results


def main():
    ctrl_pts = build_control_grid(npix=161, margin=22, step=11, exclude_r=14.0)
    print(f"Control aperture grid: {len(ctrl_pts)} positions per difference cutout")

    all_res = []
    all_res += vet_decam_target("2025mbz", [
        {"label": "MJD 60817.21 g hint", "mode": "single", "band": "g", "mjd": 60817.21},
        {"label": "MJD 60817.21 i hint", "mode": "single", "band": "i", "mjd": 60817.21},
        {"label": "MJD 60817.21 g+i combined hint", "mode": "combined_gi", "mjd": 60817.21},
        {"label": "MJD 60818.21 g detection", "mode": "single", "band": "g", "mjd": 60818.21},
        {"label": "MJD 60818.21 i detection", "mode": "single", "band": "i", "mjd": 60818.21},
    ], ctrl_pts)

    all_res += vet_decam_target("2021aabw", [
        {"label": "MJD 59481.35 i hint", "mode": "single", "band": "i", "mjd": 59481.35},
        {"label": "MJD 59483.37 i detection", "mode": "single", "band": "i", "mjd": 59483.37},
        {"label": "MJD 59483.37 z detection", "mode": "single", "band": "z", "mjd": 59483.37},
    ], ctrl_pts)

    df = pd.DataFrame(all_res)
    df.to_csv(RES / "candidate_bootstrap_vetting.csv", index=False)
    print("\n=== EMPIRICAL BOOTSTRAP VETTING RESULTS ===")
    cols = ["iau_name", "label", "band", "age_d", "M_V", "obs_snr_emp", "n_ctrl_same_frame", "n_ge_same_frame", "p_emp_same_frame", "p_emp_pre_pool", "p_gaussian_1sided"]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
