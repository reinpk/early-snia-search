#!/usr/bin/env python3
"""Vet Phase 3 ZTF candidates (TNS metadata, peak colors, 100-aperture bootstrap)
and compile unified master_photometry_summary.csv across Phase 2 + Phase 3.

Outputs:
  results/candidate_bootstrap_vetting.csv  (DECam + Phase 3 ZTF bootstrap p-values)
  results/master_photometry_summary.csv    (unified 30 verified-z targets: 19 ZTF + 11 DECam)
"""
import math
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_ztf_photometry as zp

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
CAT = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
TNS = pd.read_csv("/workspace/early-snia-tess/data/raw/tns_public_objects.csv", skiprows=1, low_memory=False)


def vet_ztf_bootstrap(sn_id, specs):
    """Run >=100 control-aperture spatial+temporal bootstrap on cached ZTF diffimg cutouts."""
    row = CAT[CAT.sn_id == sn_id].iloc[0]
    iau = row.iau_name
    ra, dec = float(row.ra_deg), float(row.dec_deg)
    ep_df = pd.read_csv(RES / "lightcurves" / f"{sn_id}_ztf_epochs.csv")
    cut_dir = ROOT / "data" / "ztf_cutouts" / sn_id

    # Build a dense grid of >=100 control positions in ZTF cutouts (~60x60 or ~100x100 px)
    # We'll determine grid dynamically from image shape, excluding central r < 8 px and margin 10 px
    pre_snrs_by_band = {}
    ep_cache = {}

    for _, erow in ep_df[ep_df["good"]].iterrows():
        # Match cutout file
        mjd = float(erow["mjd"])
        band = str(erow["filter"])
        # Only need pre-explosion frames + target epochs
        is_target = any(abs(mjd - s["mjd"]) < 0.15 and (s["band"] == band or s["mode"] == "combined_gri") for s in specs)
        is_pre = float(erow["age_d"]) < -1.0
        if not (is_target or is_pre):
            continue

        # Find matching diffimg & psf files in cut_dir via tag
        tag = str(erow.get("tag", ""))
        if not tag or tag == "nan":
            continue
        dp_path = cut_dir / f"{tag}_diff.fits"
        pp_path = cut_dir / f"{tag}_psf.fits"
        if not (dp_path.exists() and pp_path.exists()):
            continue

        try:
            with fits.open(dp_path) as hd:
                hdu = hd[1] if (len(hd) > 1 and hd[0].data is None) else hd[0]
                img = hdu.data.astype(np.float64)
                hdr = hdu.header
                w = WCS(hdr)
            with fits.open(pp_path) as hp:
                phdu = hp[1] if (len(hp) > 1 and hp[0].data is None) else hp[0]
                psf = phdu.data.astype(np.float64)
            psf = np.nan_to_num(psf, nan=0.0)
            psf_sum = np.sum(psf)
            if psf_sum <= 0:
                continue
            psf /= psf_sum
            x0, y0 = w.world_to_pixel_values(ra, dec)
            x0, y0 = float(x0), float(y0)
            ny, nx = img.shape
            margin = max(10, psf.shape[0] // 2 + 2)
            # Step size so we get ~100-140 points
            span = min(nx, ny) - 2 * margin
            step = max(4, int(span / 11))
            pts = []
            for y in range(margin, ny - margin + 1, step):
                for x in range(margin, nx - margin + 1, step):
                    if np.hypot(x - x0, y - y0) >= 8.0:
                        pts.append((float(x), float(y)))
            k_emp = float(erow["k_emp"]) if np.isfinite(erow["k_emp"]) else 1.0
            # MAGZP not needed for SNR ratio; proceed directly

            snrs = []
            for ux, uy in pts:
                f_adu, e_adu, _bg, _sp, gw = zp.forced_psf_at_xy(img, psf, ux, uy)
                if np.isfinite(f_adu) and np.isfinite(e_adu) and e_adu > 0 and gw >= 0.85:
                    snrs.append((f_adu / e_adu) / k_emp)
            snrs = np.array(snrs)
            if is_pre and len(snrs) > 20:
                pre_snrs_by_band.setdefault(band, []).append(snrs)
            if is_target:
                ep_cache[(band, round(mjd, 4))] = {"erow": erow, "snrs": snrs}
        except Exception:
            continue

    out = []
    for spec in specs:
        if spec["mode"] == "single":
            band, mjd_t = spec["band"], spec["mjd"]
            cands = [k for k in ep_cache if k[0] == band]
            if not cands:
                continue
            best_k = min(cands, key=lambda k: abs(k[1] - mjd_t))
            info = ep_cache[best_k]
            erow = info["erow"]
            obs_snr = float(erow["snr"])
            sf = info["snrs"]
            pre = np.concatenate(pre_snrs_by_band.get(band, [sf]))
            n_sf, k_sf = len(sf), int(np.sum(sf >= obs_snr))
            n_pre, k_pre = len(pre), int(np.sum(pre >= obs_snr))
            p_sf = (k_sf + 1.0) / (n_sf + 1.0)
            p_pre = (k_pre + 1.0) / (n_pre + 1.0)
            p_g = 0.5 * (1.0 - math.erf(obs_snr / math.sqrt(2.0)))
            out.append({
                "iau_name": iau, "label": spec["label"], "band": band, "mjd": float(erow["mjd"]),
                "age_d": float(erow["age_d"]), "M_V": float(erow["M_V"]), "obs_snr_emp": obs_snr,
                "n_ctrl_same_frame": n_sf, "n_ge_same_frame": k_sf, "p_emp_same_frame": p_sf,
                "n_ctrl_pre_pool": n_pre, "n_ge_pre_pool": k_pre, "p_emp_pre_pool": p_pre,
                "p_gaussian_1sided": p_g,
                "ctrl_std_same_frame": float(np.std(sf)),
                "ctrl_q95_same_frame": float(np.quantile(sf, 0.95)),
                "ctrl_q99_same_frame": float(np.quantile(sf, 0.99)),
            })
    return out


def main():
    print("=== TNS METADATA FOR STANDOUT TARGETS ===")
    for sid in ["2025mbz", "2021jag", "2022dmf", "2021aabw", "2024kce", "2022hrs", "2021qvv", "2022ywf", "2021soe", "2026afco"]:
        r = TNS[TNS["name"].astype(str) == sid]
        if len(r):
            r = r.iloc[0]
            print(f"  {sid:8s} | disc={r['discoverydate']} | mag={r['discoverymag']} ({r['filter']}) | grp={r['reporting_group']} | type={r['type']} | z={r['redshift']} | bib={r['Discovery_ADS_bibcode']}")

    print("\n=== PEAK MAG & COLOR CHECK (HOST REDDENING) ===")
    for sid in ["2022hrs", "2021qvv", "2022ywf", "2026afco"]:
        df = pd.read_csv(RES / "lightcurves" / f"{sid}_ztf_epochs.csv")
        g = df[df["good"]]
        print(f"  {sid}:")
        for b in ["zg", "zr", "zi"]:
            gb = g[g["filter"] == b]
            if len(gb):
                idx = gb["flux_ujy"].idxmax()
                print(f"    {b}: peak mjd={gb.loc[idx,'mjd']:.2f}, mag={gb.loc[idx,'mag_ab']:.2f}, M_V={gb.loc[idx,'M_V']:.2f}, snr={gb.loc[idx,'snr']:.1f}")

    # Run ZTF bootstrap vetting on standout Phase 3 ZTF detections
    ztf_boot = []
    ztf_boot += vet_ztf_bootstrap("2022hrs", [
        {"label": "MJD 59682.21 zg detection", "mode": "single", "band": "zg", "mjd": 59682.2137},
        {"label": "MJD 59682.26 zi detection", "mode": "single", "band": "zi", "mjd": 59682.2553},
        {"label": "MJD 59682.32 zr detection", "mode": "single", "band": "zr", "mjd": 59682.3164},
    ])
    ztf_boot += vet_ztf_bootstrap("2021qvv", [
        {"label": "MJD 59386.23 zi detection", "mode": "single", "band": "zi", "mjd": 59386.2332},
        {"label": "MJD 59387.28 zg detection", "mode": "single", "band": "zg", "mjd": 59387.2801},
    ])
    ztf_boot += vet_ztf_bootstrap("2026afco", [
        {"label": "MJD 61321.43 zi detection", "mode": "single", "band": "zi", "mjd": 61321.4343},
        {"label": "MJD 61321.48 zr hint", "mode": "single", "band": "zr", "mjd": 61321.4825},
        {"label": "MJD 61322.45 zg detection", "mode": "single", "band": "zg", "mjd": 61322.4548},
        {"label": "MJD 61322.48 zr detection", "mode": "single", "band": "zr", "mjd": 61322.4759},
    ])

    if ztf_boot:
        existing = pd.read_csv(RES / "candidate_bootstrap_vetting.csv")
        # Remove any prior ZTF rows so script is idempotent
        existing = existing[~existing["iau_name"].isin(["SN 2022hrs", "SN 2021qvv", "SN 2026afco"])]
        merged_boot = pd.concat([existing, pd.DataFrame(ztf_boot)], ignore_index=True)
        merged_boot.to_csv(RES / "candidate_bootstrap_vetting.csv", index=False)
        print("\n=== UPDATED BOOTSTRAP VETTING (ZTF PHASE 3 ROWS) ===")
        cols = ["iau_name", "label", "band", "age_d", "M_V", "obs_snr_emp", "n_ctrl_same_frame", "n_ge_same_frame", "p_emp_same_frame", "n_ctrl_pre_pool", "p_emp_pre_pool"]
        print(pd.DataFrame(ztf_boot)[cols].to_string(index=False))

    # Compile unified master_photometry_summary.csv (30 verified-z targets: 19 ZTF + 11 DECam)
    p2 = pd.read_csv(RES / "phase2_photometry_summary.csv")
    p2_ok = p2[p2["redshift_verified"] == True].copy()
    p2_ok["phase"] = "Phase 2"

    z3 = pd.read_csv(RES / "ztf_phase3_summary.csv")
    z3["phase"] = "Phase 3"
    d3 = pd.read_csv(RES / "decam_phase3_summary.csv")
    d3["phase"] = "Phase 3"

    p3 = pd.concat([z3, d3], ignore_index=True)
    p3 = p3.merge(CAT[["iau_name", "z", "z_tns", "sn_type"]], on="iau_name", how="left")
    p3["cat_z"] = p3["z"]
    p3["tns_z"] = p3["z_tns"]
    p3["redshift_verified"] = True

    vet_notes = {
        "SN 2022hrs": "ULTRA-EARLY PRE-DISCOVERY DETECTION: MJD 59682.21-59682.32 zg (3.2s, M_V=-10.83), zi (5.5s, M_V=-11.39), zr (14.9s, M_V=-12.21) at age 0.14-0.25 d (3.3-3.4 d before Itagaki TNS disc); deep pre-explosion non-det to M_V>-10.39. Known nearby SN Ia (NGC 4647, RNAAS 2023).",
        "SN 2021qvv": "ULTRA-EARLY PRE-DISCOVERY DETECTION (Ia-91bg): MJD 59386.23 zi (6.83s, i=18.92, M_V=-11.89) at age ~0.05 d (2.02 d before TNS disc) & MJD 59387.28 zg (6.53s stacked, M_V=-12.85); pre-explosion MJD 59385 non-det to M_V>-10.80. Graur+2023 studied late-time NIR only; early MJD 59386 zi epoch unreported.",
        "SN 2022ywf": "KNOWN TYPE Iax: MJD 59880.18-59880.30 zr/zg/zi detections (7-12.5s, M_V=-12.56 to -12.96) at discovery night (age 1.56-1.68 d); published in A&A 2026 (low-luminosity Type Iax).",
        "SN 2021soe": "SINGLE-FRAME GLITCH REJECTED: MJD 59401.371 zg (3.13s) contradicted 8 min later by MJD 59401.377 zg (-0.27s); deep non-det to M_V>-11.44.",
        "SN 2026afco": "PRE-DISCOVERY DETECTION (UNREPORTED): MJD 61321.43 zi (3.34s, i=21.18, M_V=-12.81) + MJD 61321.48 zr (2.00s, M_V=-11.97) at age 1.81 d (2.28 d before TNS disc), rising to MJD 61322.46 zg/zr (4.7-5.5s, M_V=-13.0); check host reddening.",
    }
    p3["vetting_summary"] = p3["iau_name"].map(lambda n: vet_notes.get(n, "Deep early non-detection / no M_V > -13 candidate at age < 2 d."))

    p2_ok = p2_ok.merge(CAT[["iau_name", "sn_type"]], on="iau_name", how="left")
    common_cols = [
        "phase", "archive", "iau_name", "sn_id", "sn_type", "cat_z", "tns_z", "redshift_verified",
        "dist_mpc", "dist_mod", "ebv_mw", "disc_mjd", "est_t_fl_mjd", "refined_t_fl_mjd", "t_fl_method",
        "n_epochs_total", "n_epochs_pre", "n_epochs_early_0_2d",
        "median_k_ctrl", "median_k_pre", "median_k_emp",
        "deepest_3sig_M_V_single", "deepest_3sig_M_V_stacked", "deepest_3sig_M_V_overall",
        "n_flagged_3sig_Mgt13", "n_flagged_5sig_Mgt13", "vetting_summary", "notes",
    ]
    master = pd.concat([p2_ok[common_cols], p3[common_cols]], ignore_index=True)
    master.to_csv(RES / "master_photometry_summary.csv", index=False)
    print(f"\nSaved results/master_photometry_summary.csv with {len(master)} verified-z targets "
          f"({(master.archive=='ZTF').sum()} ZTF + {(master.archive=='DECam').sum()} DECam).")


if __name__ == "__main__":
    main()
