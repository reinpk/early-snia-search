#!/usr/bin/env python3
"""Phase 2 DECam forced PSF difference photometry and rolling time-bin stacking.

For each of the top 5 verified DECam targets in results/priority_ztf_decam.csv:
  1. Finds all public DECam instcal broadband (g/r/i/z) exposures in
     [est_t_fl - 15 d, est_t_fl + 15 d] plus up to 4 pre-explosion reference
     frames (mjd < est_t_fl - 30 d) per filter from data/decam_meta/decam_instcal_all.csv.
  2. Queries NOIRLab rectype=hdu to find the exact active CCD (hdu_idx + 1).
  3. Downloads only that single CCD (?hdus=0,<hdu_idx+1>), verifies WCS containment,
     and caches a compact 250x250 pixel (~65"x65") cutout FITS.
  4. Resamples each filter onto a common 161x161 tangent-plane grid centered on
     the SN, scales to common flux calibration (uJy), builds a clean pre-explosion
     median reference template (leave-one-out for baseline frames if no >30d
     reference exists), and subtracts the template.
  5. Performs forced Moffat-PSF photometry at the SN and 12 control positions,
     computes empirical noise scaling (k_ctrl, k_pre), refines t_fl, runs rolling
     time-bin stacking (2h, 6h, 12h, 24h), converts to M_V, and flags detections
     at age < 2 d and M_V > -13.

Outputs:
  results/lightcurves/<sn_id>_decam_epochs.csv
  results/lightcurves/<sn_id>_decam_stacked.csv
  results/decam_phase2_summary.csv
  results/decam_candidates.csv
"""
import io
import time
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
CUT_DIR = ROOT / "data" / "decam_cutouts"
LC_DIR.mkdir(parents=True, exist_ok=True)
CUT_DIR.mkdir(parents=True, exist_ok=True)

TODAY = pd.Timestamp("2026-12-26")

# Schlafly & Finkbeiner (2011) DECam R_V=3.1 extinction coefficients A_band / E(B-V)
EXT_COEFF = {"g": 3.237, "r": 2.176, "i": 1.595, "z": 1.217}
# Early blue SN Ia band -> V offset
BAND_TO_V = {"g": -0.01, "r": -0.01, "i": +0.15, "z": +0.30}


def load_decam_meta():
    d = pd.read_csv(ROOT / "data" / "decam_meta" / "decam_instcal_all.csv", low_memory=False)
    d["dt"] = pd.to_datetime(d["dateobs_center"], utc=True, format="mixed")
    d["mjd"] = d["dt"].map(lambda t: t.to_julian_date()) - 2400000.5
    d["release"] = pd.to_datetime(d["release_date"], errors="coerce")
    d = d[d["release"].notna() & (d["release"] <= TODAY)].copy()
    d["band"] = d["ifilter"].astype(str).str.split().str[0]
    d = d[d["band"].isin(["g", "r", "i", "z"])].copy()
    return d


def find_target_exposures(meta, ra, dec, est_t_fl):
    # Bounding-box spatial prefilter (radius <= 1.2 deg)
    cosd = np.cos(np.deg2rad(dec))
    dra = np.abs(((meta["ra_center"].values - ra + 180.0) % 360.0) - 180.0) * cosd
    ddec = np.abs(meta["dec_center"].values - dec)
    sub = meta[(dra <= 1.25) & (ddec <= 1.25)].copy()
    if len(sub) == 0:
        return pd.DataFrame()
    sub["phase"] = sub["mjd"] - est_t_fl
    win = sub[(sub["phase"] >= -8.0) & (sub["phase"] <= 5.0)].copy()
    if len(win) > 40:
        win["abs_p"] = np.abs(win["phase"])
        win = win.sort_values("abs_p").head(40).drop(columns=["abs_p"])
    win["role"] = "science"
    # Also select up to 4 pre-explosion reference frames per filter (mjd < est_t_fl - 30d)
    refs = []
    for band in win["band"].unique():
        rsub = sub[(sub["band"] == band) & (sub["phase"] < -30.0)].copy()
        if len(rsub) > 0:
            rsub["seeing_sort"] = rsub["seeing"].fillna(1.5)
            rsub = rsub.sort_values(["seeing_sort", "mjd"], ascending=[True, False]).head(4)
            rsub["role"] = "reference"
            refs.append(rsub)
    if refs:
        out = pd.concat([win] + refs, ignore_index=True)
    else:
        out = win
    return out.drop_duplicates(subset=["md5sum"]).sort_values("mjd").reset_index(drop=True)


def lookup_hdu(args):
    md5, ra, dec = args
    for attempt in range(3):
        try:
            r = requests.post(
                "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=100&rectype=hdu",
                json={
                    "outfields": ["md5sum", "hdu:hdu_idx", "hdu:ra_min", "hdu:ra_max", "hdu:dec_min", "hdu:dec_max"],
                    "search": [["instrument", "decam"], ["proc_type", "instcal"], ["md5sum", md5]],
                },
                timeout=30,
            )
            if not r.ok:
                time.sleep(1.5)
                continue
            js = r.json()
            if not isinstance(js, list) or len(js) <= 1:
                return md5, None
            for row in js[1:]:
                if None in (row.get("hdu:ra_min"), row.get("hdu:ra_max"), row.get("hdu:dec_min"), row.get("hdu:dec_max")):
                    continue
                rmin, rmax = float(row["hdu:ra_min"]), float(row["hdu:ra_max"])
                dmin, dmax = float(row["hdu:dec_min"]), float(row["hdu:dec_max"])
                in_ra = (rmin <= ra <= rmax) if (rmax - rmin) < 180 else (ra >= rmax or ra <= rmin)
                if in_ra and (dmin <= dec <= dmax):
                    return md5, int(row["hdu:hdu_idx"])
            return md5, None
        except Exception:
            time.sleep(1.5)
    return md5, None


def fetch_and_cutout(args):
    md5, hdu_idx, ra, dec, band, mjd, role, out_dir = args
    cut_path = out_dir / f"{md5}_{band}.fits"
    if cut_path.exists() and cut_path.stat().st_size > 2880:
        return md5, cut_path, "cached"

    # Try FITS HDU hdu_idx + 1 first (since hdu_idx is 0-based over image HDUs)
    for try_idx in (hdu_idx + 1, hdu_idx):
        if try_idx < 1:
            continue
        url = f"https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus=0,{try_idx}"
        for attempt in range(3):
            try:
                r = requests.get(url, timeout=90)
                if not r.ok or len(r.content) < 10000:
                    time.sleep(2)
                    continue
                hdul = fits.open(io.BytesIO(r.content))
                if len(hdul) < 2 or hdul[1].data is None:
                    hdul.close()
                    break
                h0 = hdul[0].header
                h1 = hdul[1].header
                data = hdul[1].data
                ny, nx = data.shape
                w = WCS(h1)
                x0, y0 = w.world_to_pixel_values(ra, dec)
                x0, y0 = float(x0), float(y0)
                if not (20 <= x0 < nx - 20 and 20 <= y0 < ny - 20):
                    hdul.close()
                    break  # wrong HDU or edge; try fallback
                # Extract 250x250 cutout
                half = 125
                ix, iy = int(np.round(x0)), int(np.round(y0))
                x1, x2 = max(0, ix - half), min(nx, ix + half)
                y1, y2 = max(0, iy - half), min(ny, iy + half)
                sub_data = data[y1:y2, x1:x2].astype(np.float32)
                sub_wcs = w.slice((slice(y1, y2), slice(x1, x2)))
                new_hdr = sub_wcs.to_header(relax=True)
                # Copy key photometric/meta headers from primary & extension
                for k in ["EXPTIME", "MAGZERO", "MAGZPT", "MAGZUNC", "MJD-OBS", "SEEING", "PHOTDPTH", "FILTER", "PROPID", "OBJECT"]:
                    if k in h0:
                        new_hdr[k] = h0[k]
                for k in ["EXTNAME", "FWHM", "AVSKY", "AVSIG", "GAIN", "SATURATE", "CCDNUM"]:
                    if k in h1:
                        new_hdr[k] = h1[k]
                new_hdr["MD5SUM"] = md5
                new_hdr["BAND"] = band
                new_hdr["MJD_CEN"] = float(mjd)
                new_hdr["ROLE"] = role
                fits.PrimaryHDU(data=sub_data, header=new_hdr).writeto(cut_path, overwrite=True)
                hdul.close()
                return md5, cut_path, "ok"
            except Exception as e:
                time.sleep(2)
    return md5, None, "miss"


def build_common_wcs(ra, dec, npix=161, scale_arcsec=0.263):
    w = WCS(naxis=2)
    w.wcs.crpix = [npix / 2.0 + 0.5, npix / 2.0 + 0.5]
    w.wcs.cdelt = [-scale_arcsec / 3600.0, scale_arcsec / 3600.0]
    w.wcs.crval = [ra, dec]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


def resample_to_grid(cut_path, grid_wcs, npix=161):
    with fits.open(cut_path) as hdul:
        data = hdul[0].data.astype(np.float64)
        hdr = hdul[0].header
        w_in = WCS(hdr)

    # Photometric zeropoint -> flux in uJy per ADU
    exptime = float(hdr.get("EXPTIME", 60.0))
    magzero = hdr.get("MAGZERO", np.nan)
    magzpt = hdr.get("MAGZPT", np.nan)
    if np.isfinite(magzero):
        zp = float(magzero)
    elif np.isfinite(magzpt):
        zp = float(magzpt) + 2.5 * np.log10(max(exptime, 1.0))
    else:
        return None

    # Sky background subtraction before resampling
    finite = data[np.isfinite(data)]
    if len(finite) < 500:
        return None
    sky = float(np.median(finite))
    data_sub = data - sky

    # Map grid pixel coordinates -> world -> input pixel coordinates
    yy, xx = np.mgrid[0:npix, 0:npix]
    ra_g, dec_g = grid_wcs.pixel_to_world_values(xx, yy)
    xin, yin = w_in.world_to_pixel_values(ra_g, dec_g)
    resampled = map_coordinates(
        np.nan_to_num(data_sub, nan=0.0),
        [yin, xin],
        order=3,
        mode="constant",
        cval=np.nan,
    )
    # Mask out-of-bounds pixels
    ny, nx = data.shape
    oob = (xin < 1) | (xin > nx - 2) | (yin < 1) | (yin > ny - 2)
    resampled[oob] = np.nan

    # Convert ADU to uJy per pixel
    scale_ujy = 10.0 ** (-0.4 * (zp - 23.9))
    img_ujy = resampled * scale_ujy

    fwhm_pix = float(hdr.get("FWHM", np.nan))
    if not np.isfinite(fwhm_pix) or fwhm_pix <= 1.0 or fwhm_pix > 15.0:
        seeing = float(hdr.get("SEEING", 1.2))
        fwhm_pix = (seeing if np.isfinite(seeing) and 0.4 < seeing < 4.0 else 1.2) / 0.263

    return {
        "img_ujy": img_ujy,
        "zp": zp,
        "exptime": exptime,
        "fwhm_pix": fwhm_pix,
        "mjd": float(hdr.get("MJD_CEN", hdr.get("MJD-OBS", np.nan))),
        "band": str(hdr.get("BAND", "")),
        "role": str(hdr.get("ROLE", "science")),
        "md5": str(hdr.get("MD5SUM", "")),
    }


def make_moffat_psf(fwhm_pix, size=25, beta=3.5):
    half = size // 2
    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    r2 = xx ** 2 + yy ** 2
    alpha = (fwhm_pix / 2.0) / np.sqrt(2.0 ** (1.0 / beta) - 1.0)
    psf = (1.0 + r2 / (alpha ** 2)) ** (-beta)
    psf /= np.sum(psf)
    return psf


def forced_psf_grid(diff_ujy, psf, x0, y0, r_in=18.0, r_out=40.0):
    ny, nx = diff_ujy.shape
    ph, pw = psf.shape
    hy, hx = ph // 2, pw // 2
    ix, iy = int(np.round(x0)), int(np.round(y0))
    if ix - hx < 0 or ix + hx + 1 > nx or iy - hy < 0 or iy + hy + 1 > ny:
        return np.nan, np.nan, 0.0
    yy, xx = np.ogrid[:ny, :nx]
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    ann = diff_ujy[(r2 >= r_in ** 2) & (r2 <= r_out ** 2)]
    ann = ann[np.isfinite(ann)]
    if len(ann) < 50:
        return np.nan, np.nan, 0.0
    bg = float(np.median(ann))
    sig_pix = 1.4826 * float(np.median(np.abs(ann - bg)))
    keep = np.abs(ann - bg) < 5.0 * max(sig_pix, 1e-9)
    if np.sum(keep) >= 30:
        bg = float(np.median(ann[keep]))
        sig_pix = 1.4826 * float(np.median(np.abs(ann[keep] - bg)))
    if not np.isfinite(sig_pix) or sig_pix <= 0:
        return np.nan, np.nan, 0.0

    stamp = diff_ujy[iy - hy : iy + hy + 1, ix - hx : ix + hx + 1] - bg
    good = np.isfinite(stamp)
    gw = float(np.sum(psf[good]))
    if gw < 0.85:
        return np.nan, np.nan, gw
    p_g = psf[good]
    s_g = stamp[good]
    denom = float(np.sum(p_g ** 2))
    flux_ujy = float(np.sum(p_g * s_g) / denom)
    err_ujy = float(sig_pix / np.sqrt(denom))
    return flux_ujy, err_ujy, gw


def fit_powerlaw_tfl(df, est_t_fl, disc_mjd):
    sub = df[df["good"]].sort_values("mjd").copy()
    sig5 = sub[sub["flux_ujy"] / sub["err_ujy_emp"] >= 5.0].sort_values("mjd")
    if len(sig5) < 3:
        return est_t_fl, np.nan, "catalog_fallback (<3 5sigma rise epochs)"
    first_det = float(sig5["mjd"].iloc[0])
    rsub = sub[(sub["mjd"] >= first_det - 10.0) & (sub["mjd"] <= first_det + 8.0)].copy()
    bands = sorted(rsub["filter"].unique())
    if len(rsub) < 5:
        return est_t_fl, np.nan, "catalog_fallback (short rise)"
    t_arr = rsub["mjd"].values
    f_arr = rsub["flux_ujy"].values
    e_arr = np.sqrt(rsub["err_ujy_emp"].values ** 2 + (0.05 * np.maximum(f_arr, 0.0)) ** 2)
    b_idx = np.array([bands.index(b) for b in rsub["filter"].values])
    t_lo, t_hi = first_det - 10.0, first_det - 0.05

    def loss(params):
        t0, alpha = params
        if not (t_lo <= t0 <= t_hi) or not (1.2 <= alpha <= 2.8):
            return 1e18
        dt = np.maximum(t_arr - t0, 0.0)
        basis = dt ** alpha
        chi2 = 0.0
        for bi in range(len(bands)):
            m = b_idx == bi
            if not np.any(m):
                continue
            w = 1.0 / (e_arr[m] ** 2)
            bb = basis[m]
            denom = float(np.sum(w * bb * bb))
            amp = max(0.0, float(np.sum(w * bb * f_arr[m]) / denom)) if denom > 0 else 0.0
            chi2 += float(np.sum(((f_arr[m] - amp * bb) / e_arr[m]) ** 2))
        chi2 += ((alpha - 2.0) / 0.4) ** 2
        return chi2

    best_val, best_p = 1e18, (first_det - 2.0, 2.0)
    for t_try in np.linspace(t_lo, t_hi, 30):
        for a_try in (1.6, 2.0, 2.4):
            val = loss((t_try, a_try))
            if val < best_val:
                best_val, best_p = val, (t_try, a_try)
    res = minimize(loss, best_p, method="Nelder-Mead", options={"maxiter": 400})
    t_fit, a_fit = float(res.x[0]), float(res.x[1])
    if t_lo <= t_fit <= t_hi and np.isfinite(t_fit):
        return t_fit, a_fit, f"powerlaw_fit(alpha={a_fit:.2f})"
    return est_t_fl, np.nan, "catalog_fallback"


def rolling_stack(df, t_fl, dist_mod, ebv_mw, bin_hours=(2.0, 6.0, 12.0, 24.0)):
    rows = []
    sub = df[df["good"] & (df["mjd"] >= t_fl - 4.0) & (df["mjd"] <= t_fl + 4.0)].copy()
    for band, g in sub.groupby("filter"):
        g = g.sort_values("mjd").reset_index(drop=True)
        if len(g) < 2:
            continue
        A_b = EXT_COEFF.get(band, 3.1) * ebv_mw
        dV = BAND_TO_V.get(band, 0.0)
        for bh in bin_hours:
            bw_d = bh / 24.0
            seen = set()
            for i in range(len(g)):
                t_c = g.loc[i, "mjd"]
                m = (g["mjd"] >= t_c - 0.5 * bw_d) & (g["mjd"] <= t_c + 0.5 * bw_d)
                idxs = tuple(g.index[m].tolist())
                if len(idxs) < 2 or idxs in seen:
                    continue
                seen.add(idxs)
                gg = g.loc[list(idxs)]
                w = 1.0 / (gg["err_ujy_emp"].values ** 2)
                f_st = float(np.sum(w * gg["flux_ujy"].values) / np.sum(w))
                e_st = float(1.0 / np.sqrt(np.sum(w)))
                snr = f_st / e_st if e_st > 0 else np.nan
                t_mean = float(np.average(gg["mjd"].values, weights=w))
                age_d = t_mean - t_fl
                m_ab = 23.9 - 2.5 * np.log10(f_st) if f_st > 0 else np.nan
                m_lim3 = 23.9 - 2.5 * np.log10(3.0 * e_st) if e_st > 0 else np.nan
                M_V = (m_ab - A_b + dV - dist_mod) if np.isfinite(m_ab) else np.nan
                M_V_lim3 = (m_lim3 - A_b + dV - dist_mod) if np.isfinite(m_lim3) else np.nan
                rows.append({
                    "filter": band, "bin_hours": bh, "n_exp": len(idxs),
                    "mjd_mean": t_mean, "age_d": age_d, "flux_ujy": f_st,
                    "err_ujy_emp": e_st, "snr": snr, "mag_ab": m_ab,
                    "mag_lim3": m_lim3, "M_V": M_V, "M_V_lim3": M_V_lim3,
                })
    return pd.DataFrame(rows)


def process_target(trow, meta):
    iau = trow["iau_name"]
    sid = str(trow["sn_id"])
    ra, dec = float(trow["ra_deg"]), float(trow["dec_deg"])
    dist_mod = float(trow["dist_mod"])
    ebv_mw = float(trow["ebv_mw"]) if np.isfinite(trow["ebv_mw"]) else float(trow["av_mw"]) / 3.1
    est_t_fl = float(trow["est_t_fl_mjd"])
    disc_mjd = float(trow["disc_mjd"])
    print(f"\n=== DECam {iau} (d={trow['dist_mpc']:.1f} Mpc, est_t_fl={est_t_fl:.2f}) ===", flush=True)

    exps = find_target_exposures(meta, ra, dec, est_t_fl)
    print(f"  Candidate DECam exposures (sci+ref): {len(exps)} (sci={(exps['role']=='science').sum()}, ref={(exps['role']=='reference').sum()})", flush=True)
    if len(exps) == 0:
        return None, []

    with ThreadPoolExecutor(max_workers=8) as ex:
        hdu_hits = dict(ex.map(lookup_hdu, [(r.md5sum, ra, dec) for r in exps.itertuples()]))

    exps["hdu_idx"] = exps["md5sum"].map(hdu_hits)
    exps = exps[exps["hdu_idx"].notna()].copy()
    print(f"  Active CCD hits: {len(exps)} (sci={(exps['role']=='science').sum()}, ref={(exps['role']=='reference').sum()})", flush=True)
    if len(exps) == 0:
        return None, []

    tdir = CUT_DIR / sid
    tdir.mkdir(parents=True, exist_ok=True)
    dl_jobs = [
        (r.md5sum, int(r.hdu_idx), ra, dec, r.band, r.mjd, r.role, tdir)
        for r in exps.itertuples()
    ]
    with ThreadPoolExecutor(max_workers=8) as ex:
        dl_res = list(ex.map(fetch_and_cutout, dl_jobs))

    cut_paths = [p for _, p, st in dl_res if p is not None]
    print(f"  Valid 250x250 cutouts extracted: {len(cut_paths)}/{len(dl_jobs)}", flush=True)
    if not cut_paths:
        return None, []

    grid_wcs = build_common_wcs(ra, dec, npix=161, scale_arcsec=0.263)
    cx0, cy0 = 80.0, 80.0

    # Resample all cutouts onto the common grid
    frames_by_band = {}
    for cp in cut_paths:
        fr = resample_to_grid(cp, grid_wcs, npix=161)
        if fr is not None:
            frames_by_band.setdefault(fr["band"], []).append(fr)

    ep_rows = []
    all_ctrl_z = {}
    sub_notes = []

    for band, flist in sorted(frames_by_band.items()):
        ext_refs = [f for f in flist if f["role"] == "reference"]
        sci_frames = sorted([f for f in flist if f["role"] == "science"], key=lambda x: x["mjd"])
        pre_sci = [f for f in sci_frames if f["mjd"] < est_t_fl - 2.0]

        if len(ext_refs) >= 1:
            ref_img = np.nanmedian(np.stack([f["img_ujy"] for f in ext_refs], axis=0), axis=0)
            ref_mode = f"ext_ref(n={len(ext_refs)})"
        elif len(pre_sci) >= 2:
            ref_img = None  # use leave-one-out for pre_sci, full pre_sci median for early/post
            ref_mode = f"pre_sci_LOO(n={len(pre_sci)})"
        elif len(pre_sci) == 1:
            ref_img = pre_sci[0]["img_ujy"]
            ref_mode = "single_pre_ref"
        else:
            ref_img = np.zeros((161, 161), dtype=np.float64)
            ref_mode = "unsubtracted"
        sub_notes.append(f"{band}:{ref_mode}")

        for sf in sci_frames:
            if ref_img is not None:
                # Avoid subtracting single_pre_ref from itself
                if ref_mode == "single_pre_ref" and sf["md5"] == pre_sci[0]["md5"]:
                    continue
                diff = sf["img_ujy"] - ref_img
            else:
                # Leave-one-out median if sf is in pre_sci
                pool = [f["img_ujy"] for f in pre_sci if f["md5"] != sf["md5"]]
                if len(pool) == 0:
                    continue
                diff = sf["img_ujy"] - np.nanmedian(np.stack(pool, axis=0), axis=0)

            # Save difference stamp for plotting if needed
            psf = make_moffat_psf(sf["fwhm_pix"], size=25, beta=3.5)
            f_sn, e_sn, gw = forced_psf_grid(diff, psf, cx0, cy0)
            if not np.isfinite(f_sn) or not np.isfinite(e_sn) or e_sn <= 0:
                continue

            # 12 control positions (6 at 45 pix ~ 11.8", 6 at 62 pix ~ 16.3")
            ctrl_z = []
            for rad in (42.0, 58.0):
                for k in range(6):
                    ang = 2.0 * np.pi * k / 6.0 + (0.52 if rad > 50 else 0.0)
                    px, py = cx0 + rad * np.cos(ang), cy0 + rad * np.sin(ang)
                    cf, ce, cgw = forced_psf_grid(diff, psf, px, py)
                    if np.isfinite(cf) and np.isfinite(ce) and ce > 0 and cgw >= 0.85:
                        ctrl_z.append(cf / ce)
            all_ctrl_z.setdefault(band, []).extend(ctrl_z)

            ep_rows.append({
                "iau_name": iau,
                "sn_id": sid,
                "md5": sf["md5"],
                "mjd": sf["mjd"],
                "filter": band,
                "exptime_s": sf["exptime"],
                "zp": sf["zp"],
                "fwhm_pix": sf["fwhm_pix"],
                "ref_mode": ref_mode,
                "good_weight": gw,
                "flux_ujy_raw": f_sn,
                "err_ujy_formal": e_sn,
                "n_ctrl": len(ctrl_z),
            })

    if not ep_rows:
        return None, []
    df = pd.DataFrame(ep_rows).sort_values("mjd").reset_index(drop=True)
    df["good"] = (df["good_weight"] >= 0.85) & np.isfinite(df["flux_ujy_raw"]) & (df["err_ujy_formal"] > 0)

    k_ctrl_map = {}
    for band, zlist in all_ctrl_z.items():
        if len(zlist) >= 8:
            arr = np.array(zlist)
            k_ctrl_map[band] = max(1.0, 1.4826 * float(np.median(np.abs(arr - np.median(arr)))))
        else:
            k_ctrl_map[band] = 1.0
    df["k_ctrl"] = df["filter"].map(lambda b: k_ctrl_map.get(b, 1.0))
    df["flux_ujy"] = df["flux_ujy_raw"]
    df["err_ujy_emp"] = df["err_ujy_formal"] * df["k_ctrl"]

    t_fl, alpha_fit, t_fl_method = fit_powerlaw_tfl(df, est_t_fl, disc_mjd)

    k_pre_map, base_off_map = {}, {}
    for band, g in df[df["good"] & (df["mjd"] < t_fl - 2.0)].groupby("filter"):
        if len(g) >= 3:
            med = float(np.median(g["flux_ujy_raw"]))
            z_pre = (g["flux_ujy_raw"].values - med) / g["err_ujy_formal"].values
            k_pre_map[band] = max(1.0, 1.4826 * float(np.median(np.abs(z_pre - np.median(z_pre)))))
            base_off_map[band] = med if len(g) >= 4 else 0.0
        else:
            k_pre_map[band] = 1.0
            base_off_map[band] = 0.0

    df["baseline_offset_ujy"] = df["filter"].map(lambda b: base_off_map.get(b, 0.0))
    df["k_pre"] = df["filter"].map(lambda b: k_pre_map.get(b, 1.0))
    df["k_emp"] = np.maximum(df["k_ctrl"], df["k_pre"])
    df["flux_ujy"] = df["flux_ujy_raw"] - df["baseline_offset_ujy"]
    df["err_ujy_emp"] = df["err_ujy_formal"] * df["k_emp"]

    t_fl, alpha_fit, t_fl_method = fit_powerlaw_tfl(df, est_t_fl, disc_mjd)

    df["age_d"] = df["mjd"] - t_fl
    df["snr"] = df["flux_ujy"] / df["err_ujy_emp"]
    df["mag_ab"] = np.where(df["flux_ujy"] > 0, 23.9 - 2.5 * np.log10(np.maximum(df["flux_ujy"], 1e-9)), np.nan)
    df["mag_lim3"] = 23.9 - 2.5 * np.log10(3.0 * df["err_ujy_emp"])
    df["A_band"] = df["filter"].map(lambda b: EXT_COEFF.get(b, 3.1) * ebv_mw)
    df["dV_band"] = df["filter"].map(lambda b: BAND_TO_V.get(b, 0.0))
    df["M_V"] = df["mag_ab"] - df["A_band"] + df["dV_band"] - dist_mod
    df["M_V_lim3"] = df["mag_lim3"] - df["A_band"] + df["dV_band"] - dist_mod

    df.to_csv(LC_DIR / f"{sid}_decam_epochs.csv", index=False)
    st = rolling_stack(df, t_fl, dist_mod, ebv_mw)
    st.to_csv(LC_DIR / f"{sid}_decam_stacked.csv", index=False)

    cands = []
    good_ep = df[df["good"] & (df["age_d"] >= -0.5) & (df["age_d"] < 2.0) & (df["snr"] >= 3.0) & (df["M_V"] > -13.0)]
    for _, r in good_ep.iterrows():
        cands.append({
            "archive": "DECam", "iau_name": iau, "sn_id": sid, "mode": "single",
            "bin_hours": 0.0, "n_exp": 1, "filter": r["filter"],
            "mjd": r["mjd"], "age_d": r["age_d"], "flux_ujy": r["flux_ujy"],
            "err_ujy_emp": r["err_ujy_emp"], "snr": r["snr"],
            "mag_ab": r["mag_ab"], "M_V": r["M_V"],
            "t_fl_mjd": t_fl, "t_fl_method": t_fl_method,
        })
    if len(st):
        good_st = st[(st["age_d"] >= -0.5) & (st["age_d"] < 2.0) & (st["snr"] >= 3.0) & (st["M_V"] > -13.0)]
        for _, r in good_st.iterrows():
            cands.append({
                "archive": "DECam", "iau_name": iau, "sn_id": sid, "mode": f"stack_{int(r['bin_hours'])}h",
                "bin_hours": r["bin_hours"], "n_exp": int(r["n_exp"]), "filter": r["filter"],
                "mjd": r["mjd_mean"], "age_d": r["age_d"], "flux_ujy": r["flux_ujy"],
                "err_ujy_emp": r["err_ujy_emp"], "snr": r["snr"],
                "mag_ab": r["mag_ab"], "M_V": r["M_V"],
                "t_fl_mjd": t_fl, "t_fl_method": t_fl_method,
            })

    early_ep = df[df["good"] & (df["age_d"] >= 0.0) & (df["age_d"] < 2.0)]
    early_st = st[(st["age_d"] >= 0.0) & (st["age_d"] < 2.0)] if len(st) else pd.DataFrame()
    pre_ep = df[df["good"] & (df["age_d"] < -2.0)]
    deep_ep = float(early_ep["M_V_lim3"].max()) if len(early_ep) else np.nan
    deep_st = float(early_st["M_V_lim3"].max()) if len(early_st) else np.nan
    deepest_M_V_lim3 = np.nanmax([deep_ep, deep_st]) if (np.isfinite(deep_ep) or np.isfinite(deep_st)) else np.nan
    n_c3 = sum(1 for c in cands if c["snr"] >= 3.0)
    n_c5 = sum(1 for c in cands if c["snr"] >= 5.0)
    k_med = float(df["k_emp"].median())
    print(f"  t_fl={t_fl:.2f} ({t_fl_method}), good={int(df['good'].sum())}, pre={len(pre_ep)}, early={len(early_ep)}, k={k_med:.2f}, Mlim3={deepest_M_V_lim3:.2f}, cands={n_c3}/{n_c5} [{', '.join(sub_notes)}]", flush=True)

    summary = {
        "archive": "DECam",
        "iau_name": iau,
        "sn_id": sid,
        "dist_mpc": float(trow["dist_mpc"]),
        "dist_mod": dist_mod,
        "ebv_mw": ebv_mw,
        "disc_mjd": disc_mjd,
        "est_t_fl_mjd": est_t_fl,
        "refined_t_fl_mjd": t_fl,
        "t_fl_method": t_fl_method,
        "n_epochs_total": int(df["good"].sum()),
        "n_epochs_pre": len(pre_ep),
        "n_epochs_early_0_2d": len(early_ep),
        "median_k_ctrl": float(df["k_ctrl"].median()),
        "median_k_pre": float(df["k_pre"].median()),
        "median_k_emp": k_med,
        "deepest_3sig_M_V_single": deep_ep,
        "deepest_3sig_M_V_stacked": deep_st,
        "deepest_3sig_M_V_overall": deepest_M_V_lim3,
        "n_flagged_3sig_Mgt13": n_c3,
        "n_flagged_5sig_Mgt13": n_c5,
        "notes": "NOIRLab DECam instcal difference photometry: " + "; ".join(sub_notes),
    }
    return summary, cands


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Run DECam forced PSF difference photometry and rolling stacking.")
    ap.add_argument("--targets", default=str(RES / "priority_ztf_decam.csv"))
    ap.add_argument("--out-summary", default=str(RES / "decam_phase2_summary.csv"))
    ap.add_argument("--out-candidates", default=str(RES / "decam_candidates.csv"))
    args = ap.parse_args()

    pri = pd.read_csv(args.targets)
    dec_targets = pri[pri["archive"] == "DECam"].copy()
    print(f"Loading local DECam instcal metadata for {len(dec_targets)} targets from {args.targets}...", flush=True)
    meta = load_decam_meta()
    summaries, all_cands = [], []
    for _, trow in dec_targets.iterrows():
        s, c = process_target(trow, meta)
        if s is not None:
            summaries.append(s)
        all_cands.extend(c)

    sdf = pd.DataFrame(summaries)
    cdf = pd.DataFrame(all_cands)
    sdf.to_csv(args.out_summary, index=False)
    cdf.to_csv(args.out_candidates, index=False)
    print("\n=== DECAM PHASE 2 SUMMARY ===")
    if len(sdf):
        print(sdf[["iau_name", "dist_mpc", "refined_t_fl_mjd", "t_fl_method", "n_epochs_total", "n_epochs_early_0_2d", "median_k_emp", "deepest_3sig_M_V_overall", "n_flagged_3sig_Mgt13", "n_flagged_5sig_Mgt13"]].to_string(index=False))
    if len(cdf):
        print("\n=== DECAM CANDIDATE DETECTIONS (age in [-0.5, 2.0) d, SNR >= 3, M_V > -13) ===")
        print(cdf.sort_values(["iau_name", "snr"], ascending=[True, False]).to_string(index=False))
    else:
        print("\nNo DECam candidate detections at age < 2 d and M_V > -13.")


if __name__ == "__main__":
    main()
