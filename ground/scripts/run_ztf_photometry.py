#!/usr/bin/env python3
"""Phase 2 ZTF forced PSF difference photometry and rolling time-bin stacking (v2).

Fixes over v1:
  - Rejects corrupted/zeroed ZTF difference cutouts via sig_pix_dn > 1.0 and
    mag_lim3_formal <= maglimit_hdr + 1.5.
  - Uses 5% relative flux error floor in power-law rise fit so high-SNR near-peak
    points do not distort early t_fl estimation, and brackets t_fl physically
    around the rising onset.

Outputs:
  results/lightcurves/<sn_id>_ztf_epochs.csv
  results/lightcurves/<sn_id>_ztf_stacked.csv
  results/ztf_phase2_summary.csv
  results/ztf_candidates.csv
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
from scipy.ndimage import shift as nd_shift
from scipy.optimize import minimize

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
CUT_DIR = ROOT / "data" / "ztf_cutouts"
LC_DIR.mkdir(parents=True, exist_ok=True)
CUT_DIR.mkdir(parents=True, exist_ok=True)

IBE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
DATA_BASE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"

# Schlafly & Finkbeiner (2011) R_V = 3.1 extinction coefficients A_band / E(B-V)
EXT_COEFF = {"zg": 3.303, "zr": 2.285, "zi": 1.698}
# Band -> V offset for early blue SN Ia (g-r ~ 0.0, r-i ~ -0.15; Jester+05 / Tonry+12)
BAND_TO_V = {"zg": -0.01, "zr": -0.01, "zi": +0.15}


def query_ibe_window(ra, dec, t0_mjd, dt_pre=15.0, dt_post=15.0):
    cache_csv = CUT_DIR / f"ibe_{ra:.4f}_{dec:.4f}_{t0_mjd:.2f}.csv"
    if cache_csv.exists():
        return pd.read_csv(cache_csv)
    jd0 = t0_mjd + 2400000.5
    params = {
        "POS": f"{ra},{dec}",
        "SIZE": "0",
        "INTERSECT": "CENTER",
        "ct": "csv",
        "WHERE": f"obsjd>{jd0 - dt_pre:.5f} and obsjd<{jd0 + dt_post:.5f}",
    }
    for attempt in range(4):
        try:
            r = requests.get(IBE, params=params, timeout=120)
            if r.ok and not r.text.lstrip().startswith("<"):
                cache_csv.write_text(r.text)
                return pd.read_csv(io.StringIO(r.text))
        except Exception:
            pass
        time.sleep(3 * (attempt + 1))
    return pd.DataFrame()


def build_urls(row):
    ffd = str(int(row["filefracday"])).zfill(14)
    yr, md, fd = ffd[:4], ffd[4:8], ffd[8:]
    fld = str(int(row["field"])).zfill(6)
    fc = str(row["filtercode"]).strip()
    ccd = str(int(row["ccdid"])).zfill(2)
    imgt = str(row.get("imgtypecode", "o")).strip()
    qid = int(row["qid"])
    stem = f"{DATA_BASE}/{yr}/{md}/{fd}/ztf_{ffd}_{fld}_{fc}_c{ccd}_{imgt}_q{qid}"
    return stem + "_scimrefdiffimg.fits.fz", stem + "_diffimgpsf.fits", f"ztf_{ffd}_{fld}_{fc}_c{ccd}_q{qid}"


def download_pair(args):
    diff_url, psf_url, tag, ra, dec, out_dir = args
    diff_path = out_dir / f"{tag}_diff.fits"
    psf_path = out_dir / f"{tag}_psf.fits"
    ok_d = diff_path.exists() and diff_path.stat().st_size > 2880
    ok_p = psf_path.exists() and psf_path.stat().st_size > 2880
    if not ok_d:
        url = f"{diff_url}?center={ra},{dec}&size=120arcsec&gzip=false"
        for attempt in range(3):
            try:
                r = requests.get(url, timeout=60)
                if r.ok and r.content[:6] == b"SIMPLE":
                    diff_path.write_bytes(r.content)
                    ok_d = True
                    break
                if r.status_code == 404:
                    break
            except Exception:
                pass
            time.sleep(1.5 * (attempt + 1))
    if ok_d and not ok_p:
        for attempt in range(3):
            try:
                r = requests.get(psf_url, timeout=60)
                if r.ok and r.content[:6] == b"SIMPLE":
                    psf_path.write_bytes(r.content)
                    ok_p = True
                    break
                if r.status_code == 404:
                    break
            except Exception:
                pass
            time.sleep(1.5 * (attempt + 1))
    return tag, ok_d, ok_p


def forced_psf_at_xy(data, psf, x0, y0, r_in=15.0, r_out=35.0):
    ny, nx = data.shape
    ph, pw = psf.shape
    hy, hx = ph // 2, pw // 2
    ix, iy = int(np.round(x0)), int(np.round(y0))
    if ix - hx < 0 or ix + hx + 1 > nx or iy - hy < 0 or iy + hy + 1 > ny:
        return np.nan, np.nan, np.nan, np.nan, 0.0

    yy, xx = np.ogrid[:ny, :nx]
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    ann = data[(r2 >= r_in ** 2) & (r2 <= r_out ** 2)]
    ann = ann[np.isfinite(ann)]
    if len(ann) < 30:
        return np.nan, np.nan, np.nan, np.nan, 0.0
    bg = float(np.median(ann))
    mad = float(np.median(np.abs(ann - bg)))
    sig_pix = 1.4826 * mad
    keep = np.abs(ann - bg) < 5.0 * max(sig_pix, 1e-6)
    if np.sum(keep) >= 20:
        bg = float(np.median(ann[keep]))
        sig_pix = 1.4826 * float(np.median(np.abs(ann[keep] - bg)))
    if not np.isfinite(sig_pix) or sig_pix <= 0:
        return np.nan, np.nan, bg, sig_pix, 0.0

    stamp = data[iy - hy : iy + hy + 1, ix - hx : ix + hx + 1].astype(np.float64) - bg
    dx, dy = x0 - ix, y0 - iy
    p_shift = nd_shift(psf.astype(np.float64), shift=(dy, dx), order=3, mode="constant", cval=0.0)
    p_shift = np.maximum(p_shift, 0.0)
    psum = np.sum(p_shift)
    if psum <= 0:
        return np.nan, np.nan, bg, sig_pix, 0.0
    p_shift /= psum

    good = np.isfinite(stamp)
    good_weight = float(np.sum(p_shift[good]))
    if good_weight < 0.85:
        return np.nan, np.nan, bg, sig_pix, good_weight

    p_g = p_shift[good]
    s_g = stamp[good]
    denom = float(np.sum(p_g ** 2))
    flux_dn = float(np.sum(p_g * s_g) / denom)
    err_dn = float(sig_pix / np.sqrt(denom))
    return flux_dn, err_dn, bg, sig_pix, good_weight


def measure_cutout(diff_path, psf_path, ra, dec):
    with fits.open(diff_path) as hdul:
        hdu = next((h for h in hdul if h.data is not None), None)
        if hdu is None:
            return None
        data = hdu.data.astype(np.float64)
        hdr = hdu.header
        wcs = WCS(hdr)

    with fits.open(psf_path) as hp:
        psf = hp[0].data.astype(np.float64)
    psf = np.nan_to_num(psf, nan=0.0)
    psf = np.maximum(psf, 0.0)
    if np.sum(psf) <= 0:
        return None
    psf /= np.sum(psf)

    x0, y0 = wcs.world_to_pixel_values(ra, dec)
    x0, y0 = float(x0), float(y0)
    flux_dn, err_dn, bg, sig_pix, gw = forced_psf_at_xy(data, psf, x0, y0)
    if not np.isfinite(flux_dn) or not np.isfinite(err_dn):
        return None

    magzp = hdr.get("MAGZP", hdr.get("ZPDIFF", np.nan))
    if not np.isfinite(magzp):
        return None
    scale_ujy = 10.0 ** (-0.4 * (float(magzp) - 23.9))
    flux_ujy = flux_dn * scale_ujy
    err_ujy = err_dn * scale_ujy

    ctrl_z = []
    for rad in (18.0, 30.0):
        for k in range(6):
            ang = 2.0 * np.pi * k / 6.0 + (0.52 if rad > 20 else 0.0)
            cx, cy = x0 + rad * np.cos(ang), y0 + rad * np.sin(ang)
            cf, ce, _, _, cgw = forced_psf_at_xy(data, psf, cx, cy)
            if np.isfinite(cf) and np.isfinite(ce) and ce > 0 and cgw >= 0.85:
                ctrl_z.append(cf / ce)

    ctrl_mad = 1.4826 * float(np.median(np.abs(np.array(ctrl_z) - np.median(ctrl_z)))) if len(ctrl_z) >= 4 else np.nan
    obsjd = float(hdr.get("OBSJD", np.nan))
    mjd = obsjd - 2400000.5 if np.isfinite(obsjd) else np.nan
    infobits = int(hdr.get("INFOBITS", 0))
    seeing = float(hdr.get("SEEING", np.nan))
    return {
        "mjd_hdr": mjd,
        "magzp": float(magzp),
        "infobits": infobits,
        "seeing": seeing,
        "bg_dn": bg,
        "sig_pix_dn": sig_pix,
        "good_weight": gw,
        "flux_dn": flux_dn,
        "err_dn": err_dn,
        "flux_ujy": flux_ujy,
        "err_ujy_formal": err_ujy,
        "n_ctrl": len(ctrl_z),
        "ctrl_z_mad": ctrl_mad,
        "ctrl_z_list": ctrl_z,
    }


def fit_powerlaw_tfl(df, est_t_fl, disc_mjd):
    """Fit multi-band power-law rise F_b(t) = A_b * max(t - t_fl, 0)^alpha with 5% flux floor."""
    sub = df[df["good"]].sort_values("mjd").copy()
    if len(sub) < 5:
        return est_t_fl, np.nan, "catalog_fallback (few epochs)"

    sig5 = sub[sub["flux_ujy"] / sub["err_ujy_emp"] >= 5.0].sort_values("mjd")
    if len(sig5) < 3:
        return est_t_fl, np.nan, "catalog_fallback (<3 5sigma rise epochs)"

    # Find first persistent >=5-sigma detection (followed by another >=5-sigma within 5 days)
    first_det_mjd = float(sig5["mjd"].iloc[0])
    for i in range(len(sig5)):
        ti = float(sig5["mjd"].iloc[i])
        if np.any((sig5["mjd"].values > ti) & (sig5["mjd"].values <= ti + 6.0)):
            first_det_mjd = ti
            break

    # Keep epochs in [first_det - 10 d, first_det + 8 d], trimmed at per-band peak
    rise_parts = []
    for band, g in sub[(sub["mjd"] >= first_det_mjd - 10.0) & (sub["mjd"] <= first_det_mjd + 8.0)].groupby("filter"):
        g = g.sort_values("mjd")
        if len(g) == 0:
            continue
        pk_idx = g["flux_ujy"].idxmax()
        pk_mjd = float(g.loc[pk_idx, "mjd"])
        rise_parts.append(g[g["mjd"] <= pk_mjd])
    if not rise_parts:
        return est_t_fl, np.nan, "catalog_fallback (no rise)"
    rsub = pd.concat(rise_parts, ignore_index=True)
    bands = sorted(rsub["filter"].unique())
    if len(rsub) < 5:
        return est_t_fl, np.nan, "catalog_fallback (short rise)"

    t_arr = rsub["mjd"].values
    f_arr = rsub["flux_ujy"].values
    # Add 5% relative error floor so bright near-peak epochs do not swamp early rise & pre-explosion zeros
    e_arr = np.sqrt(rsub["err_ujy_emp"].values ** 2 + (0.05 * np.maximum(f_arr, 0.0)) ** 2)
    b_idx = np.array([bands.index(b) for b in rsub["filter"].values])

    t_lo = first_det_mjd - 10.0
    t_hi = first_det_mjd - 0.05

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
            resid = (f_arr[m] - amp * bb) / e_arr[m]
            chi2 += float(np.sum(resid ** 2))
        # Physical SN Ia fireball prior: alpha ~ 2.0 +/- 0.4
        chi2 += ((alpha - 2.0) / 0.4) ** 2
        return chi2

    best_val, best_p = 1e18, (first_det_mjd - 2.0, 2.0)
    for t_try in np.linspace(t_lo, t_hi, 40):
        for a_try in (1.6, 2.0, 2.4):
            val = loss((t_try, a_try))
            if val < best_val:
                best_val, best_p = val, (t_try, a_try)

    res = minimize(loss, best_p, method="Nelder-Mead", options={"maxiter": 500})
    t_fit, a_fit = float(res.x[0]), float(res.x[1])
    if t_lo <= t_fit <= t_hi and np.isfinite(t_fit):
        return t_fit, a_fit, f"powerlaw_fit(alpha={a_fit:.2f})"
    return est_t_fl, np.nan, "catalog_fallback (fit bounds)"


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
            seen_sets = set()
            for i in range(len(g)):
                t_c = g.loc[i, "mjd"]
                m = (g["mjd"] >= t_c - 0.5 * bw_d) & (g["mjd"] <= t_c + 0.5 * bw_d)
                idxs = tuple(g.index[m].tolist())
                if len(idxs) < 2 or idxs in seen_sets:
                    continue
                seen_sets.add(idxs)
                gg = g.loc[list(idxs)]
                w = 1.0 / (gg["err_ujy_emp"].values ** 2)
                f_st = float(np.sum(w * gg["flux_ujy"].values) / np.sum(w))
                e_st = float(1.0 / np.sqrt(np.sum(w)))
                snr = f_st / e_st if e_st > 0 else np.nan
                t_mean = float(np.average(gg["mjd"].values, weights=w))
                t_span_h = float((gg["mjd"].max() - gg["mjd"].min()) * 24.0)
                age_d = t_mean - t_fl
                m_ab = 23.9 - 2.5 * np.log10(f_st) if f_st > 0 else np.nan
                m_lim3 = 23.9 - 2.5 * np.log10(3.0 * e_st) if e_st > 0 else np.nan
                M_V = (m_ab - A_b + dV - dist_mod) if np.isfinite(m_ab) else np.nan
                M_V_lim3 = (m_lim3 - A_b + dV - dist_mod) if np.isfinite(m_lim3) else np.nan
                rows.append({
                    "filter": band,
                    "bin_hours": bh,
                    "n_exp": len(idxs),
                    "mjd_mean": t_mean,
                    "span_h": t_span_h,
                    "age_d": age_d,
                    "flux_ujy": f_st,
                    "err_ujy_emp": e_st,
                    "snr": snr,
                    "mag_ab": m_ab,
                    "mag_lim3": m_lim3,
                    "M_V": M_V,
                    "M_V_lim3": M_V_lim3,
                })
    return pd.DataFrame(rows)


def process_target(trow):
    iau = trow["iau_name"]
    sid = str(trow["sn_id"])
    ra, dec = float(trow["ra_deg"]), float(trow["dec_deg"])
    dist_mod = float(trow["dist_mod"])
    ebv_mw = float(trow["ebv_mw"]) if np.isfinite(trow["ebv_mw"]) else float(trow["av_mw"]) / 3.1
    est_t_fl = float(trow["est_t_fl_mjd"])
    disc_mjd = float(trow["disc_mjd"])

    ibe = query_ibe_window(ra, dec, est_t_fl, dt_pre=15.0, dt_post=15.0)
    if len(ibe) == 0:
        return None, []
    ibe = ibe.drop_duplicates(subset=["filefracday", "field", "ccdid", "qid", "filtercode"]).copy()

    tdir = CUT_DIR / sid
    tdir.mkdir(parents=True, exist_ok=True)
    jobs = []
    meta_by_tag = {}
    for _, r in ibe.iterrows():
        du, pu, tag = build_urls(r)
        jobs.append((du, pu, tag, ra, dec, tdir))
        meta_by_tag[tag] = r

    with ThreadPoolExecutor(max_workers=8) as ex:
        dl_res = list(ex.map(download_pair, jobs))

    ep_rows = []
    all_ctrl_z = {}
    for tag, okd, okp in dl_res:
        if not (okd and okp):
            continue
        r = meta_by_tag[tag]
        meas = measure_cutout(tdir / f"{tag}_diff.fits", tdir / f"{tag}_psf.fits", ra, dec)
        if meas is None:
            continue
        band = str(r["filtercode"]).strip()
        mjd = float(r["obsjd"]) - 2400000.5 if np.isfinite(r.get("obsjd", np.nan)) else meas["mjd_hdr"]
        maglim_hdr = float(r.get("maglimit", np.nan))
        mag_lim3_formal = 23.9 - 2.5 * np.log10(3.0 * meas["err_ujy_formal"]) if meas["err_ujy_formal"] > 0 else np.nan
        # Strict quality cut rejecting zeroed/corrupted cutouts
        ok_noise = (meas["sig_pix_dn"] > 1.0) and (
            (not np.isfinite(maglim_hdr)) or (mag_lim3_formal <= maglim_hdr + 1.5)
        )
        if ok_noise:
            all_ctrl_z.setdefault(band, []).extend(meas["ctrl_z_list"])
        ep_rows.append({
            "iau_name": iau,
            "sn_id": sid,
            "tag": tag,
            "mjd": mjd,
            "filter": band,
            "field": int(r["field"]),
            "ccdid": int(r["ccdid"]),
            "qid": int(r["qid"]),
            "maglimit_hdr": maglim_hdr,
            "magzp": meas["magzp"],
            "infobits": meas["infobits"],
            "seeing": meas["seeing"],
            "sig_pix_dn": meas["sig_pix_dn"],
            "good_weight": meas["good_weight"],
            "flux_dn": meas["flux_dn"],
            "err_dn": meas["err_dn"],
            "flux_ujy_raw": meas["flux_ujy"],
            "err_ujy_formal": meas["err_ujy_formal"],
            "n_ctrl": meas["n_ctrl"],
            "ctrl_z_mad": meas["ctrl_z_mad"],
            "ok_noise": ok_noise,
        })

    if not ep_rows:
        return None, []
    df = pd.DataFrame(ep_rows).sort_values("mjd").reset_index(drop=True)
    df["good"] = (
        (df["infobits"] == 0)
        & (df["good_weight"] >= 0.85)
        & df["ok_noise"]
        & np.isfinite(df["flux_ujy_raw"])
        & (df["err_ujy_formal"] > 0)
    )

    k_ctrl_map = {}
    for band, zlist in all_ctrl_z.items():
        if len(zlist) >= 10:
            arr = np.array(zlist)
            k_ctrl_map[band] = max(1.0, 1.4826 * float(np.median(np.abs(arr - np.median(arr)))))
        else:
            k_ctrl_map[band] = 1.0
    df["k_ctrl"] = df["filter"].map(lambda b: k_ctrl_map.get(b, 1.0))
    df["flux_ujy"] = df["flux_ujy_raw"]
    df["err_ujy_emp"] = df["err_ujy_formal"] * df["k_ctrl"]

    t_fl, alpha_fit, t_fl_method = fit_powerlaw_tfl(df, est_t_fl, disc_mjd)

    k_pre_map = {}
    base_off_map = {}
    for band, g in df[df["good"] & (df["mjd"] < t_fl - 2.0)].groupby("filter"):
        if len(g) >= 4:
            med = float(np.median(g["flux_ujy_raw"]))
            z_pre = (g["flux_ujy_raw"].values - med) / g["err_ujy_formal"].values
            k_pre = max(1.0, 1.4826 * float(np.median(np.abs(z_pre - np.median(z_pre)))))
            k_pre_map[band] = k_pre
            base_off_map[band] = med if len(g) >= 5 else 0.0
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

    df.to_csv(LC_DIR / f"{sid}_ztf_epochs.csv", index=False)

    st = rolling_stack(df, t_fl, dist_mod, ebv_mw)
    st.to_csv(LC_DIR / f"{sid}_ztf_stacked.csv", index=False)

    cands = []
    good_ep = df[df["good"] & (df["age_d"] >= -0.5) & (df["age_d"] < 2.0) & (df["snr"] >= 3.0) & (df["M_V"] > -13.0)]
    for _, r in good_ep.iterrows():
        cands.append({
            "archive": "ZTF", "iau_name": iau, "sn_id": sid, "mode": "single",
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
                "archive": "ZTF", "iau_name": iau, "sn_id": sid, "mode": f"stack_{int(r['bin_hours'])}h",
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

    n_cand_3sig = sum(1 for c in cands if c["age_d"] >= -0.5 and c["snr"] >= 3.0)
    n_cand_5sig = sum(1 for c in cands if c["age_d"] >= -0.5 and c["snr"] >= 5.0)
    k_med = float(df["k_emp"].median())
    n_rej = int((~df["ok_noise"]).sum())
    print(f"  {iau:11s} t_fl={t_fl:.2f} ({t_fl_method:24s}) good={int(df['good'].sum()):3d} rej={n_rej:2d} pre={len(pre_ep):2d} early={len(early_ep):2d} k={k_med:.2f} Mlim3={deepest_M_V_lim3:6.2f} cands={n_cand_3sig}/{n_cand_5sig}", flush=True)

    summary = {
        "archive": "ZTF",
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
        "n_flagged_3sig_Mgt13": n_cand_3sig,
        "n_flagged_5sig_Mgt13": n_cand_5sig,
        "notes": f"IRSA IBE diffimg+psf forced photometry (rejected {n_rej} corrupted noise frames)",
    }
    return summary, cands


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Run ZTF forced PSF difference photometry and rolling stacking.")
    ap.add_argument("--targets", default=str(RES / "priority_ztf_decam.csv"))
    ap.add_argument("--out-summary", default=str(RES / "ztf_phase2_summary.csv"))
    ap.add_argument("--out-candidates", default=str(RES / "ztf_candidates.csv"))
    args = ap.parse_args()

    pri = pd.read_csv(args.targets)
    ztf_targets = pri[pri["archive"] == "ZTF"].copy()
    summaries, all_cands = [], []
    print(f"Running ZTF forced PSF photometry on {len(ztf_targets)} targets from {args.targets}...", flush=True)
    for _, trow in ztf_targets.iterrows():
        s, c = process_target(trow)
        if s is not None:
            summaries.append(s)
        all_cands.extend(c)

    sdf = pd.DataFrame(summaries)
    cdf = pd.DataFrame(all_cands)
    sdf.to_csv(args.out_summary, index=False)
    cdf.to_csv(args.out_candidates, index=False)
    if len(cdf):
        print("\n=== ZTF CANDIDATE DETECTIONS (age in [-0.5, 2.0) d, SNR >= 3, M_V > -13) ===")
        print(cdf.sort_values(["iau_name", "snr"], ascending=[True, False]).to_string(index=False))
    else:
        print("\nNo ZTF candidate detections at age < 2 d and M_V > -13.")


if __name__ == "__main__":
    main()
