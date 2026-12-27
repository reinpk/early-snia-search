#!/usr/bin/env python3
"""Phase 2: TESS FFI difference-image forced photometry for nearby SNe Ia.

Pipeline per target and sector:
  1. Load the 41x41 TESScut FFI cutout (data/cutouts/).
  2. Mask QUALITY != 0 cadences, cadences with NaN pixels, and scattered-light
     cadences (robust sigma clip on the cutout background level).
  3. Reference image = median of quiet cadences in [t_ref - 30 d, t_ref - 4 d]
     (t_ref = discovery - 5 d initially; iterated once with the fitted t_fl).
  4. Difference image = image - reference.
  5. Column (strap) correction: per-column median of background pixels.
     2D smooth background: median filter of the column-corrected difference.
  6. Forced photometry at the WCS position of the SN with a Gaussian PRF
     weight (sigma 0.85 px), normalized so that the PRF-weighted flux of a
     point source equals its total flux. The flux scale is checked against
     TIC stars (Tmag) in the same cutout.
  7. Bin into non-overlapping 2 h, 6 h, 12 h, 24 h bins (median).
  8. Empirical baseline offset and scatter per bin width from baseline bins.
  9. Power-law rise fit f = A (t - t_fl)^alpha, alpha in [1.5, 2.5].

Time: cutout TIME is BTJD (BJD_TDB - 2457000). We convert to MJD (UTC) with
astropy (location at solar-system barycenter is not needed at the minute level;
we apply the TDB->UTC scale conversion only). MJD = BTJD + 56999.5 is the
usual approximation; we use the astropy conversion.

Outputs: results/lightcurves/<SN>_S<sector>_*.csv, results/photometry_summary.csv,
plots/*.png
"""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.ndimage import median_filter
from scipy.optimize import curve_fit

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
CUT = ROOT / "data" / "cutouts"
RES = ROOT / "results"
LC = RES / "lightcurves"
PLOTS = ROOT / "plots"
for p in (LC, PLOTS):
    p.mkdir(parents=True, exist_ok=True)

ZP_T = 20.44
PRF_SIGMA = 0.85  # px, approximate TESS PRF core width
AP_RADIUS = 2.5   # px, used for the PRF normalisation
BIN_HOURS = [2, 6, 12, 24]
VT_COLOR = 0.0    # early SN Ia V - T (assumed 0.0 +/- 0.2)
AT_OVER_AV = 0.62

TARGETS = {
    "SN 2023bee": [61],
    "SN 2026ayz": [99],
    "SN 2025yii": [97],
    "SN 2026gvk": [100, 101],
    "SN 2026amms": [111],
    "SN 2026afco": [109],
    "SN 2025siq": [94],
    "SN 2025wmj": [95],
    "SN 2021dov": [34],
    "SN 2022abwi": [59],
    "SN 2023hym": [65],
    "SN 2023bsr": [61, 62],
}


def mad_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def load_cutout(name, sector):
    tag = name.replace(" ", "")
    files = sorted((CUT / tag).glob(f"tess-s{sector:04d}-*_astrocut.fits"))
    if not files:
        return None
    with fits.open(files[0]) as f:
        d = f[1].data
        w = WCS(f[2].header)
        hdr = f[1].header
        out = {
            "file": str(files[0]),
            "time_btjd": np.array(d["TIME"], float),
            "flux": np.array(d["FLUX"], float),
            "flux_err": np.array(d["FLUX_ERR"], float),
            "quality": np.array(d["QUALITY"], int),
            "camera": hdr.get("CAMERA"),
            "ccd": hdr.get("CCD"),
            "wcs": w,
        }
    t = Time(out["time_btjd"] + 2457000.0, format="jd", scale="tdb")
    out["mjd"] = t.utc.mjd
    return out


def pixel_grid(shape):
    ny, nx = shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    return xx.astype(float), yy.astype(float)


def prf_weights(shape, x0, y0, sigma=PRF_SIGMA, radius=AP_RADIUS):
    """Gaussian PRF weights normalised so a point source returns total flux."""
    xx, yy = pixel_grid(shape)
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    g = np.exp(-0.5 * r2 / sigma ** 2)
    # normalisation: sum over pixels of g^2 / sum g, so that for image = F*g/sum(g) the estimator gives F
    ap = r2 <= radius ** 2
    norm = np.sum(g[ap] ** 2) / np.sum(g[ap])
    w = np.where(ap, g / norm, 0.0)
    return w


def measure(img, w):
    return float(np.nansum(img * w))


def robust_background_series(flux, target_xy):
    ny, nx = flux.shape[1:]
    xx, yy = pixel_grid((ny, nx))
    r = np.hypot(xx - target_xy[0], yy - target_xy[1])
    bgmask = r > 8
    # exclude very bright pixels using median image
    med = np.nanmedian(flux, axis=0)
    thr = np.nanmedian(med[bgmask]) + 5 * mad_sigma(med[bgmask])
    bgmask &= med < thr
    return np.nanmedian(flux[:, bgmask], axis=1), bgmask


def flag_scattered(bg, good, nsig=5.0):
    b = bg[good]
    med = np.median(b)
    sig = mad_sigma(b)
    # scattered light raises background; also flag strong negative excursions
    bad = np.abs(bg - med) > nsig * max(sig, 1e-3)
    # also flag cadences whose background is > 20% above median if sigma is tiny
    return bad


def build_reference(flux, mjd, good, t_ref, sector_start):
    lo, hi = t_ref - 30.0, t_ref - 4.0
    sel = good & (mjd >= lo) & (mjd <= hi)
    note = f"[{lo:.3f}, {hi:.3f}]"
    if sel.sum() < 200:
        # earliest quiet portion of the sector: first 3 days of good cadences
        g = good & (mjd <= sector_start + 3.0) & (mjd <= hi)
        if g.sum() >= 50:
            sel = g
            note = f"earliest quiet portion [{mjd[sel].min():.3f}, {mjd[sel].max():.3f}] (baseline window had {int((good & (mjd >= lo) & (mjd <= hi)).sum())} cadences)"
        else:
            # last resort: good cadences before hi
            g = good & (mjd <= hi)
            sel = g
            note = f"all good cadences before t_ref-4 [{mjd[sel].min() if sel.any() else np.nan:.3f}, {mjd[sel].max() if sel.any() else np.nan:.3f}]"
    if sel.sum() == 0:
        return None, sel, "no baseline cadences"
    ref = np.nanmedian(flux[sel], axis=0)
    return ref, sel, note + f"; n={int(sel.sum())}; actual [{mjd[sel].min():.3f}, {mjd[sel].max():.3f}]"


def correct_background(diff, ref, target_xy):
    """Remove column strap pattern and smooth 2D background from difference images.

    diff: (n, ny, nx)
    """
    n, ny, nx = diff.shape
    xx, yy = pixel_grid((ny, nx))
    r = np.hypot(xx - target_xy[0], yy - target_xy[1])
    bg = r > 5.0
    # exclude bright sources (stars) from background using reference
    ref_bg_med = np.nanmedian(ref[bg])
    ref_sig = mad_sigma(ref[bg])
    stars = ref > ref_bg_med + 4 * ref_sig
    stars = median_filter(stars.astype(float), size=3) > 0  # grow a little
    bg &= ~stars
    out = diff.copy()
    # column correction
    for c in range(nx):
        m = bg[:, c]
        if m.sum() >= 5:
            col = np.nanmedian(out[:, m, c], axis=1)
            out[:, :, c] -= col[:, None]
    # 2D smooth background: fill non-background pixels with local background then median filter
    smooth = np.empty_like(out)
    for i in range(n):
        img = out[i].copy()
        fill = img.copy()
        fill[~bg] = np.nan
        # replace masked pixels with median of background
        med_all = np.nanmedian(fill)
        fill[~np.isfinite(fill)] = med_all
        sm = median_filter(fill, size=9, mode="nearest")
        smooth[i] = sm
    out -= smooth
    return out, bg


def tic_stars(ra, dec, w, shape):
    from astroquery.mast import Catalogs
    cache = ROOT / "data" / "tic_cache"
    cache.mkdir(exist_ok=True)
    p = cache / f"tic_{ra:.5f}_{dec:.5f}.csv"
    if p.exists():
        t = pd.read_csv(p)
    else:
        tab = Catalogs.query_region(SkyCoord(ra * u.deg, dec * u.deg), radius=8 * u.arcmin, catalog="TIC")
        t = tab.to_pandas()
        t.to_csv(p, index=False)
    t = t[np.isfinite(pd.to_numeric(t["Tmag"], errors="coerce"))]
    t["Tmag"] = pd.to_numeric(t["Tmag"])
    x, y = w.all_world2pix(t["ra"].values, t["dec"].values, 0)
    t["x"] = x
    t["y"] = y
    ny, nx = shape
    inside = (x > 4) & (x < nx - 5) & (y > 4) & (y < ny - 5)
    return t[inside].copy()


def calibrate_stars(ref, stars, target_xy):
    """Compare PRF-weighted flux of TIC stars in the reference image to Tmag."""
    rows = []
    ny, nx = ref.shape
    xx, yy = pixel_grid((ny, nx))
    bgmask = np.hypot(xx - target_xy[0], yy - target_xy[1]) > 0  # all
    bkg = np.nanmedian(ref)
    for s in stars.itertuples():
        if not (9.0 <= s.Tmag <= 13.5):
            continue
        # isolation: no other TIC star within 3 px brighter than Tmag+2
        others = stars[(stars.ID != s.ID)]
        d = np.hypot(others.x - s.x, others.y - s.y)
        if np.any((d < 3.0) & (others.Tmag.values < s.Tmag + 2.5)):
            continue
        if np.hypot(s.x - target_xy[0], s.y - target_xy[1]) < 4:
            continue
        wgt = prf_weights(ref.shape, s.x, s.y)
        # local background annulus
        r = np.hypot(xx - s.x, yy - s.y)
        ann = (r > 4) & (r < 6.5)
        local = np.nanmedian(ref[ann]) if ann.sum() > 5 else bkg
        f = measure(ref - local, wgt)
        if f <= 0:
            continue
        m_inst = -2.5 * np.log10(f) + ZP_T
        rows.append({"tic": s.ID, "Tmag": s.Tmag, "x": s.x, "y": s.y, "flux": f,
                     "m_inst": m_inst, "delta": m_inst - s.Tmag})
    df = pd.DataFrame(rows)
    if len(df) == 0:
        return df, np.nan, np.nan
    # robust median offset
    delta = df["delta"].values
    med = np.median(delta)
    sig = mad_sigma(delta)
    keep = np.abs(delta - med) < 3 * max(sig, 0.05)
    return df[keep], float(np.median(delta[keep])), float(mad_sigma(delta[keep]))


def bin_light_curve(mjd, flux, good, hours):
    width = hours / 24.0
    t = mjd[good]
    f = flux[good]
    if len(t) == 0:
        return pd.DataFrame(columns=["mjd", "flux", "n", "scatter"])
    edges = np.arange(np.floor(t.min() / width) * width, t.max() + width, width)
    idx = np.digitize(t, edges) - 1
    rows = []
    for b in np.unique(idx):
        m = idx == b
        if m.sum() < max(2, int(0.25 * width / 0.002315)):
            continue
        rows.append({"mjd": float(np.mean(t[m])), "flux": float(np.median(f[m])),
                     "n": int(m.sum()), "scatter": float(mad_sigma(f[m]))})
    return pd.DataFrame(rows)


def baseline_stats(binned, t_ref):
    lo, hi = t_ref - 30.0, t_ref - 4.0
    b = binned[(binned.mjd >= lo) & (binned.mjd <= hi)]
    if len(b) < 4:
        # use earliest bins before hi
        b = binned[binned.mjd <= hi].head(max(4, len(binned) // 4))
    if len(b) < 3:
        return {"offset": 0.0, "sigma_mad": np.nan, "sigma_rms": np.nan, "n": len(b),
                "start": np.nan, "end": np.nan}
    v = b.flux.values
    off = float(np.median(v))
    sig = mad_sigma(v)
    clip = v[np.abs(v - off) < 4 * sig] if sig > 0 else v
    rms = float(np.std(clip, ddof=1)) if len(clip) > 2 else np.nan
    return {"offset": off, "sigma_mad": float(sig), "sigma_rms": rms, "n": int(len(b)),
            "start": float(b.mjd.min()), "end": float(b.mjd.max())}


def powerlaw(t, A, tfl, alpha):
    return np.where(t > tfl, A * np.clip(t - tfl, 0, None) ** alpha, 0.0)


def fit_rise(binned, t_guess, t_peak_limit):
    """Fit power-law rise on binned fluxes between t_guess-3 and t_peak_limit."""
    m = (binned.mjd >= t_guess - 3) & (binned.mjd <= t_peak_limit)
    t = binned.mjd.values[m]
    f = binned.flux.values[m]
    if len(t) < 6:
        return None
    # initial amplitude from late rise
    late = f[t > t_guess + 3]
    A0 = np.nanmedian(late) / 3 ** 2 if len(late) else np.nanmax(f) / 10
    if not np.isfinite(A0) or A0 <= 0:
        A0 = 1.0
    try:
        p, cov = curve_fit(powerlaw, t, f, p0=[A0, t_guess, 2.0],
                           bounds=([0, t_guess - 6, 1.5], [np.inf, t_guess + 6, 2.5]),
                           maxfev=20000)
    except Exception:
        return None
    err = np.sqrt(np.diag(cov))
    model = powerlaw(t, *p)
    resid = f - model
    return {"A": float(p[0]), "t_fl": float(p[1]), "alpha": float(p[2]),
            "A_err": float(err[0]), "t_fl_err": float(err[1]), "alpha_err": float(err[2]),
            "n_points": int(len(t)), "fit_start": float(t.min()), "fit_end": float(t.max()),
            "resid_sigma": float(mad_sigma(resid))}


def flux_to_mag(f):
    f = np.asarray(f, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, -2.5 * np.log10(f) + ZP_T, np.nan)


def mag_limits(dist_mod, av):
    """Apparent TESS magnitude corresponding to M_V = -13, assuming V - T = 0."""
    # M_V = m_V - dist_mod - A_V; m_V = m_T + (V-T); so m_T(M_V=-13) = -13 + dist_mod + A_V - (V-T)
    return -13.0 + dist_mod + av - VT_COLOR


def process_sector(name, sector, cat_row, t_ref, verbose=True):
    cut = load_cutout(name, sector)
    if cut is None:
        return None
    ra, dec = float(cat_row.ra_deg), float(cat_row.dec_deg)
    w = cut["wcs"]
    x0, y0 = w.all_world2pix([[ra, dec]], 0)[0]
    flux = cut["flux"]
    mjd = cut["mjd"]
    q = cut["quality"]
    finite = np.all(np.isfinite(flux), axis=(1, 2))
    good = (q == 0) & finite
    bg, bgmask = robust_background_series(flux, (x0, y0))
    scat = flag_scattered(bg, good)
    good = good & ~scat
    sector_start = float(np.nanmin(mjd))
    ref, refsel, refnote = build_reference(flux, mjd, good, t_ref, sector_start)
    if ref is None:
        return {"name": name, "sector": sector, "error": refnote}
    diff = flux - ref[None, :, :]
    corr, bgpix = correct_background(diff, ref, (x0, y0))
    wgt = prf_weights(flux.shape[1:], x0, y0)
    f_raw = np.array([measure(diff[i], wgt) for i in range(len(diff))])
    f_cor = np.array([measure(corr[i], wgt) for i in range(len(corr))])

    # star calibration on reference
    try:
        stars = tic_stars(ra, dec, w, flux.shape[1:])
        st, delta, delta_sig = calibrate_stars(ref, stars, (x0, y0))
    except Exception as e:  # noqa: BLE001
        st, delta, delta_sig = pd.DataFrame(), np.nan, np.nan
        print("TIC calibration failed", name, sector, e)

    result = {
        "name": name, "sector": sector, "camera": cut["camera"], "ccd": cut["ccd"],
        "x0": float(x0), "y0": float(y0), "mjd": mjd, "good": good, "quality": q,
        "scattered": scat, "bg": bg, "f_raw": f_raw, "f_cor": f_cor,
        "ref": ref, "refsel": refsel, "refnote": refnote, "corr": corr, "diff": diff,
        "star_table": st, "star_delta": delta, "star_delta_sig": delta_sig,
        "n_cadences": int(len(mjd)), "n_good": int(good.sum()),
        "n_quality_bad": int((q != 0).sum()), "n_scattered": int((scat & (q == 0)).sum()),
        "sector_start": sector_start, "sector_end": float(np.nanmax(mjd)),
    }
    if verbose:
        print(f"{name} S{sector}: cadences {len(mjd)}, good {good.sum()}, quality-bad {(q!=0).sum()}, "
              f"scattered {(scat & (q==0)).sum()}, ref {refnote}, star ZP offset {delta:.3f} +/- {delta_sig:.3f} (n={len(st)})",
              flush=True)
    return result


if __name__ == "__main__":
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv").set_index("iau_name")
    r = process_sector("SN 2023bee", 61, cat.loc["SN 2023bee"], 59976.75 - 5.0)
