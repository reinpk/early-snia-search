#!/usr/bin/env python3
"""Phase 2: TESS FFI difference-image forced photometry for nearby SNe Ia.

Steps per target and sector
---------------------------
1. Load the 41x41 TESScut FFI cutout from data/cutouts/.
2. Mask QUALITY != 0, non-finite cadences, and scattered-light spikes.
   Spike threshold = background floor (20th percentile of QUALITY==0
   background) + max(6 * quiet-noise, 10% of the floor, 8 e-/s).
3. Align every cadence to the reference frame. The shift is the median
   centroid offset of bright TIC stars (Tmag < 12.5) relative to their
   centroids in a preliminary reference. This removes the dipole
   residuals from slow pointing drift, which otherwise bias the baseline.
4. Reference = median of aligned quiet cadences in [t_ref - 30 d, t_ref - 4 d].
   If that window has < 200 good cadences, use the earliest quiet part of
   the sector before t_ref - 4 d. t_ref starts at discovery - 5 d and is
   iterated once to the fitted t_fl when a rise is detected.
5. Difference = aligned image - reference.
6. Column strap correction (median per column of background pixels,
   excluding the target and bright stars), then a 9x9 median-filter 2D
   background subtraction.
7. Forced photometry at the WCS position with a Gaussian PRF (sigma 0.85 px).
   The PRF flux scale is corrected with isolated TIC stars in the same
   cutout: flux_cal = flux * 10**(0.4 * median(m_inst - Tmag)).
8. Non-overlapping 2 h, 6 h, 12 h, 24 h bins (median).
9. Empirical baseline offset (median) and scatter (1.4826*MAD and clipped
   RMS) per bin width. sigma_emp = max(MAD sigma, clipped RMS).
10. Power-law rise fit f = A (t - t_fl)**alpha, alpha in [1.5, 2.5].
11. Magnitudes: m_T = -2.5 log10(flux) + 20.44.
    A_T = 0.62 * A_V. M_T = m_T - dist_mod - A_T.
    M_V = M_T + (V - T), with V - T = 0.0 +/- 0.2 for hot early SNe Ia.

Time: cutout TIME is BTJD. Converted to MJD UTC with astropy.
"""
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.ndimage import median_filter, shift as nd_shift
from scipy.optimize import curve_fit

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
CUT = ROOT / "data" / "cutouts"
RES = ROOT / "results"
LC = RES / "lightcurves"
PLOTS = ROOT / "plots"
for p in (LC, PLOTS):
    p.mkdir(parents=True, exist_ok=True)

ZP_T = 20.44
PRF_SIGMA = 0.85
AP_RADIUS = 2.5
BIN_HOURS = [2, 6, 12, 24]
VT_COLOR = 0.0
VT_COLOR_ERR = 0.2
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
            "flux": np.array(d["FLUX"], float),
            "quality": np.array(d["QUALITY"], int),
            "camera": int(hdr.get("CAMERA")),
            "ccd": int(hdr.get("CCD")),
            "wcs": w,
            "time_btjd": np.array(d["TIME"], float),
        }
    t = Time(out["time_btjd"] + 2457000.0, format="jd", scale="tdb")
    out["mjd"] = t.utc.mjd
    return out


def pixel_grid(shape):
    ny, nx = shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    return xx.astype(float), yy.astype(float)


def prf_weights(shape, x0, y0, sigma=PRF_SIGMA, radius=AP_RADIUS):
    xx, yy = pixel_grid(shape)
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    g = np.exp(-r2 / (2 * sigma ** 2))
    ap = r2 <= radius ** 2
    norm = np.sum(g[ap] ** 2) / np.sum(g[ap])
    return np.where(ap, g / norm, 0.0)


def measure(img, w):
    return float(np.nansum(img * w))


def robust_background_series(flux, target_xy):
    ny, nx = flux.shape[1:]
    xx, yy = pixel_grid((ny, nx))
    r = np.hypot(xx - target_xy[0], yy - target_xy[1])
    bgmask = r > 8
    med = np.nanmedian(flux, axis=0)
    thr = np.nanmedian(med[bgmask]) + 5 * mad_sigma(med[bgmask])
    bgmask &= med < thr
    return np.nanmedian(flux[:, bgmask], axis=1), bgmask


def flag_scattered(bg, good):
    b = bg[good]
    floor = np.nanpercentile(b, 20)
    quiet = b[b <= np.nanpercentile(b, 40)]
    noise = mad_sigma(quiet)
    thr = floor + max(6.0 * noise, 0.10 * abs(floor), 8.0)
    return bg > thr, float(floor), float(thr)


def centroid(img, x, y, R=3.0):
    xx, yy = pixel_grid(img.shape)
    rr = np.hypot(xx - x, yy - y)
    ann = (rr > 5.0) & (rr < 7.5)
    bg = np.nanmedian(img[ann]) if ann.sum() > 4 else np.nanmedian(img)
    w = np.clip(img - bg, 0, None) * (rr <= R)
    if w.sum() <= 0:
        return np.nan, np.nan
    return float((w * xx).sum() / w.sum()), float((w * yy).sum() / w.sum())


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
    t = t[np.isfinite(pd.to_numeric(t["Tmag"], errors="coerce"))].copy()
    t["Tmag"] = pd.to_numeric(t["Tmag"])
    x, y = w.all_world2pix(t["ra"].values, t["dec"].values, 0)
    t["x"] = x
    t["y"] = y
    ny, nx = shape
    inside = (x > 5) & (x < nx - 6) & (y > 5) & (y < ny - 6)
    return t[inside].copy()


def alignment_shifts(flux, stars, prelim_ref, target_xy):
    use = stars[(stars.Tmag < 12.5) & (stars.Tmag > 7.5)].copy()
    if len(use):
        d = np.hypot(use.x - target_xy[0], use.y - target_xy[1])
        use = use[d > 4.0]
    # keep up to 6 brightest
    use = use.sort_values("Tmag").head(6)
    n = len(flux)
    dx = np.zeros(n)
    dy = np.zeros(n)
    if len(use) == 0:
        return dx, dy, 0
    refs = []
    for s in use.itertuples():
        refs.append((s.x, s.y, centroid(prelim_ref, s.x, s.y)))
    for i in range(n):
        dsx, dsy = [], []
        for x, y, (rx, ry) in refs:
            a, b = centroid(flux[i], x, y)
            if np.isfinite(a) and np.isfinite(rx):
                dsx.append(a - rx)
                dsy.append(b - ry)
        if dsx:
            dx[i] = np.median(dsx)
            dy[i] = np.median(dsy)
    # reject absurd shifts
    bad = (np.abs(dx) > 1.5) | (np.abs(dy) > 1.5) | ~np.isfinite(dx) | ~np.isfinite(dy)
    dx[bad] = 0.0
    dy[bad] = 0.0
    return dx, dy, int(len(use))


def build_reference(flux, mjd, good, t_ref, sector_start, disc_mjd=None):
    lo, hi = t_ref - 30.0, t_ref - 4.0
    sel = good & (mjd >= lo) & (mjd <= hi)
    note = f"window [{lo:.3f}, {hi:.3f}]"
    if sel.sum() < 200:
        g = good & (mjd <= sector_start + 3.0) & (mjd <= hi)
        if g.sum() >= 50:
            sel = g
            note = "earliest quiet portion before t_ref-4"
        else:
            g = good & (mjd <= hi)
            if g.sum() >= 20:
                sel = g
                note = "all good cadences before t_ref-4"
            else:
                # Sector starts after the requested baseline window, or that
                # window is lost to scattered light. Use the earliest quiet
                # cadences that are still before discovery - 2 d, so the
                # reference stays pre-explosion when the sector starts early.
                limit = (disc_mjd - 2.0) if disc_mjd is not None else (sector_start + 2.0)
                g = good & (mjd <= min(sector_start + 3.0, limit))
                if g.sum() < 20:
                    g = good & (mjd <= limit)
                if g.sum() < 20:
                    # No quiet pre-discovery baseline. Use the earliest quiet
                    # cadences in the sector and flag possible SN contamination.
                    g = good & (mjd <= sector_start + 4.0)
                    if g.sum() < 20:
                        idx = np.where(good)[0]
                        if len(idx):
                            t0 = mjd[idx[0]]
                            g = good & (mjd <= t0 + 3.0)
                    sel = g
                    note = "fallback earliest quiet cadences in sector; no quiet pre-discovery baseline, reference may contain SN light"
                else:
                    sel = g
                    note = "fallback earliest quiet cadences before discovery-2d (requested baseline window empty or outside sector)"
    if sel.sum() == 0:
        return None, sel, "no baseline cadences"
    ref = np.nanmedian(flux[sel], axis=0)
    return ref, sel, note + f"; n={int(sel.sum())}; actual [{mjd[sel].min():.3f}, {mjd[sel].max():.3f}]"


def correct_background(diff, ref, target_xy):
    n, ny, nx = diff.shape
    xx, yy = pixel_grid((ny, nx))
    r = np.hypot(xx - target_xy[0], yy - target_xy[1])
    bg = r > 5.0
    ref_bg_med = np.nanmedian(ref[bg])
    ref_sig = mad_sigma(ref[bg])
    stars = ref > ref_bg_med + 4 * ref_sig
    stars = median_filter(stars.astype(float), size=3) > 0
    bg &= ~stars
    out = diff.copy()
    for c in range(nx):
        m = bg[:, c]
        if m.sum() >= 5:
            col = np.nanmedian(out[:, m, c], axis=1)
            out[:, :, c] -= col[:, None]
    for i in range(n):
        img = out[i]
        fill = img.copy()
        fill[~bg] = np.nan
        med_all = np.nanmedian(fill)
        fill[~np.isfinite(fill)] = med_all
        out[i] = img - median_filter(fill, size=9, mode="nearest")
    return out, bg


def calibrate_stars(ref, stars, target_xy):
    rows = []
    xx, yy = pixel_grid(ref.shape)
    bkg = np.nanmedian(ref)
    for s in stars.itertuples():
        if not (9.0 <= s.Tmag <= 13.5):
            continue
        others = stars[stars.ID != s.ID]
        d = np.hypot(others.x - s.x, others.y - s.y)
        if np.any((d < 3.0) & (others.Tmag.values < s.Tmag + 2.5)):
            continue
        if np.hypot(s.x - target_xy[0], s.y - target_xy[1]) < 4:
            continue
        wgt = prf_weights(ref.shape, s.x, s.y)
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
    delta = df["delta"].values
    med = np.median(delta)
    sig = mad_sigma(delta)
    keep = np.abs(delta - med) < 3 * max(sig, 0.05)
    return df[keep], float(np.median(delta[keep])), float(mad_sigma(delta[keep]))


def bin_light_curve(mjd, flux, good, hours, cadence_days):
    width = hours / 24.0
    t = mjd[good]
    f = flux[good]
    if len(t) == 0:
        return pd.DataFrame(columns=["mjd", "flux", "n", "scatter"])
    edges = np.arange(np.floor(t.min() / width) * width, t.max() + width, width)
    idx = np.digitize(t, edges) - 1
    expected = width / cadence_days
    rows = []
    for b in np.unique(idx):
        m = idx == b
        if m.sum() < max(2, int(0.25 * expected)):
            continue
        rows.append({"mjd": float(np.mean(t[m])), "flux": float(np.median(f[m])),
                     "n": int(m.sum()), "scatter": float(mad_sigma(f[m]))})
    return pd.DataFrame(rows)


def baseline_stats(binned, t_ref):
    lo, hi = t_ref - 30.0, t_ref - 4.0
    b = binned[(binned.mjd >= lo) & (binned.mjd <= hi)]
    note = "window"
    if len(b) < 4:
        b = binned[binned.mjd <= hi]
        note = "bins before t_ref-4"
        if len(b) < 4:
            b = binned.head(max(4, len(binned) // 5))
            note = "earliest bins"
    if len(b) < 3:
        return {"offset": 0.0, "sigma_mad": np.nan, "sigma_rms": np.nan, "sigma_emp": np.nan,
                "n": len(b), "start": np.nan, "end": np.nan, "note": note}
    v = b.flux.values
    off = float(np.median(v))
    sig = mad_sigma(v)
    clip = v[np.abs(v - off) < 4 * sig] if sig > 0 else v
    rms = float(np.std(clip, ddof=1)) if len(clip) > 2 else np.nan
    emp = np.nanmax([sig, rms])
    return {"offset": off, "sigma_mad": float(sig), "sigma_rms": rms, "sigma_emp": float(emp),
            "n": int(len(b)), "start": float(b.mjd.min()), "end": float(b.mjd.max()), "note": note}


def powerlaw(t, A, tfl, alpha):
    return np.where(t > tfl, A * np.clip(t - tfl, 0, None) ** alpha, 0.0)



def rising_portion_end(binned, offset, disc_mjd, sector_end):
    """End the rise fit at the peak of the binned light curve."""
    b = binned[(binned.mjd >= disc_mjd - 8) & (binned.mjd <= sector_end)]
    if len(b) < 4:
        return min(sector_end, disc_mjd + 8)
    f = b.flux.values - offset
    t = b.mjd.values
    k = int(np.nanargmax(f))
    return float(min(t[k], disc_mjd + 12.0, sector_end))


def fit_rise(binned, offset, sigma, t_guess, t_end):
    m = (binned.mjd >= t_guess - 4) & (binned.mjd <= t_end)
    t = binned.mjd.values[m]
    f = binned.flux.values[m] - offset
    if len(t) < 6:
        return None
    late = f[t > t_guess + 3]
    A0 = np.nanmedian(late) / 3 ** 2 if len(late) else np.nanmax(f) / 10
    if not np.isfinite(A0) or A0 <= 0:
        A0 = max(np.nanmax(f) / 10, 1.0)
    sig = np.full(len(t), sigma if np.isfinite(sigma) and sigma > 0 else 1.0)
    try:
        p, cov = curve_fit(powerlaw, t, f, p0=[A0, t_guess, 2.0], sigma=sig, absolute_sigma=False,
                           bounds=([0, t_guess - 8, 1.5], [np.inf, t_guess + 6, 2.5]),
                           maxfev=30000)
    except Exception:
        return None
    err = np.sqrt(np.diag(cov))
    model = powerlaw(t, *p)
    return {"A": float(p[0]), "t_fl": float(p[1]), "alpha": float(p[2]),
            "A_err": float(err[0]), "t_fl_err": float(err[1]), "alpha_err": float(err[2]),
            "n_points": int(len(t)), "fit_start": float(t.min()), "fit_end": float(t.max()),
            "resid_sigma": float(mad_sigma(f - model))}


def flux_to_mag(f):
    f = np.asarray(f, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(f > 0, -2.5 * np.log10(f) + ZP_T, np.nan)


def mag_to_flux(m):
    return 10 ** (-0.4 * (m - ZP_T))


def abs_mags(flux, dist_mod, av):
    """Return m_T, M_T, M_V for calibrated flux in e-/s."""
    m_t = flux_to_mag(flux)
    a_t = AT_OVER_AV * av
    M_T = m_t - dist_mod - a_t
    M_V = M_T + VT_COLOR
    return m_t, M_T, M_V


def flux_at_MV(MV, dist_mod, av):
    # M_V = m_T + (V-T) - dist_mod - A_T
    a_t = AT_OVER_AV * av
    m_t = MV - VT_COLOR + dist_mod + a_t
    return mag_to_flux(m_t)


def centroid_offset(img, x0, y0, radius=3.5):
    xx, yy = pixel_grid(img.shape)
    rr = np.hypot(xx - x0, yy - y0)
    ann = (rr > 5.0) & (rr < 7.5)
    bg = np.nanmedian(img[ann]) if ann.sum() > 4 else 0.0
    w = np.clip(img - bg, 0, None) * (rr <= radius)
    if not np.isfinite(w.sum()) or w.sum() <= 0:
        return np.nan, np.nan, np.nan
    cx = float((w * xx).sum() / w.sum())
    cy = float((w * yy).sum() / w.sum())
    return float(np.hypot(cx - x0, cy - y0)), cx, cy


def stack_image(corr, mjd, good, a, b):
    m = good & (mjd >= a) & (mjd <= b)
    if m.sum() == 0:
        return None, 0
    return np.nanmedian(corr[m], axis=0), int(m.sum())


def process_sector(name, sector, cat_row, t_ref):
    cut = load_cutout(name, sector)
    if cut is None:
        return None
    ra, dec = float(cat_row.ra_deg), float(cat_row.dec_deg)
    w = cut["wcs"]
    x0, y0 = w.all_world2pix([[ra, dec]], 0)[0]
    flux = cut["flux"]
    mjd = cut["mjd"]
    q = cut["quality"]
    finite = np.all(np.isfinite(flux), axis=(1, 2)) & np.isfinite(mjd)
    good0 = (q == 0) & finite
    bg, _ = robust_background_series(flux, (x0, y0))
    scat, floor, thr = flag_scattered(bg, good0)
    good = good0 & ~scat
    sector_start = float(np.nanmin(mjd[finite]))

    # preliminary reference for star centroids
    prelim, refsel0, _ = build_reference(flux, mjd, good, t_ref, sector_start, float(cat_row.disc_mjd))
    if prelim is None:
        return {"name": name, "sector": sector, "error": "no baseline cadences"}
    try:
        stars = tic_stars(ra, dec, w, flux.shape[1:])
    except Exception as e:  # noqa: BLE001
        print("TIC query failed", name, sector, e)
        stars = pd.DataFrame(columns=["ID", "Tmag", "x", "y", "ra", "dec"])
    dx, dy, n_align = alignment_shifts(flux, stars, prelim, (x0, y0))
    aligned = np.empty_like(flux)
    for i in range(len(mjd)):
        if not finite[i]:
            aligned[i] = flux[i]
            continue
        aligned[i] = nd_shift(flux[i], (-dy[i], -dx[i]), order=3, mode="nearest")

    ref, refsel, refnote = build_reference(aligned, mjd, good, t_ref, sector_start, float(cat_row.disc_mjd))
    diff = aligned - ref[None, :, :]
    corr, bgpix = correct_background(diff, ref, (x0, y0))
    wgt = prf_weights(flux.shape[1:], x0, y0)
    f_raw = np.array([measure(diff[i], wgt) for i in range(len(diff))])
    f_cor = np.array([measure(corr[i], wgt) for i in range(len(corr))])

    st, delta, delta_sig = calibrate_stars(ref, stars, (x0, y0)) if len(stars) else (pd.DataFrame(), np.nan, np.nan)
    if np.isfinite(delta) and len(st) >= 2:
        scale = 10 ** (0.4 * delta)
        scale_note = f"star ZP delta {delta:.3f} mag (n={len(st)}); flux scale {scale:.3f}"
    else:
        scale = 1.0
        scale_note = "no reliable star calibration; flux scale 1.0"
    f_cal = f_cor * scale

    cadence = float(np.nanmedian(np.diff(mjd[finite])))
    return {
        "name": name, "sector": sector, "camera": cut["camera"], "ccd": cut["ccd"],
        "x0": float(x0), "y0": float(y0), "mjd": mjd, "good": good, "quality": q,
        "scattered": scat, "bg": bg, "bg_floor": floor, "bg_thr": thr,
        "f_raw": f_raw, "f_cor": f_cor, "f_cal": f_cal,
        "ref": ref, "refsel": refsel, "refnote": refnote, "corr": corr, "diff": diff,
        "star_table": st, "star_delta": delta, "star_delta_sig": delta_sig,
        "scale": scale, "scale_note": scale_note, "n_align_stars": n_align,
        "dx": dx, "dy": dy,
        "n_cadences": int(len(mjd)), "n_good": int(good.sum()),
        "n_quality_bad": int((q != 0).sum()), "n_scattered": int((scat & good0).sum()),
        "sector_start": sector_start, "sector_end": float(np.nanmax(mjd[finite])),
        "cadence_days": cadence,
    }


def rise_detected(binned6, stats6, disc_mjd, sector_end):
    """Rise if flux after discovery-8 d exceeds baseline by >= 5 sigma in >= 3 bins.

    A sector can end before discovery and still contain the rise, so the
    search starts 8 d before discovery rather than at discovery.
    """
    off, sig = stats6["offset"], stats6["sigma_emp"]
    late = binned6[(binned6.mjd >= disc_mjd - 8.0) & (binned6.mjd <= disc_mjd + 12.0)]
    if len(late) == 0 or not np.isfinite(sig) or sig <= 0:
        return False, "no bins in rise search window"
    snr = (late.flux.values - off) / sig
    n_hi = int(np.sum(snr >= 5))
    return n_hi >= 3, f"{n_hi} bins >= 5 sigma in [disc-8, disc+12] (max snr {np.nanmax(snr):.1f}); sector_end-disc={sector_end-disc_mjd:.1f} d"


def analyze_sector(name, sector, cat_row, t_ref, verbose=True):
    r = process_sector(name, sector, cat_row, t_ref)
    if r is None or "error" in r:
        return r
    bins = {}
    stats = {}
    for h in BIN_HOURS:
        b = bin_light_curve(r["mjd"], r["f_cal"], r["good"], h, r["cadence_days"])
        bins[h] = b
        stats[h] = baseline_stats(b, t_ref)
    r["bins"] = bins
    r["stats"] = stats
    r["t_ref"] = t_ref
    det, why = rise_detected(bins[6], stats[6], float(cat_row.disc_mjd), r["sector_end"])
    r["rise_detected"] = det
    r["rise_note"] = why
    if verbose:
        s6 = stats[6]
        print(f"{name} S{sector}: good {r['n_good']}/{r['n_cadences']} scat {r['n_scattered']} "
              f"align stars {r['n_align_stars']} ref {r['refnote']} | {r['scale_note']} | "
              f"6h baseline off {s6['offset']:.2f} sig {s6['sigma_emp']:.2f} n={s6['n']} | rise={det} ({why})",
              flush=True)
    return r


def run_target(name, sectors, cat_row):
    disc = float(cat_row.disc_mjd)
    t_ref = disc - 5.0
    results = []
    for s in sectors:
        r = analyze_sector(name, s, cat_row, t_ref)
        results.append(r)
    # iterate baseline with fitted t_fl on the sector that shows the rise
    for i, r in enumerate(results):
        if r is None or "error" in r or not r["rise_detected"]:
            continue
        b6 = r["bins"][6]
        st6 = r["stats"][6]
        fit = fit_rise(b6, st6["offset"], st6["sigma_emp"], disc - 5.0, rising_portion_end(b6, st6["offset"], disc, r["sector_end"]))
        r["fit_initial"] = fit
        if fit is None:
            continue
        t_new = fit["t_fl"]
        # only rebuild if baseline window changes meaningfully
        if abs(t_new - t_ref) > 0.3:
            r2 = analyze_sector(name, r["sector"], cat_row, t_new, verbose=True)
            if r2 is not None and "error" not in r2:
                r2["fit_initial"] = fit
                r2["t_ref_initial"] = t_ref
                results[i] = r2
    for r in results:
        if r is None or "error" in r:
            continue
        if r["rise_detected"]:
            b = r["bins"][2] if len(r["bins"][2]) > 10 else r["bins"][6]
            sb = r["stats"][2] if b is r["bins"][2] else r["stats"][6]
            t_guess = r["t_ref"]
            r["fit"] = fit_rise(b, sb["offset"], sb["sigma_emp"], t_guess, rising_portion_end(b, sb["offset"], disc, r["sector_end"]))
        else:
            r["fit"] = None
    return results


def early_window(r, disc):
    if r.get("fit") is not None:
        tfl = r["fit"]["t_fl"]
        src = "fitted"
    else:
        tfl = disc - 5.0
        src = "estimated discovery-5d"
    return tfl, src


def vet_early(r, cat_row):
    disc = float(cat_row.disc_mjd)
    dist_mod = float(cat_row.dist_mod)
    av = float(cat_row.av_mw)
    tfl, src = early_window(r, disc)
    f13 = flux_at_MV(-13.0, dist_mod, av)
    out = {"t_fl_used": tfl, "t_fl_source": src, "flux_MV_minus13": f13}
    # coverage
    mjd = r["mjd"]
    good = r["good"]
    in_early = (mjd > tfl) & (mjd < tfl + 2.0)
    out["n_early_cadences"] = int(in_early.sum())
    out["n_early_good"] = int((in_early & good).sum())
    out["early_coverage_frac"] = float((in_early & good).sum() / in_early.sum()) if in_early.sum() else 0.0

    for h in BIN_HOURS:
        b = r["bins"][h]
        st = r["stats"][h]
        off, sig = st["offset"], st["sigma_emp"]
        eb = b[(b.mjd > tfl) & (b.mjd < tfl + 2.0)].copy()
        if len(eb):
            eb["snr"] = (eb.flux - off) / sig
            _, _, MV = abs_mags(eb.flux.values - off, dist_mod, av)
            eb["M_V"] = MV
        n3 = int((eb.snr >= 3).sum()) if len(eb) else 0
        n5 = int((eb.snr >= 5).sum()) if len(eb) else 0
        # monotonic rising run of >=2 consecutive bins each >=3 sigma
        rising = False
        if len(eb) >= 2:
            snr = eb.snr.values
            fl = eb.flux.values
            for k in range(len(eb) - 1):
                if snr[k] >= 3 and snr[k + 1] >= 3 and fl[k + 1] > fl[k]:
                    rising = True
        lim3 = off + 3 * sig
        lim5 = off + 5 * sig
        _, _, MV3 = abs_mags(np.array([3 * sig]), dist_mod, av)
        _, _, MV5 = abs_mags(np.array([5 * sig]), dist_mod, av)
        out[f"n_early_bins_{h}h"] = int(len(eb))
        out[f"n_early_3sig_{h}h"] = n3
        out[f"n_early_5sig_{h}h"] = n5
        out[f"rising_3sig_{h}h"] = rising
        out[f"sigma_emp_{h}h"] = sig
        out[f"offset_{h}h"] = off
        out[f"limit3_flux_{h}h"] = 3 * sig
        out[f"limit5_flux_{h}h"] = 5 * sig
        out[f"limit3_MV_{h}h"] = float(MV3[0])
        out[f"limit5_MV_{h}h"] = float(MV5[0])
        out[f"max_early_snr_{h}h"] = float(np.nanmax(eb.snr)) if len(eb) else np.nan
        if len(eb):
            k = int(np.nanargmax(eb.snr.values))
            out[f"max_early_flux_{h}h"] = float(eb.flux.values[k] - off)
            out[f"max_early_mjd_{h}h"] = float(eb.mjd.values[k])
            out[f"max_early_MV_{h}h"] = float(eb.M_V.values[k]) if np.isfinite(eb.M_V.values[k]) else np.nan
        else:
            out[f"max_early_flux_{h}h"] = np.nan
            out[f"max_early_mjd_{h}h"] = np.nan
            out[f"max_early_MV_{h}h"] = np.nan
    # stamps
    base_img, nbase = stack_image(r["corr"], mjd, good, r["refsel_start"] if "refsel_start" in r else np.nanmin(mjd), np.nanmax(mjd))
    # baseline stack from reference cadences
    base_img = np.nanmedian(r["corr"][r["refsel"]], axis=0)
    early_img, nearly = stack_image(r["corr"], mjd, good, tfl, tfl + 2.0)
    # late rise: disc to disc+8 or sector end
    late_img, nlate = stack_image(r["corr"], mjd, good, disc, min(disc + 8.0, r["sector_end"]))
    if late_img is None:
        late_img, nlate = stack_image(r["corr"], mjd, good, r["sector_end"] - 2.0, r["sector_end"])
    out["centroid_base"] = centroid_offset(base_img, r["x0"], r["y0"])[0]
    out["centroid_early"] = centroid_offset(early_img, r["x0"], r["y0"])[0] if early_img is not None else np.nan
    out["centroid_late"] = centroid_offset(late_img, r["x0"], r["y0"])[0] if late_img is not None else np.nan
    out["n_stamp_early"] = nearly
    out["n_stamp_late"] = nlate
    r["stamps"] = {"base": base_img, "early": early_img, "late": late_img}
    r["vet"] = out
    return out


def save_lightcurves(r):
    tag = r["name"].replace(" ", "")
    df = pd.DataFrame({
        "mjd": r["mjd"], "flux_diff_prf": r["f_raw"], "flux_corrected_prf": r["f_cor"],
        "flux_calibrated": r["f_cal"], "good": r["good"].astype(int),
        "quality": r["quality"], "scattered": r["scattered"].astype(int),
        "background": r["bg"], "dx": r["dx"], "dy": r["dy"],
    })
    df.to_csv(LC / f"{tag}_S{r['sector']:04d}_cadence.csv", index=False)
    for h in BIN_HOURS:
        b = r["bins"][h].copy()
        st = r["stats"][h]
        b["flux_minus_offset"] = b["flux"] - st["offset"]
        b["snr_emp"] = (b["flux"] - st["offset"]) / st["sigma_emp"]
        b.to_csv(LC / f"{tag}_S{r['sector']:04d}_bin{h}h.csv", index=False)


def plot_target(r, cat_row):
    name = r["name"]
    tag = name.replace(" ", "")
    disc = float(cat_row.disc_mjd)
    dist_mod = float(cat_row.dist_mod)
    av = float(cat_row.av_mw)
    tfl, src = early_window(r, disc)
    f13 = flux_at_MV(-13.0, dist_mod, av)
    fig, axs = plt.subplots(5, 1, figsize=(12, 14), sharex=True)
    g = r["good"]
    axs[0].plot(r["mjd"][g], r["f_cal"][g], ".", ms=1.5, color="0.3")
    axs[0].set_ylabel("cadence e-/s")
    for ax, h in zip(axs[1:], BIN_HOURS):
        b = r["bins"][h]
        st = r["stats"][h]
        ax.errorbar(b.mjd, b.flux - st["offset"], yerr=None, fmt="o", ms=3, color="C0")
        sig = st["sigma_emp"]
        ax.axhspan(-3 * sig, 3 * sig, color="C0", alpha=0.12)
        ax.axhline(3 * sig, color="C0", ls=":", lw=1)
        ax.axhline(-3 * sig, color="C0", ls=":", lw=1)
        ax.axhline(5 * sig, color="C3", ls=":", lw=1)
        ax.axhline(-5 * sig, color="C3", ls=":", lw=1)
        ax.set_ylabel(f"{h} h e-/s")
        # zoom y to data but keep limits visible
        vals = (b.flux - st["offset"]).values
        if len(vals):
            lo = np.nanpercentile(vals, 1)
            hi = np.nanpercentile(vals, 99.5)
            pad = 0.15 * (hi - lo + 1)
            ax.set_ylim(min(lo - pad, -6 * sig), hi + pad)
    fit = r.get("fit")
    for ax in axs:
        ax.axhline(f13, color="green", ls="--", lw=1, label="M_V = -13")
        ax.axvline(tfl, color="k", ls="--", lw=0.8)
        ax.axvline(tfl + 2.0, color="k", ls=":", lw=0.8)
        ax.axvline(disc, color="orange", ls="--", lw=0.8)
        ax.axhline(0, color="0.5", lw=0.6)
    if fit is not None:
        tt = np.linspace(fit["fit_start"], fit["fit_end"], 300)
        ff = powerlaw(tt, fit["A"], fit["t_fl"], fit["alpha"])
        for ax in axs[1:]:
            ax.plot(tt, ff, color="crimson", lw=1.2)
    axs[0].set_title(
        f"{name}  S{r['sector']} cam{r['camera']} ccd{r['ccd']}   "
        f"t_fl ({src}) = {tfl:.2f}   dashed green: M_V=-13 flux {f13:.1f} e-/s\n"
        f"orange: discovery   black dashed: t_fl   black dotted: t_fl+2 d"
    )
    axs[-1].set_xlabel("MJD")
    # restrict x to baseline through end, but show full sector
    fig.tight_layout()
    p1 = PLOTS / f"{tag}_S{r['sector']:04d}_lightcurve.png"
    fig.savefig(p1, dpi=110)
    plt.close(fig)

    # stamps
    stamps = r["stamps"]
    vet = r["vet"]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    labels = [
        ("base", "pre-explosion baseline", vet["centroid_base"]),
        ("early", f"early <2 d  n={vet['n_stamp_early']}", vet["centroid_early"]),
        ("late", f"peak / late rise  n={vet['n_stamp_late']}", vet["centroid_late"]),
    ]
    for ax, (k, lab, coff) in zip(axs, labels):
        img = stamps[k]
        if img is None:
            ax.set_title(lab + " (no data)")
            continue
        v = np.nanpercentile(np.abs(img), 99)
        v = max(v, 1.0)
        ax.imshow(img, origin="lower", cmap="coolwarm", vmin=-v, vmax=v)
        ax.plot(r["x0"], r["y0"], "+", color="k", ms=14, mew=1.5)
        ax.set_title(f"{lab}\ncentroid offset {coff:.2f} px" if np.isfinite(coff) else lab)
    fig.suptitle(f"{name} S{r['sector']} difference-image stamps")
    fig.tight_layout()
    p2 = PLOTS / f"{tag}_S{r['sector']:04d}_stamps.png"
    fig.savefig(p2, dpi=110)
    plt.close(fig)
    return str(p1), str(p2)


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv").set_index("iau_name")
    rows = []
    for name, sectors in TARGETS.items():
        results = run_target(name, sectors, cat.loc[name])
        for r in results:
            if r is None:
                rows.append({"name": name, "sector": None, "error": "cutout missing"})
                continue
            if "error" in r:
                rows.append({"name": name, "sector": r["sector"], "error": r["error"]})
                continue
            vet = vet_early(r, cat.loc[name])
            save_lightcurves(r)
            p1, p2 = plot_target(r, cat.loc[name])
            fit = r.get("fit")
            row = {
                "name": name, "sector": r["sector"], "camera": r["camera"], "ccd": r["ccd"],
                "sn_type": cat.loc[name].sn_type,
                "dist_mpc": cat.loc[name].dist_mpc, "dist_mod": cat.loc[name].dist_mod,
                "av_mw": cat.loc[name].av_mw, "disc_mjd": cat.loc[name].disc_mjd,
                "sector_start": r["sector_start"], "sector_end": r["sector_end"],
                "n_cadences": r["n_cadences"], "n_good": r["n_good"],
                "n_quality_bad": r["n_quality_bad"], "n_scattered": r["n_scattered"],
                "n_align_stars": r["n_align_stars"],
                "ref_note": r["refnote"], "t_ref": r["t_ref"],
                "star_delta": r["star_delta"], "star_delta_sig": r["star_delta_sig"],
                "n_star_cal": len(r["star_table"]), "flux_scale": r["scale"],
                "rise_detected": r["rise_detected"], "rise_note": r["rise_note"],
                "fit_t_fl": fit["t_fl"] if fit else np.nan,
                "fit_t_fl_err": fit["t_fl_err"] if fit else np.nan,
                "fit_alpha": fit["alpha"] if fit else np.nan,
                "fit_alpha_err": fit["alpha_err"] if fit else np.nan,
                "fit_A": fit["A"] if fit else np.nan,
                "fit_range": f"{fit['fit_start']:.2f}-{fit['fit_end']:.2f}" if fit else "",
                "plot_lc": p1, "plot_stamps": p2,
            }
            for h in BIN_HOURS:
                st = r["stats"][h]
                row[f"base_offset_{h}h"] = st["offset"]
                row[f"base_sigma_mad_{h}h"] = st["sigma_mad"]
                row[f"base_sigma_rms_{h}h"] = st["sigma_rms"]
                row[f"base_sigma_emp_{h}h"] = st["sigma_emp"]
                row[f"base_n_{h}h"] = st["n"]
                row[f"base_range_{h}h"] = f"{st['start']:.3f}-{st['end']:.3f}"
            row.update(vet)
            rows.append(row)
            print("saved", name, r["sector"], flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(RES / "photometry_summary.csv", index=False)
    print("wrote", RES / "photometry_summary.csv")


if __name__ == "__main__":
    main()
