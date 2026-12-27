#!/usr/bin/env python3
"""Tighten the SN 2023hym (Sector 65, Type Iax) early-time TESS measurement.

Addresses:
- small-N 24 h baseline via sliding/overlapping bins, cadence autocorrelation,
  Allan deviation, and block bootstrap;
- t_fl uncertainty from a residual bootstrap of the power-law rise, with alpha
  free in [1.5, 2.5] and with alpha fixed;
- (V-T) color term 0.0 +/- 0.25 mag;
- host distance: catalog redshift modulus vs NED-D Tully-Fisher moduli, plus
  a peculiar-velocity term;
- difference-image stamps and smaller / PSF-weighted apertures.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_photometry as rp

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(20231226)

NAME = "SN 2023hym"
SECTOR = 65
T_FL_PIPE = 60071.37456353954
DIST_MOD_Z = 33.1893
A_V = 0.3339
A_T = 0.62 * A_V
ZP = 20.44
VT = 0.0
VT_SIG = 0.25

# NED-D, query ESO 271-G 022, retrieved 2026-12-26.
NEDD_MODULI = np.array([
    32.57, 32.64, 32.68, 32.74, 32.75, 32.84, 32.93,
    33.00, 33.03, 33.08, 33.12, 33.14, 32.75,
])
NEDD_MEDIAN = 32.84
NEDD_MEAN = 32.87
NEDD_STD = 0.19
Z_HOST = 0.010064
C_KMS = 299792.458
V_PEC = 300.0  # km/s, adopted peculiar-velocity scale


def mad_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return np.nan
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def flux_to_mv(flux, dist_mod, vt=VT):
    flux = np.asarray(flux, float)
    out = np.full(np.shape(flux), np.nan, dtype=float)
    pos = np.isfinite(flux) & (flux > 0)
    m_t = -2.5 * np.log10(flux[pos]) + ZP
    out[pos] = m_t - dist_mod - A_T + vt
    return out if out.shape else float(out)


def sliding_bins(mjd, flux, width_days, step_days):
    t0 = float(np.min(mjd))
    t1 = float(np.max(mjd))
    centers = []
    vals = []
    ns = []
    start = t0
    while start + width_days <= t1 + 1e-9:
        m = (mjd >= start) & (mjd < start + width_days)
        if m.sum() >= 4:
            centers.append(float(np.mean(mjd[m])))
            vals.append(float(np.median(flux[m])))
            ns.append(int(m.sum()))
        start += step_days
    return np.array(centers), np.array(vals), np.array(ns)


def autocorr(x, max_lag):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    x = x - np.mean(x)
    var = np.dot(x, x)
    out = []
    for lag in range(max_lag + 1):
        if lag == 0:
            out.append(1.0)
        else:
            out.append(float(np.dot(x[:-lag], x[lag:]) / var) if var > 0 else np.nan)
    return np.array(out)


def allan_deviation(mjd, flux, taus_days):
    """Overlapping Allan deviation of the cadence series, using median bins."""
    order = np.argsort(mjd)
    t = mjd[order]
    f = flux[order]
    rows = []
    for tau in taus_days:
        # non-overlapping adjacent bins of length tau, then Allan = sqrt(0.5 * mean(diff^2))
        edges = np.arange(t.min(), t.max() + tau, tau)
        idx = np.digitize(t, edges) - 1
        meds = []
        for b in np.unique(idx):
            m = idx == b
            if m.sum() >= max(3, int(0.3 * tau / np.median(np.diff(t)))):
                meds.append(np.median(f[m]))
        meds = np.asarray(meds, float)
        if len(meds) < 3:
            rows.append({"tau_days": float(tau), "allan": np.nan, "n_bins": int(len(meds))})
            continue
        d = np.diff(meds)
        allan = float(np.sqrt(0.5 * np.mean(d ** 2)))
        rows.append({"tau_days": float(tau), "allan": allan, "n_bins": int(len(meds)),
                     "bin_scatter_mad": mad_sigma(meds)})
    return rows


def block_bootstrap_sigma(mjd, flux, width_days, block_days, n_boot, baseline_mask, step_days=None):
    """Block-bootstrap cadence baseline, rebin with non-overlapping bins, return sigma samples."""
    t = mjd[baseline_mask]
    f = flux[baseline_mask]
    order = np.argsort(t)
    t = t[order]
    f = f[order]
    n = len(t)
    cad = float(np.median(np.diff(t)))
    block_n = max(2, int(round(block_days / cad)))
    n_blocks = int(np.ceil(n / block_n))
    sigs = []
    offs = []
    for _ in range(n_boot):
        starts = RNG.integers(0, max(1, n - block_n + 1), size=n_blocks)
        pieces_t = []
        pieces_f = []
        for s in starts:
            pieces_t.append(t[s:s + block_n])
            pieces_f.append(f[s:s + block_n])
        fb = np.concatenate(pieces_f)[:n]
        tb = np.concatenate(pieces_t)[:n]
        # keep original times so binning grid stays the same; shuffle fluxes in blocks
        # Use the bootstrap flux sequence on the original time grid.
        fb = fb[:n]
        if len(fb) < n:
            continue
        width = width_days
        edges = np.arange(np.floor(t.min() / width) * width, t.max() + width, width)
        idx = np.digitize(t, edges) - 1
        meds = []
        for b in np.unique(idx):
            m = idx == b
            if m.sum() >= 4:
                meds.append(np.median(fb[m]))
        meds = np.asarray(meds)
        if len(meds) >= 3:
            sigs.append(mad_sigma(meds))
            offs.append(float(np.median(meds)))
    return np.asarray(sigs), np.asarray(offs)


def powerlaw(t, A, tfl, alpha):
    return np.where(t > tfl, A * np.clip(t - tfl, 0, None) ** alpha, 0.0)


def fit_powerlaw(t, f, sigma, t_guess, alpha_fixed=None):
    sig = np.full(len(t), sigma if np.isfinite(sigma) and sigma > 0 else 1.0)
    if alpha_fixed is None:
        p, cov = curve_fit(
            powerlaw, t, f, p0=[1.0, t_guess, 2.0], sigma=sig, absolute_sigma=False,
            bounds=([0, t_guess - 8, 1.5], [np.inf, t_guess + 6, 2.5]), maxfev=30000,
        )
        return p, cov
    def model(tt, A, tfl):
        return powerlaw(tt, A, tfl, alpha_fixed)
    p, cov = curve_fit(
        model, t, f, p0=[1.0, t_guess], sigma=sig, absolute_sigma=False,
        bounds=([0, t_guess - 8], [np.inf, t_guess + 6]), maxfev=30000,
    )
    return np.array([p[0], p[1], alpha_fixed]), cov


def aperture_sum(img, x0, y0, radius):
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    m = (xx - x0) ** 2 + (yy - y0) ** 2 <= radius ** 2
    return float(np.nansum(img[m]))


def annulus_median(img, x0, y0, r_in, r_out):
    yy, xx = np.mgrid[0:img.shape[0], 0:img.shape[1]]
    r = np.hypot(xx - x0, yy - y0)
    m = (r >= r_in) & (r <= r_out)
    return float(np.nanmedian(img[m]))


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv").set_index("iau_name")
    row = cat.loc[NAME]
    proc = rp.process_sector(NAME, SECTOR, row, T_FL_PIPE)
    mjd = np.asarray(proc["mjd"], float)
    flux = np.asarray(proc["f_cal"], float)
    good = np.asarray(proc["good"], bool)
    print("ref", proc["refnote"], "scale", proc["scale"], "good", int(good.sum()))

    # Baseline cadences used by the pipeline: earliest quiet cadences before discovery-2d.
    base = good & (mjd >= 60068.246) & (mjd <= 60071.237)
    print("baseline cadences", int(base.sum()), float(mjd[base].min()), float(mjd[base].max()))

    tg = mjd[good]
    fg = flux[good]

    # Autocorrelation of baseline cadences.
    ac = autocorr(flux[base], 200)
    cad = float(np.median(np.diff(mjd[base])))
    # correlation time: first lag where ac drops below 1/e, and integral time
    below = np.where(ac < np.exp(-1))[0]
    lag_e = int(below[0]) if len(below) else None
    # integral timescale tau_int = 0.5 + sum_{k=1} rho_k until first negative
    s = 0.5
    for k in range(1, len(ac)):
        if not np.isfinite(ac[k]) or ac[k] <= 0:
            break
        s += ac[k]
    tau_int_cad = float(s)
    print("cadence_days", cad, "lag_1/e", lag_e, "tau_int_cadences", tau_int_cad)
    print("acf lags 1,2,5,10,20,50,100", [round(float(ac[k]), 3) for k in (1, 2, 5, 10, 20, 50, 100)])

    taus = np.array([2, 6, 12, 24]) / 24.0
    allan = allan_deviation(mjd[base], flux[base], taus)
    print("allan", allan)

    # Sliding bins, step 1 hour.
    step = 1.0 / 24.0
    sliding = {}
    for h in (2, 6, 12, 24):
        c, v, n = sliding_bins(tg, fg, h / 24.0, step)
        sliding[h] = (c, v, n)

    # Non-overlapping pipeline bins for comparison.
    pipe_bins = {}
    pipe_stats = {}
    for h in (2, 6, 12, 24):
        b = rp.bin_light_curve(mjd, flux, good, h, proc["cadence_days"])
        pipe_bins[h] = b
        pipe_stats[h] = rp.baseline_stats(b, T_FL_PIPE)

    block_days = max(cad * (lag_e or 10), 0.25)  # at least 6 h blocks if correlation is long
    # Use correlation length, but keep blocks shorter than the baseline span / 4.
    base_span = float(mjd[base].max() - mjd[base].min())
    block_days = min(max(block_days, 0.15), base_span / 4.0)
    print("block_days", block_days, "base_span", base_span)

    boot = {}
    n_boot = 800
    for h in (2, 6, 12, 24):
        sigs, offs = block_bootstrap_sigma(mjd, flux, h / 24.0, block_days, n_boot, base)
        boot[h] = {
            "n": int(len(sigs)),
            "sigma_median": float(np.median(sigs)),
            "sigma_p16": float(np.percentile(sigs, 16)),
            "sigma_p84": float(np.percentile(sigs, 84)),
            "offset_median": float(np.median(offs)),
            "offset_p16": float(np.percentile(offs, 16)),
            "offset_p84": float(np.percentile(offs, 84)),
        }
        print("boot", h, boot[h])

    # Sliding baseline scatter: bins whose centers are inside the baseline.
    sliding_stats = {}
    for h in (2, 6, 12, 24):
        c, v, n = sliding[h]
        m = (c >= mjd[base].min()) & (c <= mjd[base].max())
        # overlapping bins are correlated; report scatter but do not treat N as independent
        sliding_stats[h] = {
            "n_sliding": int(m.sum()),
            "offset": float(np.median(v[m])) if m.sum() else np.nan,
            "sigma_mad": mad_sigma(v[m]) if m.sum() else np.nan,
            "sigma_rms": float(np.std(v[m], ddof=1)) if m.sum() > 2 else np.nan,
        }
        print("sliding", h, sliding_stats[h])

    # Adopted sigma: max of pipeline empirical sigma and block-bootstrap median sigma.
    # For 24 h, pipeline n=4 is too small, so prefer bootstrap / sliding.
    adopted = {}
    for h in (2, 6, 12, 24):
        ps = pipe_stats[h]
        candidates = [ps["sigma_emp"], boot[h]["sigma_median"], sliding_stats[h]["sigma_mad"]]
        candidates = [c for c in candidates if np.isfinite(c)]
        adopted[h] = {
            "offset": float(ps["offset"]),
            "sigma_pipeline": float(ps["sigma_emp"]),
            "sigma_bootstrap": boot[h]["sigma_median"],
            "sigma_sliding": sliding_stats[h]["sigma_mad"],
            "sigma_adopted": float(max(candidates)),
            "base_n_pipeline": int(ps["n"]),
        }
        print("adopted", h, adopted[h])

    # Rise fit bootstrap on 2 h bins.
    b2 = pipe_bins[2]
    off2 = pipe_stats[2]["offset"]
    fit_end = 60075.85
    mfit = (b2.mjd >= T_FL_PIPE - 4) & (b2.mjd <= fit_end)
    tfit = b2.mjd.values[mfit]
    ffit = b2.flux.values[mfit] - off2
    sig2 = adopted[2]["sigma_adopted"]
    p, cov = fit_powerlaw(tfit, ffit, sig2, T_FL_PIPE)
    model = powerlaw(tfit, *p)
    resid = ffit - model
    print("fit", p, "resid mad", mad_sigma(resid))

    boot_tfl = []
    boot_alpha = []
    boot_A = []
    for _ in range(1000):
        # residual bootstrap, resample residuals
        rr = RNG.choice(resid, size=len(resid), replace=True)
        try:
            pb, _ = fit_powerlaw(tfit, model + rr, sig2, T_FL_PIPE)
        except Exception:
            continue
        boot_tfl.append(pb[1])
        boot_alpha.append(pb[2])
        boot_A.append(pb[0])
    boot_tfl = np.asarray(boot_tfl)
    boot_alpha = np.asarray(boot_alpha)
    print("t_fl bootstrap", np.median(boot_tfl), np.percentile(boot_tfl, 16), np.percentile(boot_tfl, 84), "n", len(boot_tfl))

    fixed = {}
    for alpha in (1.5, 2.0, 2.5):
        pf, _ = fit_powerlaw(tfit, ffit, sig2, T_FL_PIPE, alpha_fixed=alpha)
        fixed[str(alpha)] = {"A": float(pf[0]), "t_fl": float(pf[1]), "alpha": alpha}
        print("fixed alpha", alpha, fixed[str(alpha)])

    t_fl = float(p[1])
    t_fl_lo = float(np.percentile(boot_tfl, 16))
    t_fl_hi = float(np.percentile(boot_tfl, 84))

    # Distance uncertainty.
    cz = Z_HOST * C_KMS
    pec_mu = float((5.0 / np.log(10.0)) * (V_PEC / cz))
    # NED-D median vs redshift modulus
    dist_cases = {
        "redshift_lcdm": {"dist_mod": DIST_MOD_Z, "note": "luminosity distance from z=0.010064, FlatLCDM H0=70 Om0=0.3"},
        "nedd_median": {"dist_mod": NEDD_MEDIAN, "note": "NED-D median modulus 32.84, mostly Tully-Fisher, 13 published values"},
        "nedd_mean": {"dist_mod": NEDD_MEAN, "note": "NED-D mean modulus 32.87, std 0.19"},
    }

    # Early bins: non-overlapping pipeline bins with age < 2 d relative to fitted t_fl.
    early_rows = []
    for h in (2, 6, 12, 24):
        b = pipe_bins[h]
        off = adopted[h]["offset"]
        sig = adopted[h]["sigma_adopted"]
        for rec in b.itertuples():
            age = float(rec.mjd - t_fl)
            if age < -0.3 or age > 2.3:
                continue
            fnet = float(rec.flux - off)
            snr = fnet / sig if sig > 0 else np.nan
            mv_z = float(flux_to_mv(fnet, DIST_MOD_Z)) if fnet > 0 else np.nan
            mv_ned = float(flux_to_mv(fnet, NEDD_MEDIAN)) if fnet > 0 else np.nan
            # magnitude uncertainty from flux, distance, color
            if fnet > 0:
                sig_flux_mag = 2.5 / np.log(10.0) * (sig / fnet)
            else:
                sig_flux_mag = np.nan
            sig_mv = float(np.sqrt(sig_flux_mag ** 2 + NEDD_STD ** 2 + pec_mu ** 2 + VT_SIG ** 2)) if np.isfinite(sig_flux_mag) else np.nan
            early_rows.append({
                "bin_hours": h,
                "mjd": float(rec.mjd),
                "age_days": age,
                "age_if_tfl_p16": float(rec.mjd - t_fl_lo),
                "age_if_tfl_p84": float(rec.mjd - t_fl_hi),
                "flux": float(rec.flux),
                "flux_minus_offset": fnet,
                "n_cadences": int(rec.n),
                "sigma_adopted": sig,
                "snr_adopted": float(snr),
                "snr_pipeline_sigma": float(fnet / pipe_stats[h]["sigma_emp"]),
                "M_V_redshift_distance": mv_z,
                "M_V_nedd_median": mv_ned,
                "M_V_sigma_incl_distance_color": sig_mv,
                "fainter_than_MV_minus13_redshift": bool(np.isfinite(mv_z) and mv_z > -13),
                "fainter_than_MV_minus13_nedd": bool(np.isfinite(mv_ned) and mv_ned > -13),
            })
    early = pd.DataFrame(early_rows)
    early.to_csv(ROOT / "results" / "SN2023hym_early_bins.csv", index=False)
    print(early.to_string(index=False))

    # Stamp and aperture tests.
    corr = proc["corr"]
    x0, y0 = proc["x0"], proc["y0"]
    def stack(a, b):
        sel = good & (mjd >= a) & (mjd <= b)
        return np.nanmedian(corr[sel], axis=0), int(sel.sum())

    base_img, nbase = stack(60068.246, 60071.237)
    early_img, nearly = stack(t_fl, t_fl + 2.0)
    late_img, nlate = stack(t_fl + 2.0, t_fl + 4.5)

    # Find dipole: brightest absolute pixel within 8 px, excluding central 2 px, in early stamp.
    yy, xx = np.mgrid[0:early_img.shape[0], 0:early_img.shape[1]]
    rr = np.hypot(xx - x0, yy - y0)
    search = (rr > 2.0) & (rr < 8.0)
    tmp = np.where(search, np.abs(early_img), 0)
    k = np.unravel_index(np.nanargmax(tmp), tmp.shape)
    dipole = {
        "row": int(k[0]), "col": int(k[1]),
        "dx": float(k[1] - x0), "dy": float(k[0] - y0),
        "sep_px": float(np.hypot(k[1] - x0, k[0] - y0)),
        "value": float(early_img[k]),
    }
    print("dipole candidate", dipole, "target", x0, y0)

    # Aperture photometry on corrected difference images.
    apertures = {
        "prf_sigma0.85_r2.5": ("prf", 0.85, 2.5),
        "prf_sigma0.70_r1.8": ("prf", 0.70, 1.8),
        "ap_r1.5": ("ap", None, 1.5),
        "ap_r2.0": ("ap", None, 2.0),
    }
    ap_series = {}
    for label, (kind, sigp, rad) in apertures.items():
        vals = np.full(len(mjd), np.nan)
        if kind == "prf":
            w = rp.prf_weights(corr.shape[1:], x0, y0, sigma=sigp, radius=rad)
            for i in np.where(good)[0]:
                vals[i] = rp.measure(corr[i], w)
        else:
            for i in np.where(good)[0]:
                vals[i] = aperture_sum(corr[i], x0, y0, rad) - annulus_median(corr[i], x0, y0, 4.0, 7.0) * np.pi * rad ** 2
        ap_series[label] = vals

    # Normalize aperture series to the pipeline PRF using late bright cadences, so fluxes are comparable.
    late_sel = good & (mjd >= t_fl + 2.5) & (mjd <= t_fl + 4.5)
    ap_norm = {}
    for label, vals in ap_series.items():
        ref_late = np.nanmedian(flux[late_sel])
        this_late = np.nanmedian(vals[late_sel])
        scale = ref_late / this_late if this_late != 0 else np.nan
        ap_norm[label] = vals * scale
        print("aperture", label, "late scale", scale, "late median", this_late)

    ap_rows = []
    for label, vals in ap_norm.items():
        for h in (12, 24):
            b = rp.bin_light_curve(mjd, vals, good, h, proc["cadence_days"])
            # baseline offset/sigma from baseline bins
            bb = b[(b.mjd >= 60068.246) & (b.mjd <= 60071.237)]
            off = float(np.median(bb.flux)) if len(bb) else 0.0
            sig = mad_sigma(bb.flux) if len(bb) >= 3 else np.nan
            for rec in b.itertuples():
                age = float(rec.mjd - t_fl)
                if -0.2 <= age <= 2.2:
                    fnet = float(rec.flux - off)
                    ap_rows.append({
                        "aperture": label, "bin_hours": h, "mjd": float(rec.mjd),
                        "age_days": age, "flux_minus_offset": fnet,
                        "baseline_offset": off, "baseline_sigma_mad": sig,
                        "baseline_n": int(len(bb)),
                        "snr": fnet / sig if sig and sig > 0 else np.nan,
                        "M_V_redshift_distance": float(flux_to_mv(fnet, DIST_MOD_Z)) if fnet > 0 else np.nan,
                        "M_V_nedd_median": float(flux_to_mv(fnet, NEDD_MEDIAN)) if fnet > 0 else np.nan,
                    })
    ap_df = pd.DataFrame(ap_rows)
    ap_df.to_csv(ROOT / "results" / "SN2023hym_aperture_tests.csv", index=False)
    print(ap_df.to_string(index=False))

    # Publication figure.
    fig = plt.figure(figsize=(11, 10))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.3, 1.1, 1.15])
    ax = fig.add_subplot(gs[0, :])
    ax.plot(tg, fg, ".", ms=1.5, color="0.6", label="good cadences")
    for h, color in ((6, "C0"), (12, "C1"), (24, "C3")):
        b = pipe_bins[h]
        ax.plot(b.mjd, b.flux - adopted[h]["offset"], "o", ms=4, color=color, label=f"{h} h bins")
    tt = np.linspace(t_fl, fit_end, 200)
    ax.plot(tt, powerlaw(tt, *p), color="k", lw=1.2, label="power-law fit")
    f13 = rp.flux_at_MV(-13, DIST_MOD_Z, A_V)
    ax.axhline(f13, color="green", ls="--", lw=1, label="M_V = -13, redshift distance")
    f13n = rp.flux_at_MV(-13, NEDD_MEDIAN, A_V)
    ax.axhline(f13n, color="green", ls=":", lw=1, label="M_V = -13, NED-D median")
    ax.axvline(t_fl, color="k", ls="--", lw=0.8)
    ax.axvline(t_fl + 2, color="k", ls=":", lw=0.8)
    ax.axvspan(t_fl, t_fl + 2, color="gold", alpha=0.15)
    ax.set_xlim(60068.1, 60078.5)
    ax.set_ylim(-3, 16)
    ax.set_ylabel("difference flux (e-/s)")
    ax.set_xlabel("MJD")
    ax.legend(fontsize=8, ncol=3, loc="upper left")
    ax.set_title("SN 2023hym (Type Iax) Sector 65 early TESS light curve")

    ax = fig.add_subplot(gs[1, 0])
    lags = np.arange(len(ac)) * cad * 24
    ax.plot(lags, ac, color="C0")
    ax.axhline(0, color="0.5", lw=0.6)
    ax.axhline(np.exp(-1), color="0.5", ls="--", lw=0.6)
    ax.set_xlabel("lag (hours)")
    ax.set_ylabel("baseline autocorrelation")
    ax.set_xlim(0, 48)

    ax = fig.add_subplot(gs[1, 1])
    ax.hist(boot_tfl, bins=30, color="C0", alpha=0.8)
    ax.axvline(t_fl, color="k", lw=1)
    ax.set_xlabel("bootstrap t_fl (MJD)")
    ax.set_ylabel("draws")

    ax = fig.add_subplot(gs[1, 2])
    labels = ["2 h", "6 h", "12 h", "24 h"]
    x = np.arange(4)
    ax.bar(x - 0.25, [pipe_stats[h]["sigma_emp"] for h in (2, 6, 12, 24)], width=0.25, label="pipeline")
    ax.bar(x, [boot[h]["sigma_median"] for h in (2, 6, 12, 24)], width=0.25, label="block bootstrap")
    ax.bar(x + 0.25, [sliding_stats[h]["sigma_mad"] for h in (2, 6, 12, 24)], width=0.25, label="sliding MAD")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("baseline sigma (e-/s)")
    ax.legend(fontsize=7)

    for i, (img, title) in enumerate((
        (base_img, f"baseline n={nbase}"),
        (early_img, f"early <2 d n={nearly}"),
        (late_img, f"later rise n={nlate}"),
    )):
        ax = fig.add_subplot(gs[2, i])
        v = max(float(np.nanpercentile(np.abs(img), 99)), 0.5)
        ax.imshow(img, origin="lower", cmap="coolwarm", vmin=-v, vmax=v)
        ax.plot(x0, y0, "+", color="k", ms=12, mew=1.4)
        ax.set_title(title, fontsize=9)
    fig.tight_layout()
    pout = ROOT / "plots" / "SN2023hym_S0065_publication.png"
    fig.savefig(pout, dpi=130)
    plt.close(fig)
    print("wrote", pout)

    result = {
        "name": NAME,
        "sector": SECTOR,
        "type": "SN Iax[02cx-like]",
        "alias": "DLT23k",
        "host": "ESO 271-G22",
        "z": Z_HOST,
        "reference": proc["refnote"],
        "flux_scale": float(proc["scale"]),
        "baseline_cadences": int(base.sum()),
        "baseline_mjd": [float(mjd[base].min()), float(mjd[base].max())],
        "cadence_days": cad,
        "autocorr_lag_1e_cadences": lag_e,
        "autocorr_lag_1e_hours": None if lag_e is None else float(lag_e * cad * 24),
        "integral_correlation_cadences": tau_int_cad,
        "integral_correlation_hours": float(tau_int_cad * cad * 24),
        "acf": {str(k): float(ac[k]) for k in (1, 2, 5, 10, 20, 50, 100)},
        "allan": allan,
        "block_days": float(block_days),
        "bootstrap_baseline": {str(h): boot[h] for h in boot},
        "sliding_baseline": {str(h): sliding_stats[h] for h in sliding_stats},
        "adopted_baseline": {str(h): adopted[h] for h in adopted},
        "fit": {
            "A": float(p[0]), "t_fl": float(p[1]), "alpha": float(p[2]),
            "t_fl_boot_median": float(np.median(boot_tfl)),
            "t_fl_boot_p16": t_fl_lo,
            "t_fl_boot_p84": t_fl_hi,
            "alpha_boot_median": float(np.median(boot_alpha)),
            "alpha_boot_p16": float(np.percentile(boot_alpha, 16)),
            "alpha_boot_p84": float(np.percentile(boot_alpha, 84)),
            "n_boot": int(len(boot_tfl)),
            "fixed_alpha": fixed,
            "pipeline_t_fl": T_FL_PIPE,
        },
        "distance": {
            "redshift_dist_mod": DIST_MOD_Z,
            "redshift_dist_mpc": 43.437,
            "nedd_median_mod": NEDD_MEDIAN,
            "nedd_mean_mod": NEDD_MEAN,
            "nedd_std_mod": NEDD_STD,
            "nedd_min_mod": float(NEDD_MODULI.min()),
            "nedd_max_mod": float(NEDD_MODULI.max()),
            "nedd_n": int(len(NEDD_MODULI)),
            "nedd_median_mpc": 36.900,
            "peculiar_velocity_kms": V_PEC,
            "peculiar_velocity_modulus_sigma": pec_mu,
            "cz_kms": float(cz),
        },
        "color_VT": {"value": VT, "sigma": VT_SIG},
        "dipole_candidate": dipole,
        "literature": {
            "arxiv_all_2023hym": "no arXiv record returned for all:2023hym or all:DLT23k",
            "tns": "TNS classifies SN 2023hym as SN Iax[02cx-like], redshift 0.01, host ESO271-022, related AstroNote 2023-118",
            "astronote_2023_118": "ePESSTO+ classification note, bibcode 2023TNSAN.118....1H; classification only, no TESS light curve",
            "fausnaugh2023": "not in the Fausnaugh et al. 2023 sample table",
            "mit_tesstransients": "listed on MIT TessTransients sector 65 supernova page as a public TESS light curve",
            "iax_tess_paper": "Magee et al., arXiv:2506.02118, SN 2024bfu, SN 2025qe, and the early light curves of type Iax supernovae; text search found no mention of 2023hym or DLT23k",
        },
    }
    outj = ROOT / "results" / "SN2023hym_tight_analysis.json"
    outj.write_text(json.dumps(result, indent=2))
    print("wrote", outj)


if __name__ == "__main__":
    main()
