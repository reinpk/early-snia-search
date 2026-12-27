#!/usr/bin/env python3
"""SN 2026ayz (Sector 99): classify the early-time gap and test local backgrounds.

The question is whether cadences at age < 2 d, where the supernova would still
be fainter than M_V = -13, can be recovered from MJD 61055.2-61062.5.

Three rejection classes are separated:
  (a) hard data gaps: no FFI timestamp exists in the cutout;
  (b) cadences present but QUALITY != 0;
  (c) cadences present, QUALITY == 0, rejected only by the scattered-light cut.

Local 2D polynomial backgrounds (degree 2 and 3) plus a column-strap
correction are then measured on the cadences that do exist, to see whether
better background removal could recover early flux. It cannot create
cadences that were never recorded.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
CUT = ROOT / "data" / "cutouts" / "SN2026ayz" / "tess-s0099-2-2_158.459475_-31.014803_41x41_astrocut.fits"
CAD = ROOT / "results" / "lightcurves" / "SN2026ayz_S0099_cadence.csv"

T_FL = 61059.769925844645
DISC = 61061.585
WIN0, WIN1 = 61055.2, 61062.5
RA, DEC = 158.459475, -31.014803
ZP = 20.44
DIST_MOD = 32.9449
A_V = 0.2114
A_T = 0.62 * A_V


def btjd_to_mjd(btjd):
    return Time(np.asarray(btjd, float) + 2457000.0, format="jd", scale="tdb").utc.mjd


def poly_background(img, mask, degree):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    x = (xx - nx / 2) / (nx / 2)
    y = (yy - ny / 2) / (ny / 2)
    terms = []
    for i in range(degree + 1):
        for j in range(degree + 1 - i):
            terms.append((x ** i) * (y ** j))
    A = np.column_stack([t[mask] for t in terms])
    coef, *_ = np.linalg.lstsq(A, img[mask], rcond=None)
    model = np.zeros_like(img, dtype=float)
    for c, t in zip(coef, terms):
        model += c * t
    return model


def strap_correct(img, mask):
    out = img.copy()
    for j in range(img.shape[1]):
        col = mask[:, j]
        if col.sum() >= 3:
            out[:, j] -= np.median(img[col, j])
    return out


def prf_flux(img, x0, y0, sigma=0.85, radius=2.5):
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    r2 = (xx - x0) ** 2 + (yy - y0) ** 2
    w = np.exp(-0.5 * r2 / sigma ** 2)
    w[r2 > radius ** 2] = 0.0
    ok = np.isfinite(img) & (w > 0)
    if ok.sum() < 3:
        return np.nan
    return float(np.sum(w[ok] * img[ok]) / np.sum(w[ok] ** 2))


def flux_to_mv(flux):
    flux = np.asarray(flux, float)
    out = np.full(flux.shape, np.nan)
    pos = flux > 0
    m_t = -2.5 * np.log10(flux[pos]) + ZP
    out[pos] = m_t - DIST_MOD - A_T  # V - T = 0
    return out


def main():
    h = fits.open(CUT)
    d = h[1].data
    mjd = btjd_to_mjd(d["TIME"])
    quality = np.asarray(d["QUALITY"], int)
    flux = np.asarray(d["FLUX"], float)
    ffi = np.asarray(d["FFI_FILE"]).astype(str)
    wcs = WCS(h[2].header)
    x0, y0 = wcs.world_to_pixel_values(RA, DEC)
    x0, y0 = float(x0), float(y0)

    cad = pd.read_csv(CAD)
    # align pipeline flags onto cutout cadences by nearest MJD
    scat = np.zeros(len(mjd), dtype=bool)
    good = np.zeros(len(mjd), dtype=bool)
    pipe_flux = np.full(len(mjd), np.nan)
    cm = cad.mjd.to_numpy()
    for i, t in enumerate(mjd):
        j = int(np.argmin(np.abs(cm - t)))
        if abs(cm[j] - t) < 1e-4:
            scat[i] = bool(cad.scattered.iloc[j])
            good[i] = bool(cad.good.iloc[j])
            pipe_flux[i] = float(cad.flux_calibrated.iloc[j])

    dt = np.diff(mjd)
    cadence = float(np.median(dt))
    gaps = []
    for i in np.where(dt > 3 * cadence)[0]:
        gaps.append({
            "gap_start_mjd": float(mjd[i]),
            "gap_end_mjd": float(mjd[i + 1]),
            "gap_days": float(mjd[i + 1] - mjd[i]),
            "missing_cadences_approx": int(round((mjd[i + 1] - mjd[i]) / cadence)) - 1,
            "last_ffi_before": ffi[i],
            "first_ffi_after": ffi[i + 1],
        })

    in_win = (mjd >= WIN0) & (mjd <= WIN1)
    early = (mjd >= T_FL) & (mjd <= T_FL + 2.0)

    def classify(sel):
        n = int(sel.sum())
        qbad = int((sel & (quality != 0)).sum())
        scat_only = int((sel & (quality == 0) & scat).sum())
        ok = int((sel & good).sum())
        return n, qbad, scat_only, ok

    n_win, q_win, s_win, g_win = classify(in_win)
    n_early, q_early, s_early, g_early = classify(early)

    # expected timestamps if cadence had continued
    expected_early = int(np.floor(2.0 / cadence)) + 1

    # Local background tests on existing cadences.
    ny, nx = flux.shape[1:]
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x0, yy - y0)
    bg_mask = (rr >= 6.0) & (rr <= 16.0) & np.isfinite(flux[0]) & (np.abs(flux[0]) > 1e-6)
    # exclude zero-filled pixels if any
    bg_mask &= np.nanmedian(flux, axis=0) != 0

    # reference from good cadences before the gap, matching pipeline baseline end
    ref_sel = good & (mjd >= 61048.678) & (mjd <= 61055.220)
    ref = np.nanmedian(flux[ref_sel], axis=0)

    rows = []
    test_sel = np.where((mjd >= 61054.5) & (mjd <= 61064.0))[0]
    for i in test_sel:
        diff = flux[i] - ref
        rec = {
            "mjd": float(mjd[i]),
            "age_since_t_fl": float(mjd[i] - T_FL),
            "quality": int(quality[i]),
            "scattered": bool(scat[i]),
            "good": bool(good[i]),
            "ffi_file": ffi[i],
            "pipeline_flux": float(pipe_flux[i]),
            "in_requested_window": bool(WIN0 <= mjd[i] <= WIN1),
            "in_early_window": bool(T_FL <= mjd[i] <= T_FL + 2.0),
        }
        for deg in (2, 3):
            work = diff.copy()
            model = poly_background(np.where(np.isfinite(work), work, 0.0), bg_mask, deg)
            work = work - model
            work = strap_correct(work, bg_mask)
            rec[f"poly{deg}_strap_flux"] = prf_flux(work, x0, y0)
        if quality[i] != 0:
            rec["class"] = "b_quality_nonzero"
        elif scat[i]:
            rec["class"] = "c_scattered_light_only"
        elif good[i]:
            rec["class"] = "good"
        else:
            rec["class"] = "other_rejected"
        rows.append(rec)

    # gap rows: no timestamps
    for g in gaps:
        if g["gap_end_mjd"] < WIN0 or g["gap_start_mjd"] > WIN1:
            continue
        rows.append({
            "mjd": np.nan,
            "age_since_t_fl": np.nan,
            "quality": np.nan,
            "scattered": False,
            "good": False,
            "ffi_file": "",
            "pipeline_flux": np.nan,
            "in_requested_window": True,
            "in_early_window": True,
            "poly2_strap_flux": np.nan,
            "poly3_strap_flux": np.nan,
            "class": "a_hard_gap_no_ffi",
            "gap_start_mjd": g["gap_start_mjd"],
            "gap_end_mjd": g["gap_end_mjd"],
            "gap_days": g["gap_days"],
            "missing_cadences_approx": g["missing_cadences_approx"],
            "last_ffi_before": g["last_ffi_before"],
            "first_ffi_after": g["first_ffi_after"],
        })

    out = pd.DataFrame(rows)
    out_path = ROOT / "results" / "SN2026ayz_gap_recovery.csv"
    out.to_csv(out_path, index=False)

    # summary numbers
    edge = out[(out["class"] != "a_hard_gap_no_ffi") & (out.in_requested_window == True)]
    after = out[(out["class"] != "a_hard_gap_no_ffi") & (out.mjd >= 61062.514) & (out.mjd <= 61062.60)]
    print("target pixel", round(x0, 3), round(y0, 3))
    print("cadence_min", cadence * 1440)
    print("gaps:")
    for g in gaps:
        print(g)
    print(f"requested window [{WIN0}, {WIN1}] present={n_win} quality_bad={q_win} scattered_only={s_win} good={g_win}")
    print(f"early [t_fl, t_fl+2]=[{T_FL:.5f}, {T_FL+2:.5f}] present={n_early} quality_bad={q_early} scattered_only={s_early} good={g_early} expected_if_continuous~{expected_early}")
    if len(edge):
        print("edge cadences", edge.mjd.min(), edge.mjd.max(), "n", len(edge))
        print(edge[["mjd", "quality", "class", "pipeline_flux", "poly2_strap_flux", "poly3_strap_flux"]].to_string(index=False))
    if len(after):
        print("first cadences after gap")
        print(after[["mjd", "age_since_t_fl", "quality", "class", "pipeline_flux", "poly2_strap_flux", "poly3_strap_flux"]].to_string(index=False))

    # compare background methods on good cadences just before and after the gap
    comp = out[(out.good == True) & out.pipeline_flux.notna()]
    if len(comp):
        for deg in (2, 3):
            dd = comp[f"poly{deg}_strap_flux"] - comp["pipeline_flux"]
            print(f"poly{deg} minus pipeline, good cadences near gap: median {np.nanmedian(dd):.3f}, MAD {1.4826*np.nanmedian(np.abs(dd-np.nanmedian(dd))):.3f}, n={dd.notna().sum()}")

    # plot
    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=False)
    ax = axes[0]
    show = (mjd >= 61048) & (mjd <= 61066)
    ax.plot(mjd[show & good], pipe_flux[show & good], ".", ms=2, color="C0", label="good cadence")
    ax.plot(mjd[show & (quality != 0)], pipe_flux[show & (quality != 0)], ".", ms=2, color="C1", label="QUALITY != 0")
    ax.plot(mjd[show & (quality == 0) & scat], pipe_flux[show & (quality == 0) & scat], ".", ms=2, color="C3", label="scattered-light cut only")
    ax.axvspan(61055.23894, 61062.51490, color="0.8", label="hard FFI gap")
    ax.axvline(T_FL, color="k", ls="--", lw=1, label="fitted t_fl")
    ax.axvline(T_FL + 2, color="k", ls=":", lw=1, label="t_fl + 2 d")
    ax.set_ylabel("pipeline flux")
    ax.set_ylim(-8, 40)
    ax.legend(fontsize=8, loc="upper left", ncol=2)
    ax.set_title("SN 2026ayz Sector 99: early window is a hard FFI gap, not a scattered-light rejection")

    ax = axes[1]
    # timeline classification
    ax.scatter(mjd[show & good], np.ones(np.sum(show & good)), s=6, color="C0", label="good")
    ax.scatter(mjd[show & (quality != 0)], np.zeros(np.sum(show & (quality != 0))), s=8, color="C1", label="QUALITY != 0")
    ax.scatter(mjd[show & (quality == 0) & scat], -np.ones(np.sum(show & (quality == 0) & scat)), s=6, color="C3", label="scattered only")
    ax.axvspan(61055.23894, 61062.51490, color="0.85")
    ax.axvspan(T_FL, T_FL + 2, color="gold", alpha=0.25, label="[t_fl, t_fl+2 d]")
    ax.set_yticks([-1, 0, 1])
    ax.set_yticklabels(["scattered only", "QUALITY != 0", "good"])
    ax.set_ylabel("cadence class")
    ax.legend(fontsize=8, loc="center right")

    ax = axes[2]
    near = out[out["class"] != "a_hard_gap_no_ffi"]
    ax.plot(near.mjd, near.pipeline_flux, ".", ms=3, label="pipeline")
    ax.plot(near.mjd, near.poly2_strap_flux, ".", ms=3, label="poly deg 2 + strap")
    ax.plot(near.mjd, near.poly3_strap_flux, ".", ms=3, label="poly deg 3 + strap")
    ax.axvspan(61055.23894, 61062.51490, color="0.85", label="no FFI timestamps")
    ax.axvline(T_FL, color="k", ls="--", lw=1)
    ax.axvline(T_FL + 2, color="k", ls=":", lw=1)
    ax.set_xlabel("MJD")
    ax.set_ylabel("difference flux")
    ax.set_ylim(-15, 45)
    ax.legend(fontsize=8, loc="upper left")
    ax.set_title("Local polynomial backgrounds on cadences that exist")
    fig.tight_layout()
    p = ROOT / "plots" / "SN2026ayz_S0099_gap_analysis.png"
    fig.savefig(p, dpi=120)
    plt.close(fig)
    print("wrote", out_path)
    print("wrote", p)

    summary = {
        "t_fl": T_FL,
        "t_fl_plus_2": T_FL + 2,
        "hard_gap_start": 61055.23894,
        "hard_gap_end": 61062.51490,
        "window_present": n_win,
        "window_quality_bad": q_win,
        "window_scattered_only": s_win,
        "window_good": g_win,
        "early_present": n_early,
        "early_good": g_early,
    }
    pd.Series(summary).to_csv(ROOT / "results" / "SN2026ayz_gap_summary.csv", header=["value"])


if __name__ == "__main__":
    main()
