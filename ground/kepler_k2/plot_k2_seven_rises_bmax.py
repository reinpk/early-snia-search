#!/usr/bin/env python3
"""K2 Type Ia rises against B-band maximum: 2 published + 5 newly extracted curves.

Plots the 6-hour binned K2 light curves of seven spectroscopically confirmed
Type Ia supernovae that fall on collected K2 pixels:
  published K2 curves : SN 2018oh, SN 2018agk
  newly extracted     : KSN2015a, SN 2017hbf, SN 2018alh, SN 2017flo, SN 2017jc

Inputs (produced by scripts/10_extract_lc.py and scripts/11_detrend_metrics.py):
  lc/<sn>_<epic>_3x3_6h.csv      corrected 3x3 aperture flux, 6-hour median bins
  kepler_k2_lc_metrics.csv       baseline scatter, distance modulus, A_V, z
  kepler_k2_snia_crossmatch.csv  distance, redshift, first-light estimate

Photometry conventions (same as the K2 extraction pipeline):
  Kp  = 25.3 - 2.5 log10(flux_e_s)
  M_V = Kp - DM - A_V(MW),  A_V = 3.1 E(B-V)_SFD.  Kp is treated as approximate V.
  1-sigma error: 1.0857 * sig6h / flux, with sig6h the robust 6-hour baseline scatter.
  5-sigma upper limit: M_V of flux = 5 * sig6h.

Detection rule:
  A 6-hour bin is a detection when MJD >= t_start and flux >= 3 * sig6h.
  t_start is the pipeline first-light estimate (t_fl_k2_est), except KSN2015a.
  For KSN2015a the pipeline first light is late because roll dropouts break the
  "stays above 3 sigma" test, so t_start is the first bin where the 2-day
  rolling-median SNR exceeds 3 and stays above 2.5 for most of the next 2 days.
  Bins before t_start are non-detections and are drawn as 5-sigma upper limits.
  Bins after t_start with flux < 3 * sig6h (K2 roll dropouts) are not drawn.

B-band maximum:
  SN 2018oh : MJD 58162.7   (Li et al. 2019; Shappee et al. 2019)
  SN 2018agk: MJD 58204.178 (Wang et al. 2021, SALT2)
  Other five: K2 peak of the 9-bin rolling-median 3x3 6-hour curve, taken as the
  flux-weighted centroid of the contiguous bins within 1% of the smoothed peak.
  Calibration on the two published SNe: t_Bmax - t_K2peak = -0.06 d (2018oh)
  and +0.02 d (2018agk). The adopted offset is 0.0 d.

Outputs:
  k2_seven_rises_bmax.png
  k2_seven_rises_bmax_zoom_m20_m13.png
  k2_seven_rises_bmax_points.csv
  k2_seven_rises_bmax_summary.csv
"""
from pathlib import Path
import shutil

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
# Data live in the working directory /workspace/early-snia-ground/kepler_k2.
DATA = Path("/workspace/early-snia-ground/kepler_k2")
if not (DATA / "lc").exists():
    DATA = HERE
LC = DATA / "lc"
COPY_DIR = Path("/workspace/early-snia-ground/kepler_k2")

KP_ZP = 25.3

# name, sn_id, epic, status, published t_Bmax or None, color
SNE = [
    ("SN 2018oh", "2018oh", 228682548, "published", 58162.7, "#0072b2"),
    ("SN 2018agk", "2018agk", 251502099, "published", 58204.178, "#d55e00"),
    ("KSN2015a", "KSN2015a", 211394078, "newly extracted", None, "#009e73"),
    ("SN 2017hbf", "2017hbf", 250001081, "newly extracted", None, "#cc79a7"),
    ("SN 2018alh", "2018alh", 212745249, "newly extracted", None, "#6a3d9a"),
    ("SN 2017flo", "2017flo", 248797697, "newly extracted", None, "#b8860b"),
    ("SN 2017jc", "2017jc", 246344673, "newly extracted", None, "#d62728"),
]

BMAX_SOURCE = {
    "SN 2018oh": "Li et al. 2019; Shappee et al. 2019 (t_Bmax = 58162.7 +/- 0.3)",
    "SN 2018agk": "Wang et al. 2021, SALT2 (MJD_Bpeak = 58204.178 +/- 0.008)",
}


def k2_peak(b, disc):
    """Centroid of the plateau within 1% of the smoothed 6-hour K2 peak."""
    s = b.flux.rolling(9, center=True, min_periods=3).median().values
    tt = b.mjd.values
    w = (tt > disc - 8) & (tt < disc + 18) & np.isfinite(s)
    smax = np.nanmax(np.where(w, s, np.nan))
    imax = int(np.nanargmax(np.where(w, s, np.nan)))
    idx = set(np.where(w & (s >= 0.99 * smax))[0].tolist())
    left = imax
    while left - 1 in idx:
        left -= 1
    right = imax
    while right + 1 in idx:
        right += 1
    block = np.arange(left, right + 1)
    wgt = s[block] - 0.99 * smax + 1e-6
    return float(np.average(tt[block], weights=wgt)), float(tt[left]), float(tt[right])


def smooth_rise_start(b, sig, base_end):
    b = b.copy()
    b["snr"] = b.flux / sig
    b["sm"] = b.snr.rolling(8, center=True, min_periods=4).median()
    for i in range(len(b)):
        if b.mjd.iloc[i] < base_end:
            continue
        nxt = b[(b.mjd >= b.mjd.iloc[i]) & (b.mjd <= b.mjd.iloc[i] + 2.0)]
        if b.sm.iloc[i] > 3 and (nxt.sm > 2.5).mean() > 0.8:
            return float(b.mjd.iloc[i])
    return np.nan


def mv_of(flux, dm, av):
    flux = np.asarray(flux, dtype=float)
    out = np.full(flux.shape, np.nan)
    ok = flux > 0
    out[ok] = KP_ZP - 2.5 * np.log10(flux[ok]) - dm - av
    return out


def load_all():
    metrics = pd.read_csv(DATA / "kepler_k2_lc_metrics.csv").set_index(["sn_id", "target_id"])
    cross = pd.read_csv(DATA / "kepler_k2_snia_crossmatch.csv").set_index("sn_id")
    curves = {}
    summary = []
    for name, sn, epic, status, tb_pub, color in SNE:
        m = metrics.loc[(sn, epic)]
        c = cross.loc[sn]
        z = float(c.z)
        dm = float(m.dist_mod)
        av = float(m.av_mw)
        sig = float(m.sig6h_3x3)
        b = pd.read_csv(LC / f"{sn}_{epic}_3x3_6h.csv").dropna().sort_values("mjd").reset_index(drop=True)
        tk2, plo, phi = k2_peak(b, float(m.disc_mjd))
        if tb_pub is not None:
            tb = float(tb_pub)
            src = BMAX_SOURCE[name]
        else:
            tb = tk2  # adopted offset 0.0 d
            src = (f"K2 3x3 peak MJD {tk2:.2f} (99% plateau centroid) + Kp-to-B offset 0.0 d; "
                   f"offset calibrated on SN 2018oh and SN 2018agk")
        if sn == "KSN2015a":
            t_start = smooth_rise_start(b, sig, float(m.baseline_mjd_max))
            start_note = "smoothed-rise start (pipeline first light is late because of roll dropouts)"
        else:
            t_start = float(c.t_fl_k2_est)
            start_note = "pipeline first-light estimate t_fl_k2_est"
        b["snr"] = b.flux / sig
        b["phase"] = (b.mjd - tb) / (1.0 + z)
        b["Mv"] = mv_of(b.flux.values, dm, av)
        b["Mv_err"] = 1.0857 * sig / b.flux.where(b.flux > 0, np.nan)
        lim_flux = 5.0 * sig
        lim_mv = float(mv_of([lim_flux], dm, av)[0])
        det = (b.mjd >= t_start - 1e-6) & (b.snr >= 3.0) & (b.flux > 0)
        ul = (b.mjd < t_start - 1e-6)
        b["kind"] = np.where(det, "detection", np.where(ul, "upper_limit", "dropout_or_low"))
        # K2 roll dropouts: a detection that is a local dip, fainter than 75% of
        # both the median of the previous 4 detections and the next 4 detections.
        di = np.where(det.values)[0]
        f = b.flux.values
        for k, i in enumerate(di):
            prev = f[di[max(0, k - 4):k]]
            nxt = f[di[k + 1:k + 5]]
            if len(prev) < 2 or len(nxt) < 2:
                continue
            ref = min(np.median(prev), np.median(nxt))
            if f[i] < 0.75 * ref:
                b.loc[i, "kind"] = "roll_dropout"
        b["Mv_plot"] = np.where(det, b.Mv, np.where(ul, lim_mv, np.nan))
        b["sn"] = name
        curves[name] = b

        d = b[det]
        # peak M_V: brightest 6-hour detection within 3 d of the K2 peak
        near = d[np.abs(d.mjd - tk2) <= 3.0]
        ipk = near.flux.idxmax()
        first = d.iloc[0]
        summary.append(dict(
            sn=name, status=status, distance_mpc=round(float(c.dist_mpc), 1), z=z,
            t_Bmax_mjd=round(tb, 3), t_Bmax_source=src,
            t_K2peak_mjd=round(tk2, 3), k2_plateau_mjd=f"{plo:.2f}-{phi:.2f}",
            t_start_mjd=round(t_start, 3), t_start_note=start_note,
            earliest_det_mjd=round(float(first.mjd), 3),
            earliest_det_phase_rest_d=round(float(first.phase), 2),
            earliest_det_Mv=round(float(first.Mv), 2),
            earliest_det_snr=round(float(first.snr), 1),
            peak_6h_mjd=round(float(near.loc[ipk, "mjd"]), 3),
            peak_Mv=round(float(near.loc[ipk, "Mv"]), 2),
            lim5sig_6h_Mv=round(lim_mv, 2),
            color=color,
        ))
    return curves, pd.DataFrame(summary)


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12.0,
        "axes.linewidth": 1.15,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 6,
        "ytick.major.size": 6,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
    })


def draw(ax, curves, summary, xlim, zoom=False):
    ax.axhline(-13.0, color="#333333", ls="--", lw=1.25, alpha=0.85, zorder=2)
    for row in summary.itertuples():
        b = curves[row.sn]
        col = row.color
        pub = row.status == "published"
        ls = "-" if pub else "--"
        mk = "o" if pub else "s"
        lw = 1.7 if pub else 1.5
        d = b[(b.kind == "detection") & (b.phase >= xlim[0] - 1) & (b.phase <= xlim[1] + 1)]
        u = b[(b.kind == "upper_limit") & (b.phase >= xlim[0]) & (b.phase <= xlim[1])]
        if len(u):
            ax.plot(u.phase, u.Mv_plot, marker="v", ls="none", ms=5.2 if not zoom else 6.0,
                    mfc=col, mec=col, alpha=0.55, zorder=3)
        if len(d):
            # Break the connecting line across gaps longer than 0.6 d (dropouts).
            ph = d.phase.values
            mv = d.Mv.values
            xs, ys = [], []
            for j in range(len(d)):
                if j > 0 and (d.mjd.values[j] - d.mjd.values[j - 1]) > 0.6:
                    xs.append(np.nan)
                    ys.append(np.nan)
                xs.append(ph[j])
                ys.append(mv[j])
            ax.plot(xs, ys, ls=ls, lw=lw, color=col, alpha=0.9, zorder=4)
            ax.errorbar(d.phase, d.Mv, yerr=d.Mv_err, fmt=mk, ms=4.0 if not zoom else 5.0,
                        mfc=col, mec="black", mew=0.35, ecolor=col, elinewidth=0.7,
                        capsize=0, ls="none", zorder=5)
    # threshold label, placed in a quiet region
    if zoom:
        ax.text(-13.15, -12.82, r"Search threshold ($M_V = -13$)", ha="right", va="bottom",
                fontsize=10.2, color="#333333", style="italic")
    else:
        ax.text(14.6, -12.80, r"Search threshold ($M_V = -13$)", ha="right", va="bottom",
                fontsize=10.2, color="#333333", style="italic")


def legend_handles(summary):
    hs = []
    for row in summary.itertuples():
        pub = row.status == "published"
        tag = "published" if pub else "newly extracted"
        hs.append(Line2D([0], [0], color=row.color, ls="-" if pub else "--", lw=1.8,
                         marker="o" if pub else "s", ms=5.2,
                         mfc=row.color, mec="black", mew=0.35,
                         label=f"{row.sn} ({row.distance_mpc:.1f} Mpc, {tag})"))
    hs.append(Line2D([0], [0], marker="v", ls="none", ms=6.5, color="#555555",
                     label=r"5$sigma$ upper limit (6-hour bin before the rise)"))
    hs.append(Line2D([0], [0], marker="o", ls="none", ms=5, color="#555555", mec="black", mew=0.35,
                     label=r"6-hour detection, $1sigma$ error bar"))
    return hs


def main():
    style()
    curves, summary = load_all()
    pts = pd.concat(curves.values(), ignore_index=True)
    pts = pts[["sn", "mjd", "flux", "n", "snr", "phase", "Mv", "Mv_err", "kind", "Mv_plot"]]
    pts.to_csv(HERE / "k2_seven_rises_bmax_points.csv", index=False)
    summary.to_csv(HERE / "k2_seven_rises_bmax_summary.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print(summary.drop(columns=["color"]).to_string(index=False))

    # ---- full chart ----
    fig, ax = plt.subplots(figsize=(12.2, 8.4), dpi=300)
    xlim = (-29.5, 15.0)
    draw(ax, curves, summary, xlim, zoom=False)
    ax.set_xlim(*xlim)
    ax.set_ylim(-10.4, -20.3)
    ax.set_xlabel(r"Rest-frame days from $B$-band maximum  $(MJD - t_{Bmax})/(1+z)$", fontsize=13.0)
    ax.set_ylabel(r"Absolute magnitude $M_V$ (Kp as approximate $V$, MW extinction corrected)", fontsize=12.5)
    ax.set_title("K2 Type Ia supernova rises vs. B-band maximum: 2 published and 5 newly extracted curves",
                 fontsize=12.5, fontweight="bold", pad=10)
    handles = legend_handles(summary)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=3,
               fontsize=8.6, frameon=True, framealpha=0.95, edgecolor="#cccccc",
               title="Solid line and circles: published K2 light curve.  Dashed line and squares: newly extracted K2 light curve.",
               title_fontsize=8.8, handlelength=2.8, columnspacing=1.2)
    fig.tight_layout()
    out1 = HERE / "k2_seven_rises_bmax.png"
    fig.savefig(out1, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # ---- zoom ----
    fig, ax = plt.subplots(figsize=(12.2, 8.0), dpi=300)
    zlim = (-20.0, -13.0)
    draw(ax, curves, summary, zlim, zoom=True)
    ax.set_xlim(*zlim)
    # y range from points inside the zoom, with padding
    ys = []
    for b in curves.values():
        s = b[(b.phase >= zlim[0]) & (b.phase <= zlim[1]) & np.isfinite(b.Mv_plot)]
        ys.extend(s.Mv_plot.tolist())
    y_bright = min(ys) - 0.5
    y_faint = max(max(ys) + 0.5, -11.3)
    ax.set_ylim(y_faint, min(y_bright, -18.6))
    ax.set_xlabel(r"Rest-frame days from $B$-band maximum  $(MJD - t_{Bmax})/(1+z)$", fontsize=13.0)
    ax.set_ylabel(r"Absolute magnitude $M_V$ (Kp as approximate $V$, MW extinction corrected)", fontsize=12.5)
    ax.set_title("K2 Type Ia supernova rises vs. B-band maximum  (early-rise zoom: -20 to -13 d)",
                 fontsize=12.5, fontweight="bold", pad=10)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=3,
               fontsize=8.6, frameon=True, framealpha=0.95, edgecolor="#cccccc",
               title="Solid line and circles: published K2 light curve.  Dashed line and squares: newly extracted K2 light curve.",
               title_fontsize=8.8, handlelength=2.8, columnspacing=1.2)
    fig.tight_layout()
    out2 = HERE / "k2_seven_rises_bmax_zoom_m20_m13.png"
    fig.savefig(out2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out1)
    print("Saved", out2)

    if COPY_DIR.exists() and COPY_DIR.resolve() != HERE.resolve():
        for p in (out1, out2, Path(__file__).resolve(),
                  HERE / "k2_seven_rises_bmax_points.csv", HERE / "k2_seven_rises_bmax_summary.csv"):
            shutil.copy2(p, COPY_DIR / p.name)
        print("Copied outputs to", COPY_DIR)


if __name__ == "__main__":
    main()
