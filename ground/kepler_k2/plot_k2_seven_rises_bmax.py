#!/usr/bin/env python3
"""B-max charts of seven K2 Type Ia rises.

Published K2 light curves:
  SN 2018oh  : Dimitriadis et al. 2019, ApJL 870, L1.
               VizieR J/ApJ/870/L1, table2 (SN 2018oh K2 photometry).
               The table gives apparent Kepler magnitudes and 3-sigma upper limits.
  SN 2018agk : Wang et al. 2021, ApJ 923, 167.
               VizieR J/ApJ/923/167, fig2 (K2 light curve of SN 2018agk).
               The table gives net counts. The pre-explosion host baseline is
               subtracted. Wang et al. calibrate counts to AB magnitudes with
               zp = 25.219 +/- 0.045.

Newly extracted curves:
  KSN2015a, SN 2017hbf, SN 2018alh, SN 2017flo, SN 2017jc.
  Extraction uses a large aperture so roll motion does not move the source
  out of the aperture:
    KSN2015a and SN 2017jc : 7x7, local background subtracted
    SN 2018alh and SN 2017flo : 5x5, local background subtracted
    SN 2017hbf : all collected pixels of the 7x7 stamp
  Roll correction: in a moving window of +/- 1.0 day, a joint fit of a
  quadratic time polynomial and a 2nd-order 2D polynomial in the pointing
  offsets dx and dy. The roll term is subtracted relative to its median in
  the window. The fit is repeated across the full campaign, with iterative
  4-sigma clipping. Thruster-jump cadences (|d dx| or |d dy| > 0.25 pixel)
  and bad-quality cadences are removed first. Because every window is local,
  the roll model is constrained on both sides of a mid-campaign roll reversal
  and is not extrapolated across the reversal.
  A linear baseline, fit on the pre-rise window only, is subtracted to remove
  slow host-baseline drift.

Photometry:
  M_V = Kp - DM - A_V(MW). DM and A_V come from kepler_k2_snia_crossmatch.csv.
  Kp is treated as approximate V.
  30-min samples are binned to 6-hour medians.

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
DATA = Path("/workspace/early-snia-ground/kepler_k2")
JR = DATA / "joint_roll"
COPY_DIR = DATA

COLORS = {
    "SN 2018oh": "#0072b2",
    "SN 2018agk": "#d55e00",
    "KSN2015a": "#009e73",
    "SN 2017hbf": "#cc79a7",
    "SN 2018alh": "#6a3d9a",
    "SN 2017flo": "#b8860b",
    "SN 2017jc": "#d62728",
}
ORDER = list(COLORS)

NOTES = {
    "KSN2015a": (
        "7x7 aperture. Host baseline 20,860 e-/s; host/SN peak ratio 14.6 (bright host). "
        "Roll reversal at MJD 57177, during the rise. Residual dip of about 0.2 mag near the reversal. "
        "Slow pre-rise baseline drift is removed with a linear trend. "
        "At the DECam discovery (MJD 57176, i = 18.49) this curve gives M_V about -17.6, close to M about -17.5."
    ),
    "SN 2017hbf": (
        "All collected pixels of the 7x7 stamp, because the SN is near the stamp edge. "
        "No background pixels remain, so the baseline includes sky. "
        "Host baseline 8,160 e-/s; host/SN peak ratio 11.0. "
        "Roll reversal near MJD 58041, after peak. Short-timescale scatter is similar before and after the reversal."
    ),
    "SN 2018alh": (
        "5x5 aperture. Host baseline 5,110 e-/s; host/SN peak ratio 10.7. "
        "No strong mid-campaign roll reversal. Pointing offsets stay within about 0.1 pixel. "
        "The peak is broad, so t_Bmax from the K2 plateau is uncertain by about 1 day."
    ),
    "SN 2017flo": (
        "5x5 aperture. Host baseline 1,960 e-/s; host/SN peak ratio 5.2. "
        "Roll reversal near MJD 57957, close to peak. The rise stays smooth across the reversal."
    ),
    "SN 2017jc": (
        "7x7 aperture. Host baseline 2,620 e-/s; host/SN peak ratio 3.6. "
        "Roll reversal near MJD 57783, after peak, followed by a data gap. "
        "Bin-to-bin scatter is larger after the reversal."
    ),
}

BMAX_SOURCE = {
    "SN 2018oh": "Li et al. 2019; Shappee et al. 2019 (t_Bmax = 58162.7 +/- 0.3)",
    "SN 2018agk": "Wang et al. 2021, SALT2 (MJD_Bpeak = 58204.178 +/- 0.008)",
}
LC_SOURCE = {
    "SN 2018oh": "Dimitriadis et al. 2019, ApJL 870, L1; VizieR J/ApJ/870/L1 table2",
    "SN 2018agk": "Wang et al. 2021, ApJ 923, 167; VizieR J/ApJ/923/167 fig2; zp = 25.219",
}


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


def draw(ax, pts, summary, xlim, zoom=False):
    ax.axhline(-13.0, color="#333333", ls="--", lw=1.25, alpha=0.85, zorder=2)
    for row in summary.itertuples():
        b = pts[pts.sn == row.sn]
        col = COLORS[row.sn]
        pub = row.status == "published"
        ls = "-" if pub else "--"
        mk = "o" if pub else "s"
        d = b[(b.kind == "detection") & (b.phase >= xlim[0] - 1) & (b.phase <= xlim[1] + 1)]
        u = b[(b.kind == "upper_limit") & (b.phase >= xlim[0]) & (b.phase <= xlim[1])]
        if len(u):
            ax.plot(u.phase, u.Mv_plot, marker="v", ls="none", ms=5.0 if not zoom else 6.0,
                    mfc=col, mec=col, alpha=0.55, zorder=3)
        if len(d):
            ph = d.phase.values
            mv = d.Mv.values
            xs, ys = [], []
            for j in range(len(d)):
                if j > 0 and (d.mjd.values[j] - d.mjd.values[j - 1]) > 0.6:
                    xs.append(np.nan)
                    ys.append(np.nan)
                xs.append(ph[j])
                ys.append(mv[j])
            ax.plot(xs, ys, ls=ls, lw=1.7 if pub else 1.5, color=col, alpha=0.9, zorder=4)
            ax.errorbar(d.phase, d.Mv, yerr=d.Mv_err, fmt=mk, ms=4.0 if not zoom else 5.0,
                        mfc=col, mec="black", mew=0.35, ecolor=col, elinewidth=0.7,
                        capsize=0, ls="none", zorder=5)
    if zoom:
        ax.text(-13.15, -12.78, r"Search threshold ($M_V = -13$)", ha="right", va="bottom",
                fontsize=10.2, color="#333333", style="italic")
    else:
        ax.text(14.6, -12.78, r"Search threshold ($M_V = -13$)", ha="right", va="bottom",
                fontsize=10.2, color="#333333", style="italic")


def legend_handles(summary):
    hs = []
    for row in summary.itertuples():
        pub = row.status == "published"
        tag = "published" if pub else "newly extracted"
        hs.append(Line2D([0], [0], color=COLORS[row.sn], ls="-" if pub else "--", lw=1.8,
                         marker="o" if pub else "s", ms=5.2,
                         mfc=COLORS[row.sn], mec="black", mew=0.35,
                         label=f"{row.sn} ({row.distance_mpc:.1f} Mpc, {tag})"))
    hs.append(Line2D([0], [0], marker="v", ls="none", ms=6.5, color="#555555",
                     label=r"5$\sigma$ upper limit (6-hour bin before the rise)"))
    hs.append(Line2D([0], [0], marker="o", ls="none", ms=5, color="#555555", mec="black", mew=0.35,
                     label=r"6-hour detection, 1$\sigma$ error bar"))
    return hs


def note_text():
    return "\n".join([
        "Notes on the newly extracted curves. Host flux is the pre-rise baseline in the extraction aperture.",
        "KSN2015a: 7x7 aperture. Host baseline 20,860 e-/s; host/SN peak ratio 14.6 (bright host). Roll reversal at MJD 57177, during the rise.",
        "    Residual dip of about 0.2 mag near the reversal. Slow pre-rise baseline drift is removed with a linear trend.",
        "    DECam discovery (MJD 57176, i = 18.49) corresponds to M about -17.5. This K2 curve gives M_V about -17.6 at that time.",
        "SN 2017hbf: all collected pixels of the 7x7 stamp, because the SN is near the stamp edge. No background pixels remain, so the baseline includes sky.",
        "    Host baseline 8,160 e-/s; host/SN peak ratio 11.0. Roll reversal near MJD 58041, after peak. Scatter is similar before and after the reversal.",
        "SN 2018alh: 5x5 aperture. Host baseline 5,110 e-/s; host/SN peak ratio 10.7. No strong mid-campaign roll reversal.",
        "    Pointing offsets stay within about 0.1 pixel. The peak is broad, so t_Bmax from the K2 plateau is uncertain by about 1 day.",
        "SN 2017flo: 5x5 aperture. Host baseline 1,960 e-/s; host/SN peak ratio 5.2. Roll reversal near MJD 57957, close to peak. The rise stays smooth.",
        "SN 2017jc: 7x7 aperture. Host baseline 2,620 e-/s; host/SN peak ratio 3.6. Roll reversal near MJD 57783, after peak, followed by a data gap.",
        "    Bin-to-bin scatter is larger after the reversal.",
        "Published curves: SN 2018oh from Dimitriadis et al. 2019 (VizieR J/ApJ/870/L1); SN 2018agk from Wang et al. 2021 (VizieR J/ApJ/923/167).",
    ])


def main():
    style()
    pts = pd.read_csv(JR / "k2_seven_rises_bmax_points_raw.csv")
    summary = pd.read_csv(JR / "k2_seven_rises_bmax_summary_raw.csv")
    summary["sn"] = pd.Categorical(summary.sn, ORDER, ordered=True)
    summary = summary.sort_values("sn").reset_index(drop=True)
    summary["color"] = summary.sn.map(COLORS)
    summary["t_Bmax_source"] = [
        BMAX_SOURCE.get(sn, f"K2 peak MJD {tk:.2f} (99% plateau centroid) + Kp-to-B offset 0.0 d; offset calibrated on SN 2018oh and SN 2018agk")
        for sn, tk in zip(summary.sn.astype(str), summary.t_K2peak_mjd)
    ]
    summary["light_curve_source"] = [
        LC_SOURCE.get(sn, "this work: large-aperture K2 photometry with a moving-window joint roll model")
        for sn in summary.sn.astype(str)
    ]
    summary["host_to_sn_peak_ratio"] = [
        round(h / p, 2) if np.isfinite(h) and p else np.nan
        for h, p in zip(summary.host_baseline_flux, summary.peak_sn_flux)
    ]
    summary["caveat"] = [NOTES.get(sn, "published K2 light curve") for sn in summary.sn.astype(str)]

    reversal = {
        "KSN2015a": 57177.0,
        "SN 2017hbf": 58041.0,
        "SN 2018alh": float("nan"),
        "SN 2017flo": 57957.0,
        "SN 2017jc": 57783.0,
    }
    scatter_before = {
        "KSN2015a": 7.46,
        "SN 2017hbf": 4.68,
        "SN 2018alh": 3.01,
        "SN 2017flo": 6.19,
        "SN 2017jc": 5.68,
    }
    scatter_after = {
        "KSN2015a": 8.93,
        "SN 2017hbf": 4.51,
        "SN 2018alh": 3.01,
        "SN 2017flo": 6.75,
        "SN 2017jc": 6.80,
    }
    summary["roll_reversal_mjd"] = [reversal.get(sn, float("nan")) for sn in summary.sn.astype(str)]
    summary["within_bin_scatter_before_reversal_e_s"] = [scatter_before.get(sn, float("nan")) for sn in summary.sn.astype(str)]
    summary["within_bin_scatter_after_reversal_e_s"] = [scatter_after.get(sn, float("nan")) for sn in summary.sn.astype(str)]

    cols = ["sn", "mjd", "sn_flux", "n", "snr", "phase", "Mv", "Mv_err", "kind", "Mv_plot"]
    pts_out = pts[cols].rename(columns={"sn_flux": "flux"})
    pts_out.to_csv(HERE / "k2_seven_rises_bmax_points.csv", index=False)
    summary.to_csv(HERE / "k2_seven_rises_bmax_summary.csv", index=False)

    handles = legend_handles(summary)

    # full chart
    fig, ax = plt.subplots(figsize=(12.6, 11.2), dpi=300)
    xlim = (-22.0, 15.0)
    draw(ax, pts, summary, xlim, zoom=False)
    ax.set_xlim(*xlim)
    ax.set_ylim(-10.6, -20.4)
    ax.set_xlabel(r"Rest-frame days from $B$-band maximum  $(MJD - t_{Bmax})/(1+z)$", fontsize=13.0)
    ax.set_ylabel(r"Absolute magnitude $M_V$ (Kp as approximate $V$, MW extinction corrected)", fontsize=12.5)
    ax.set_title("K2 Type Ia supernova rises vs. B-band maximum: 2 published and 5 newly extracted curves",
                 fontsize=12.5, fontweight="bold", pad=10)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.262), ncol=3,
               fontsize=8.4, frameon=True, framealpha=0.95, edgecolor="#cccccc",
               title="Solid line and circles: published K2 light curve.  Dashed line and squares: newly extracted K2 light curve.",
               title_fontsize=8.6, handlelength=2.8, columnspacing=1.2)
    fig.text(0.5, 0.012, note_text(), ha="center", va="bottom", fontsize=8.0,
             linespacing=1.35,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#f7f7f7", edgecolor="#cccccc"))
    fig.tight_layout(rect=(0, 0.25, 1, 1))
    out1 = HERE / "k2_seven_rises_bmax.png"
    fig.savefig(out1, dpi=300, bbox_inches="tight")
    plt.close(fig)

    # zoom
    fig, ax = plt.subplots(figsize=(12.4, 8.6), dpi=300)
    zlim = (-20.0, -13.0)
    draw(ax, pts, summary, zlim, zoom=True)
    ax.set_xlim(*zlim)
    ys = []
    for sn in ORDER:
        s = pts[(pts.sn == sn) & (pts.phase >= zlim[0]) & (pts.phase <= zlim[1]) & np.isfinite(pts.Mv_plot)]
        ys.extend(s.Mv_plot.tolist())
    y_bright = min(ys) - 0.45
    y_faint = max(max(ys) + 0.45, -11.2)
    ax.set_ylim(y_faint, min(y_bright, -18.4))
    ax.set_xlabel(r"Rest-frame days from $B$-band maximum  $(MJD - t_{Bmax})/(1+z)$", fontsize=13.0)
    ax.set_ylabel(r"Absolute magnitude $M_V$ (Kp as approximate $V$, MW extinction corrected)", fontsize=12.5)
    ax.set_title("K2 Type Ia supernova rises vs. B-band maximum  (early-rise zoom: -20 to -13 d)",
                 fontsize=12.5, fontweight="bold", pad=10)
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=3,
               fontsize=8.4, frameon=True, framealpha=0.95, edgecolor="#cccccc",
               title="Solid line and circles: published K2 light curve.  Dashed line and squares: newly extracted K2 light curve.",
               title_fontsize=8.6, handlelength=2.8, columnspacing=1.2)
    fig.tight_layout()
    out2 = HERE / "k2_seven_rises_bmax_zoom_m20_m13.png"
    fig.savefig(out2, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out1)
    print("Saved", out2)

    if COPY_DIR.exists() and COPY_DIR.resolve() != HERE.resolve():
        for p in (out1, out2, Path(__file__).resolve(),
                  HERE / "k2_seven_rises_bmax_points.csv",
                  HERE / "k2_seven_rises_bmax_summary.csv"):
            shutil.copy2(p, COPY_DIR / p.name)
        print("Copied outputs to", COPY_DIR)


if __name__ == "__main__":
    main()
