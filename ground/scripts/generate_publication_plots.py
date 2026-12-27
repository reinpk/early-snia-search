#!/usr/bin/env python3
"""Generate publication-ready diagnostic plots for Phase 3 standout early detections
and a master depth/detection overview plot across all 30 verified-z targets.

Outputs in results/plots/:
  SN_2022hrs_ztf_diagnostic.png
  SN_2021qvv_ztf_diagnostic.png
  SN_2026afco_ztf_diagnostic.png
  SN_2021aabw_decam_diagnostic.png
  overview_early_depth_and_detections.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOT_DIR = RES / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

BAND_COLORS = {
    "zg": "#1b9e77", "zr": "#d95f02", "zi": "#7570b3",
    "g": "#1b9e77", "r": "#d95f02", "i": "#7570b3", "z": "#e7298a",
}


def plot_target_lc(sn_id, archive, title_extra, out_name, xlim=(-5.5, 6.5)):
    master = pd.read_csv(RES / "master_photometry_summary.csv")
    row = master[master.sn_id == sn_id].iloc[0]
    lc_path = LC_DIR / f"{sn_id}_{archive.lower()}_epochs.csv"
    df = pd.read_csv(lc_path)
    df = df[df["good"]].sort_values("mjd").copy()
    sub = df[(df["age_d"] >= xlim[0]) & (df["age_d"] <= xlim[1])].copy()

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.6, 6.8), sharex=True, gridspec_kw={"height_ratios": [1.0, 1.15]})
    fig.suptitle(f"{row.iau_name} ({row.sn_type}, {archive}, d = {row.dist_mpc:.1f} Mpc) — {title_extra}", fontsize=11.5, fontweight="bold")

    # Top panel: flux (uJy)
    ax1.axhline(0.0, color="0.4", ls="--", lw=1.0)
    ax1.axvline(0.0, color="0.2", ls=":", lw=1.2, label=f"t_fl = MJD {row.refined_t_fl_mjd:.2f}")
    disc_age = float(row.disc_mjd) - float(row.refined_t_fl_mjd)
    ax1.axvline(disc_age, color="#b2182b", ls="-.", lw=1.2, label=f"TNS disc (+{disc_age:.2f} d)")
    ax1.axvspan(0.0, 2.0, color="#fee090", alpha=0.25, label="age < 2 d window")

    for band, g in sub.groupby("filter"):
        c = BAND_COLORS.get(band, "k")
        ax1.errorbar(g["age_d"], g["flux_ujy"], yerr=g["err_ujy_emp"], fmt="o", ms=5.5, color=c, label=band, capsize=2.5, lw=1.1)
    ax1.set_ylabel("Forced PSF flux (uJy)", fontsize=10)
    ax1.legend(loc="upper left", ncol=3, fontsize=8.5, framealpha=0.9)
    ax1.grid(True, alpha=0.25)

    # Bottom panel: M_V (detections + 3-sigma upper limits)
    ax2.axhline(-13.0, color="#2166ac", ls="--", lw=1.3, label="Target cut: M_V = -13.0")
    ax2.axvline(0.0, color="0.2", ls=":", lw=1.2)
    ax2.axvline(disc_age, color="#b2182b", ls="-.", lw=1.2)
    ax2.axvspan(0.0, 2.0, color="#fee090", alpha=0.25)
    # Target box shading: 0 < age < 2 d and M_V > -13
    ax2.fill_between([0.0, 2.0], -13.0, -7.5, color="#abdda4", alpha=0.20, label="Target regime (age<2d, M_V>-13)")

    for band, g in sub.groupby("filter"):
        c = BAND_COLORS.get(band, "k")
        det = g[g["snr"] >= 3.0]
        ul = g[g["snr"] < 3.0]
        if len(det):
            ax2.scatter(det["age_d"], det["M_V"], s=45, color=c, edgecolor="k", lw=0.6, zorder=5, label=f"{band} (>=3σ)")
            for _, r in det.iterrows():
                if -0.3 <= r["age_d"] <= 2.2 and r["M_V"] > -13.5:
                    ax2.annotate(f"{r['snr']:.1f}σ", (r["age_d"], r["M_V"]), xytext=(4, 5), textcoords="offset points", fontsize=8, color=c, fontweight="bold")
        if len(ul):
            ax2.scatter(ul["age_d"], ul["M_V_lim3"], s=32, marker="v", color=c, alpha=0.65, label=f"{band} (3σ lim)")

    ax2.set_xlabel("Rest-frame / observer age since fitted t_fl (days)", fontsize=10)
    ax2.set_ylabel("Absolute magnitude M_V (mag)", fontsize=10)
    ax2.set_xlim(xlim)
    # Determine sensible y limits (inverted mag axis)
    vals = pd.concat([sub["M_V"].dropna(), sub["M_V_lim3"].dropna()])
    y_top = min(-16.5, float(vals.min()) - 0.8) if len(vals) else -16.5
    y_bot = max(-9.5, float(vals.max()) + 0.8) if len(vals) else -9.5
    ax2.set_ylim(y_bot, y_top)
    ax2.legend(loc="lower right", ncol=3, fontsize=8.0, framealpha=0.9)
    ax2.grid(True, alpha=0.25)

    plt.tight_layout()
    out_path = PLOT_DIR / out_name
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path.name}")


def plot_overview():
    master = pd.read_csv(RES / "master_photometry_summary.csv")
    fig, ax = plt.subplots(figsize=(9.2, 5.8))

    ax.axhline(-13.0, color="#2166ac", ls="--", lw=1.4, label="Target cut: M_V = -13.0")
    ax.axhspan(-13.0, -7.5, color="#abdda4", alpha=0.18, label="Target faint regime (M_V > -13)")

    for arch, marker, color in [("ZTF", "o", "#1b9e77"), ("DECam", "s", "#d95f02")]:
        sub = master[(master.archive == arch) & master["deepest_3sig_M_V_overall"].notna()]
        ax.scatter(sub["dist_mpc"], sub["deepest_3sig_M_V_overall"], s=65, marker=marker, color=color,
                   edgecolor="k", lw=0.7, alpha=0.9, label=f"{arch} 3σ early limit (n={len(sub)})")

    # Overlay standout early detections (age < 2 d or pre-discovery)
    standouts = [
        ("SN 2022hrs (0.2d, 14.9σ)", 16.8, -12.21, (6, 8)),
        ("SN 2021qvv (0.05d, 6.8σ)", 15.3, -11.89, (6, -13)),
        ("SN 2024kce (1.0d, Ia-pec)", 12.9, -13.09, (6, 6)),
        ("SN 2021jag (obs, dusty)", 36.1, -12.34, (6, -13)),
        ("SN 2022ywf (Iax, 1.6d)", 32.5, -12.96, (6, 7)),
        ("SN 2026afco (1.8d, 3.3σ)", 60.2, -12.81, (-20, 14)),
        ("SN 2025mbz (0.9d, 9.2σ)", 154.1, -13.90, (7, 4)),
        ("SN 2025mbz hint (2.9σ)", 154.1, -12.30, (7, -11)),
        ("SN 2022dmf (1.1d, 18.9σ)", 131.4, -15.84, (7, 4)),
    ]
    for lbl, d, mv, xyoff in standouts:
        ax.scatter([d], [mv], s=115, marker="*", color="#e31a1c", edgecolor="k", lw=0.6, zorder=8)
        ax.annotate(lbl, (d, mv), xytext=xyoff, textcoords="offset points", fontsize=8.0, fontweight="bold", color="#222222")

    ax.set_xscale("log")
    ax.set_xlim(9, 350)
    ax.set_ylim(-8.0, -16.8)
    ax.set_xlabel("Luminosity / host distance (Mpc, log scale)", fontsize=10.5)
    ax.set_ylabel("Early (< 2 d) 3σ limit or detection M_V (mag)", fontsize=10.5)
    ax.set_title("Ground-Based Early SN Ia Search: Empirical 3σ Depths & Standout Early Detections (30 Verified-z Targets)", fontsize=11, fontweight="bold")
    ax.legend(loc="lower left", fontsize=8.8, framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    plt.tight_layout()
    out_path = PLOT_DIR / "overview_early_depth_and_detections.png"
    fig.savefig(out_path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path.name}")


def main():
    plot_target_lc("2022hrs", "ZTF", "Ultra-early pre-discovery detection (age 0.14–0.25 d)", "SN_2022hrs_ztf_diagnostic.png", xlim=(-5.0, 5.5))
    plot_target_lc("2021qvv", "ZTF", "Unreported ultra-early Ia-91bg detection (MJD 59386.23 zi)", "SN_2021qvv_ztf_diagnostic.png", xlim=(-4.5, 5.0))
    plot_target_lc("2026afco", "ZTF", "Unreported pre-discovery detection (MJD 61321.43 zi)", "SN_2026afco_ztf_diagnostic.png", xlim=(-4.5, 6.0))
    plot_target_lc("2021aabw", "DECam", "Pre-discovery detections & MJD 59481.35 i-band hint", "SN_2021aabw_decam_diagnostic.png", xlim=(-4.0, 8.0))
    plot_overview()


if __name__ == "__main__":
    main()
