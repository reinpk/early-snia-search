#!/usr/bin/env python3
"""Publication-grade B-band maximum headline chart showing all THREE new Subaru HSC
early Type Ia supernovae (SN 2023agm, SN 2021sve, SN 2021dlb) alongside Ni et al.
(2023) benchmark early light curves (SN 2018aoz, SN 2011fe, SN 2018oh, SN 2017cbv).

Also shows the four deep HSC upper-limit (non-detection) targets SN 2022joj,
SN 2022lxq (two nights), SN 2023eqp, and SN 2023jdk as downward-triangle 5-sigma
upper limits. Their B-band maxima come from the same SALT2 procedure, fitted by
scripts/fit_bmax_upper_limit_targets.py (results/plots/upper_limit_targets_bmax_fits.json).

Fits SALT2 (sncosmo) B-band maximum to ZTF g/r photometry for all three SNe so
all three share a uniform, physical rest-frame phase axis (days since B-max).
"""
import json
import warnings
warnings.filterwarnings("ignore")
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.table import Table
import sncosmo

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOTS = RES / "plots"
DIG = PLOTS / "digitize"

JY_10PC = 3631.0 * 1e-23  # erg s^-1 cm^-2 Hz^-1 at 10 pc


def fetch_alerce_ztf(sn_id, oid, ra, dec):
    out_csv = LC_DIR / f"{sn_id}_ztf_alerce.csv"
    if out_csv.exists() and out_csv.stat().st_size > 200:
        return pd.read_csv(out_csv)
    r = requests.get(f"https://api.alerce.online/ztf/v1/objects/{oid}/detections", timeout=30)
    r.raise_for_status()
    dets = r.json()
    rows = []
    for d in dets:
        fid = d.get("fid")
        if fid not in (1, 2):
            continue
        mag = d.get("magpsf")
        emag = d.get("sigmapsf")
        mjd = d.get("mjd")
        if mag is None or emag is None or mjd is None:
            continue
        flux_ujy = 10.0 ** (0.4 * (23.9 - mag))
        err_ujy = flux_ujy * emag / 1.0857362
        rows.append({
            "oid": oid, "mjd": float(mjd),
            "filter": "zg" if fid == 1 else "zr",
            "band": "ztfg" if fid == 1 else "ztfr",
            "mag_ab": float(mag), "mag_err": float(emag),
            "flux_ujy": float(flux_ujy), "flux_err_ujy": float(err_ujy),
        })
    df = pd.DataFrame(rows).sort_values("mjd").reset_index(drop=True)
    df.to_csv(out_csv, index=False)
    return df


def fit_salt2_bmax(df_ztf, z, mjd_min, mjd_max, name):
    sel = df_ztf[(df_ztf["mjd"] >= mjd_min) & (df_ztf["mjd"] <= mjd_max)].copy()
    t = Table()
    t["mjd"] = sel["mjd"].values
    t["band"] = sel["band"].values
    t["flux"] = sel["flux_ujy"].values
    t["fluxerr"] = np.maximum(sel["flux_err_ujy"].values, 0.03 * sel["flux_ujy"].values)
    t["zp"] = np.full(len(sel), 23.9)
    t["zpsys"] = np.array(["ab"] * len(sel))
    model = sncosmo.Model(source="salt2")
    model.set(z=z)
    fres, fit = sncosmo.fit_lc(t, model, ["t0", "x0", "x1", "c"])
    t0 = float(fit.get("t0"))
    tt = np.linspace(t0 - 8, t0 + 10, 1801)
    bflux = fit.bandflux("bessellb", tt, zp=23.9, zpsys="ab")
    mjd_bmax = float(tt[np.nanargmax(bflux)])
    chi2_red = float(fres.chisq / max(1, fres.ndof))
    bmax_err = float(fres.errors["t0"]) * max(1.0, np.sqrt(chi2_red))
    salt = {n: float(v) for n, v in zip(fres.param_names, fres.parameters)}
    info = {
        "name": name,
        "z": z,
        "n_ztf_points": int(len(sel)),
        "mjd_bmax": mjd_bmax,
        "mjd_bmax_err": bmax_err,
        "salt2_t0": t0,
        "x1": salt["x1"],
        "c": salt["c"],
        "chi2": float(fres.chisq),
        "ndof": int(fres.ndof),
    }
    print(f"[{name}] SALT2 B-max = MJD {mjd_bmax:.2f} +/- {bmax_err:.2f} (n={len(sel)}, x1={salt['x1']:.2f}, c={salt['c']:.2f}, chi2/ndof={chi2_red:.2f})")
    return info

# Schlafly & Finkbeiner (2011) R_V = 3.1 coefficients and early band-to-V offsets,
# identical to scripts/run_hsc_batch_photometry.py.
EXT_COEFF = {"HSC-g": 3.237, "HSC-r2": 2.176, "HSC-z": 1.217}
BAND_TO_V = {"HSC-g": -0.01, "HSC-r2": -0.01, "HSC-z": +0.30}

DROP_LABELED_UL = {"2023jdk"}  # M_V > -15.84 is brighter than -13; not shown on the final chart

UL_STYLE = {
    "2022joj": dict(color="#1b7837", label="SN 2022joj HSC-g"),
    "2022lxq": dict(color="#6a3d9a", label="SN 2022lxq HSC-g (2 nights)"),
    "2023eqp": dict(color="#8c510a", label="SN 2023eqp HSC-g"),
    "2023jdk": dict(color="#111111", label="SN 2023jdk HSC-z"),
}


def load_upper_limits():
    """Vetted 5-sigma stacked limits, placed on the SALT2 B-max phase axis."""
    lim = pd.read_csv(RES / "hsc_batch_deep_upper_limits.csv")
    fits = json.loads((PLOTS / "upper_limit_targets_bmax_fits.json").read_text())
    cat = pd.read_csv(RES / "hsc_matches.csv").set_index("sn_id")
    rows = []
    for _, r in lim.iterrows():
        f = fits[r["iau_name"]]
        z = float(f["z"])
        c = cat.loc[r["sn_id"]]
        dm, ebv = float(c["dist_mod"]), float(c["av_mw"]) / 3.1
        filt = r["filter"]
        band_abs_lim = float(r["mag_lim5_ab"]) - dm - EXT_COEFF[filt] * ebv
        rows.append({
            "iau_name": r["iau_name"], "sn_id": r["sn_id"], "filter": filt,
            "ut_date": r["ut_date"], "mjd": float(r["mjd"]),
            "rest_age_fl_d": float(r["rest_age_fl_d"]),
            "catalog_t_fl_mjd": float(c["est_t_fl_mjd"]),
            "z": z, "dm": dm, "ebv_mw": ebv,
            "mjd_bmax": float(f["mjd_bmax"]), "mjd_bmax_err": float(f["mjd_bmax_err"]),
            "phase_bmax_rest_d": (float(r["mjd"]) - float(f["mjd_bmax"])) / (1.0 + z),
            "phase_bmax_err_d": float(f["mjd_bmax_err"]) / (1.0 + z),
            "mag_lim5_ab": float(r["mag_lim5_ab"]),
            "band_abs_lim5": band_abs_lim,
            "M_V_lim5": float(r["M_V_lim5"]),
            "n_tmpl": int(r["n_tmpl"]), "exposures": r["exposures"],
        })
    return pd.DataFrame(rows), fits


def main():
    # 1. Load SN 2023agm (already fitted & assembled)
    agm_fit = json.loads((PLOTS / "SN_2023agm_bmax_fit.json").read_text())
    agm_df = pd.read_csv(PLOTS / "SN_2023agm_photometry_assembled.csv")
    agm_hsc = agm_df[(agm_df["source"] == "Subaru HSC") & (agm_df["detection"] == True)].copy()
    agm_ztf = agm_df[(agm_df["source"] == "ZTF") & (agm_df["detection"] == True) & (~agm_df["note"].str.contains("shallow", na=False))].copy()

    # 2. Fetch ZTF + fit SALT2 B-max for SN 2021sve and SN 2021dlb
    matches = pd.read_csv(RES / "hsc_matches.csv").set_index("sn_id")

    sve_m = matches.loc["2021sve"]
    sve_z, sve_dm, sve_av = float(sve_m["z"]), float(sve_m["dist_mod"]), float(sve_m["av_mw"])
    sve_ebv = sve_av / 3.1
    sve_ztf = fetch_alerce_ztf("2021sve", "ZTF21abkaoxe", float(sve_m["ra_deg"]), float(sve_m["dec_deg"]))
    sve_fit = fit_salt2_bmax(sve_ztf, sve_z, 59395, 59460, "SN 2021sve")
    sve_hsc = pd.read_csv(LC_DIR / "2021sve_hsc_epochs.csv")
    sve_hsc["phase_bmax"] = (sve_hsc["mjd"] - sve_fit["mjd_bmax"]) / (1.0 + sve_z)
    sve_hsc["abs_mag"] = sve_hsc["mag_ab"] - sve_dm - 3.237 * sve_ebv
    sve_ztf["phase_bmax"] = (sve_ztf["mjd"] - sve_fit["mjd_bmax"]) / (1.0 + sve_z)
    sve_ztf["a_mw"] = sve_ztf["filter"].map({"zg": 3.303 * sve_ebv, "zr": 2.285 * sve_ebv})
    sve_ztf["abs_mag"] = sve_ztf["mag_ab"] - sve_dm - sve_ztf["a_mw"]

    dlb_m = matches.loc["2021dlb"]
    dlb_z, dlb_dm, dlb_av = float(dlb_m["z"]), float(dlb_m["dist_mod"]), float(dlb_m["av_mw"])
    dlb_ebv = dlb_av / 3.1
    dlb_ztf = fetch_alerce_ztf("2021dlb", "ZTF21aamgcrv", float(dlb_m["ra_deg"]), float(dlb_m["dec_deg"]))
    dlb_fit = fit_salt2_bmax(dlb_ztf, dlb_z, 59255, 59330, "SN 2021dlb")
    dlb_hsc = pd.read_csv(LC_DIR / "2021dlb_hsc_epochs.csv")
    dlb_hsc["phase_bmax"] = (dlb_hsc["mjd"] - dlb_fit["mjd_bmax"]) / (1.0 + dlb_z)
    dlb_hsc["abs_mag"] = dlb_hsc["mag_ab"] - dlb_dm - 2.176 * dlb_ebv
    dlb_ztf["phase_bmax"] = (dlb_ztf["mjd"] - dlb_fit["mjd_bmax"]) / (1.0 + dlb_z)
    dlb_ztf["a_mw"] = dlb_ztf["filter"].map({"zg": 3.303 * dlb_ebv, "zr": 2.285 * dlb_ebv})
    dlb_ztf["abs_mag"] = dlb_ztf["mag_ab"] - dlb_dm - dlb_ztf["a_mw"]

    for lbl, hsc_d in [("SN 2023agm", agm_hsc), ("SN 2021sve", sve_hsc), ("SN 2021dlb", dlb_hsc)]:
        ph_col = "phase_bmax_rest_d" if "phase_bmax_rest_d" in hsc_d.columns else "phase_bmax"
        print(f"  {lbl} HSC points: phases={np.round(hsc_d[ph_col].values, 2)}, M={np.round(hsc_d['abs_mag'].values, 2)}")

    fits_all = {
        "SN 2023agm": {
            "mjd_bmax": agm_fit["mjd_bmax"], "mjd_bmax_err": agm_fit["mjd_bmax_err"],
            "z": agm_fit["z"], "dm": agm_fit["dm"], "x1": agm_fit["x1"], "c": agm_fit["c"],
            "hsc_phases_bmax_d": [round(float(x), 2) for x in agm_hsc["phase_bmax_rest_d"]],
            "hsc_abs_mags": [round(float(x), 2) for x in agm_hsc["abs_mag"]],
        },
        "SN 2021sve": {
            **sve_fit, "dm": sve_dm,
            "hsc_phases_bmax_d": [round(float(x), 2) for x in sve_hsc["phase_bmax"]],
            "hsc_abs_mags": [round(float(x), 2) for x in sve_hsc["abs_mag"]],
        },
        "SN 2021dlb": {
            **dlb_fit, "dm": dlb_dm,
            "hsc_phases_bmax_d": [round(float(x), 2) for x in dlb_hsc["phase_bmax"]],
            "hsc_abs_mags": [round(float(x), 2) for x in dlb_hsc["abs_mag"]],
        },
    }
    ul, ul_fits = load_upper_limits()
    for name, f in ul_fits.items():
        sub = ul[ul["iau_name"] == name]
        fits_all[name] = {
            "kind": "deep_upper_limit_target",
            "anchor_method": "SALT2 (sncosmo) B-max fit to public ZTF g/r detections (ALeRCE), same procedure as the detections",
            "ztf_oid": f["ztf_oid"],
            "n_ztf_points": f["n_ztf_points"],
            "mjd_bmax": f["mjd_bmax"], "mjd_bmax_err": f["mjd_bmax_err"],
            "salt2_t0": f["salt2_t0"], "x1": f["x1"], "c": f["c"],
            "chi2": f["chi2"], "ndof": f["ndof"],
            "z": f["z"], "dm": float(sub["dm"].iloc[0]),
            "catalog_t_fl_mjd": float(sub["catalog_t_fl_mjd"].iloc[0]),
            "limits": [
                {
                    "filter": x["filter"], "ut_date": x["ut_date"], "mjd": round(x["mjd"], 3),
                    "rest_age_fl_d": round(x["rest_age_fl_d"], 2),
                    "phase_bmax_rest_d": round(x["phase_bmax_rest_d"], 2),
                    "phase_bmax_err_d": round(x["phase_bmax_err_d"], 2),
                    "mag_lim5_ab": round(x["mag_lim5_ab"], 2),
                    "band_abs_lim5": round(x["band_abs_lim5"], 2),
                    "M_V_lim5": round(x["M_V_lim5"], 2),
                }
                for _, x in sub.iterrows()
            ],
        }
    for k in ("SN 2023agm", "SN 2021sve", "SN 2021dlb"):
        fits_all[k].setdefault("kind", "early_detection")
    (PLOTS / "headline_bmax_three_sne_2020_2026_bmax_fits.json").write_text(json.dumps(fits_all, indent=2) + "\n")
    for _, x in ul.iterrows():
        print(f"  {x['iau_name']} {x['filter']} {x['ut_date']}: phase_bmax={x['phase_bmax_rest_d']:.2f} d, "
              f"M_V > {x['M_V_lim5']:.2f}, band abs > {x['band_abs_lim5']:.2f}")

    # 3. Load cleaned Ni et al. (2023) digitized comparison curves
    main_comp = pd.read_csv(DIG / "ni2023_digitized_main_clean.csv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12.5,
        "axes.linewidth": 1.15,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": False,
        "xtick.major.size": 6,
        "ytick.major.size": 6,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
    })

    fig, ax = plt.subplots(figsize=(11.5, 7.8), dpi=300)

    # M_V = -13 mission threshold line
    ax.axhline(-13.0, color="#444444", ls="--", lw=1.25, alpha=0.85, zorder=2)
    ax.text(2.0, -13.35, r"Search threshold ($M_V = -13$)", ha="right", va="top",
            fontsize=10.5, color="#333333", style="italic")

    # Plot Ni et al. 2023 comparison curves (muted background so our 3 SNe stand out cleanly)
    COMP_STYLE = {
        "2018aoz U": dict(color="#7ec8ca", marker="o", alpha=0.45, ms=4.5),
        "2018aoz B": dict(color="#6c7bf0", marker="o", alpha=0.45, ms=4.5),
        "2018aoz V": dict(color="#6ba85a", marker="o", alpha=0.45, ms=4.5),
        "2018aoz r": dict(color="#f0be6e", marker="o", alpha=0.45, ms=4.5),
        "2018aoz i": dict(color="#eb786c", marker="o", alpha=0.45, ms=4.5),
        "2011fe g/V": dict(color="#555555", marker="s", alpha=0.60, ms=4.8),
        "2018oh K2": dict(color="#b5b5b5", marker="o", alpha=0.50, ms=4.2),
        "2017cbv V": dict(color="#555555", marker="D", alpha=0.55, ms=4.8),
    }
    for name, st in COMP_STYLE.items():
        sub = main_comp[main_comp["series"] == name].sort_values("phase_bmax_d")
        if name == "2011fe g/V":
            ax.plot(sub["phase_bmax_d"], sub["abs_mag"], ls="--", lw=0.9, color="#666666", alpha=0.55, zorder=1)
        ax.plot(sub["phase_bmax_d"], sub["abs_mag"], ls="none", marker=st["marker"], ms=st["ms"],
                mfc="white", mec=st["color"], mew=1.0, alpha=st["alpha"], zorder=2)

    # Plot our THREE supernovae: ZTF rise/peak + bold Subaru HSC early stars!
    # --- SN 2023agm (magenta) ---
    c_agm = "#c51b8a"
    ax.plot(agm_ztf["phase_bmax_rest_d"], agm_ztf["abs_mag"], ls="none", marker="o", ms=5.0,
            mfc=c_agm, mec="#4a0033", mew=0.6, alpha=0.80, zorder=5)
    ax.errorbar(agm_hsc["phase_bmax_rest_d"], agm_hsc["abs_mag"], yerr=agm_hsc["mag_err"],
                fmt="*", ms=15, color=c_agm, mec="black", mew=1.0, ecolor="black", elinewidth=1.0,
                capsize=2.5, zorder=9)

    # --- SN 2021sve (electric blue / teal) ---
    c_sve = "#0072b2"
    sve_ztf_p = sve_ztf[(sve_ztf["phase_bmax"] >= -20) & (sve_ztf["phase_bmax"] <= 15)]
    ax.plot(sve_ztf_p["phase_bmax"], sve_ztf_p["abs_mag"], ls="none", marker="^", ms=5.5,
            mfc=c_sve, mec="#002b47", mew=0.6, alpha=0.85, zorder=5)
    sve_hsc_err = 1.0857362 / sve_hsc["snr"]
    ax.errorbar(sve_hsc["phase_bmax"], sve_hsc["abs_mag"], yerr=sve_hsc_err,
                fmt="*", ms=15.5, color="#00b4d8", mec="black", mew=1.0, ecolor="black", elinewidth=1.0,
                capsize=2.5, zorder=10)

    # --- SN 2021dlb (vermilion / orange-red) ---
    c_dlb = "#d95f02"
    dlb_ztf_p = dlb_ztf[(dlb_ztf["phase_bmax"] >= -20) & (dlb_ztf["phase_bmax"] <= 15)]
    ax.plot(dlb_ztf_p["phase_bmax"], dlb_ztf_p["abs_mag"], ls="none", marker="D", ms=4.8,
            mfc=c_dlb, mec="#5a2400", mew=0.6, alpha=0.85, zorder=5)
    dlb_hsc_err = 1.0857362 / dlb_hsc["snr"]
    ax.errorbar(dlb_hsc["phase_bmax"], dlb_hsc["abs_mag"], yerr=dlb_hsc_err,
                fmt="*", ms=16.5, color="#ff6b00", mec="black", mew=1.0, ecolor="black", elinewidth=1.0,
                capsize=2.5, zorder=11)

    # Clean callout annotations for the three early HSC detections
    agm_x0, agm_y0 = float(agm_hsc["phase_bmax_rest_d"].iloc[0]), float(agm_hsc["abs_mag"].iloc[0])
    sve_x0, sve_y0 = float(sve_hsc["phase_bmax"].iloc[0]), float(sve_hsc["abs_mag"].iloc[0])
    dlb_x0, dlb_y0 = float(dlb_hsc["phase_bmax"].iloc[0]), float(dlb_hsc["abs_mag"].iloc[0])

    ax.annotate(
        f"SN 2023agm (HSC-r2)\n4 nights ({agm_x0:.1f} to {float(agm_hsc['phase_bmax_rest_d'].iloc[-1]):.1f} d)\nM = {agm_y0:.2f} (12-sigma)",
        xy=(float(agm_hsc["phase_bmax_rest_d"].iloc[1]), float(agm_hsc["abs_mag"].iloc[1])), xytext=(-10.8, -15.4),
        fontsize=9.5, fontweight="bold", color="#8c0d62",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=c_agm, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=c_agm, lw=1.2, connectionstyle="arc3,rad=0.12"),
        zorder=12,
    )
    ax.annotate(
        f"SN 2021sve (HSC-g)\n{sve_x0:.1f} d, M = {sve_y0:.2f} -> {float(sve_hsc['abs_mag'].iloc[1]):.2f}\n(+0.53 mag rise in 3.1 h!)",
        xy=(sve_x0, sve_y0), xytext=(-9.6, -14.50),
        fontsize=9.5, fontweight="bold", color="#005587",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=c_sve, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=c_sve, lw=1.2, connectionstyle="arc3,rad=0.46"),
        zorder=12,
    )
    ax.annotate(
        f"SN 2021dlb (HSC-r2)\n{dlb_x0:.1f} d, M = {dlb_y0:.2f} (50-sigma)",
        xy=(dlb_x0, dlb_y0), xytext=(-12.6, -13.75),
        fontsize=9.5, fontweight="bold", color="#a64300",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=c_dlb, alpha=0.92),
        arrowprops=dict(arrowstyle="->", color=c_dlb, lw=1.2, connectionstyle="arc3,rad=-0.18"),
        zorder=12,
    )

    # Four deep upper-limit targets: downward triangles at the 5-sigma M_V limit.
    # No connecting lines: these are non-detections.
    for sn, st in UL_STYLE.items():
        if sn in DROP_LABELED_UL:
            continue
        sub = ul[ul["sn_id"] == sn]
        ax.plot(sub["phase_bmax_rest_d"], sub["M_V_lim5"], ls="none", marker="v", ms=11,
                mfc=st["color"], mec="black", mew=0.9, zorder=8)
        for _, x in sub.iterrows():
            # Keep the joj arrow tip above its callout box.
            tip = 0.40 if sn in ("2022joj", "2022lxq") else 0.62
            ax.annotate("", xy=(x["phase_bmax_rest_d"], x["M_V_lim5"] + tip),
                        xytext=(x["phase_bmax_rest_d"], x["M_V_lim5"] + 0.05),
                        arrowprops=dict(arrowstyle="-|>", color=st["color"], lw=1.4,
                                        mutation_scale=11), zorder=8)

    def ul_row(sn, i=0):
        return ul[ul["sn_id"] == sn].iloc[i]

    joj = ul_row("2022joj")
    lxq0, lxq1 = ul_row("2022lxq", 0), ul_row("2022lxq", 1)
    eqp = ul_row("2023eqp")
    jdk = ul_row("2023jdk")
    box = lambda col: dict(boxstyle="round,pad=0.28", fc="white", ec=col, alpha=0.92)
    arr = lambda col: dict(arrowstyle="->", color=col, lw=1.1)
    ax.annotate(
        f"SN 2022joj (HSC-g)\n{joj['phase_bmax_rest_d']:.1f} d, $M_V$ > {joj['M_V_lim5']:.2f}",
        xy=(joj["phase_bmax_rest_d"], joj["M_V_lim5"]), xytext=(-23.45, -10.02),
        fontsize=8.8, fontweight="bold", color=UL_STYLE["2022joj"]["color"],
        bbox=box(UL_STYLE["2022joj"]["color"]), arrowprops=arr(UL_STYLE["2022joj"]["color"]), zorder=12)
    ax.annotate(
        f"SN 2022lxq (HSC-g, 2 nights)\n{lxq0['phase_bmax_rest_d']:.1f} d, $M_V$ > {lxq0['M_V_lim5']:.2f}"
        f"\n{lxq1['phase_bmax_rest_d']:.1f} d, $M_V$ > {lxq1['M_V_lim5']:.2f}",
        xy=(lxq1["phase_bmax_rest_d"], lxq1["M_V_lim5"]), xytext=(-14.3, -9.95),
        fontsize=8.8, fontweight="bold", color=UL_STYLE["2022lxq"]["color"],
        bbox=box(UL_STYLE["2022lxq"]["color"]), arrowprops=arr(UL_STYLE["2022lxq"]["color"]), zorder=12)
    ax.annotate(
        f"SN 2023eqp (HSC-g)\n{eqp['phase_bmax_rest_d']:.1f} d, $M_V$ > {eqp['M_V_lim5']:.2f}",
        xy=(eqp["phase_bmax_rest_d"], eqp["M_V_lim5"] + 0.62), xytext=(-4.2, -10.35),
        fontsize=8.8, fontweight="bold", color=UL_STYLE["2023eqp"]["color"],
        bbox=box(UL_STYLE["2023eqp"]["color"]), arrowprops=arr(UL_STYLE["2023eqp"]["color"]), zorder=12)

    ax.set_xlim(-23.8, 15.0)
    ax.set_ylim(-9.8, -19.85)
    ax.set_xlabel("Rest-frame days since $B$-band maximum (SALT2)", fontsize=13.5)
    ax.set_ylabel("AB absolute magnitude (MW extinction corrected)", fontsize=13.5)
    ax.set_title(r"FINAL 2013/14–2026: Early Type Ia Detections and 5$\sigma$ Upper Limits vs. B-band Maximum",
                 fontsize=12.5, fontweight="bold", pad=10)

    # Right y-axis: Flux at 10 pc
    axr = ax.twinx()
    axr.set_yscale("log")
    y_lo, y_hi = ax.get_ylim()
    axr.set_ylim(JY_10PC * 10**(-0.4 * y_lo), JY_10PC * 10**(-0.4 * y_hi))
    axr.set_ylabel(r"Flux at 10 pc (erg s$^{-1}$ cm$^{-2}$ Hz$^{-1}$)", fontsize=13)
    axr.tick_params(direction="in", which="both")

    # Legend (two clean groups in lower right)
    handles = [
        Line2D([0], [0], marker="*", ls="none", ms=13, color=c_agm, mec="black", mew=0.9, label="SN 2023agm HSC-r2 (this work)"),
        Line2D([0], [0], marker="o", ls="none", ms=5.5, color=c_agm, mec="#4a0033", label="SN 2023agm ZTF g/r (forced PSF)"),
        Line2D([0], [0], marker="*", ls="none", ms=13, color="#00b4d8", mec="black", mew=0.9, label="SN 2021sve HSC-g (this work, 3.1 h rise)"),
        Line2D([0], [0], marker="^", ls="none", ms=6.0, color=c_sve, mec="#002b47", label="SN 2021sve ZTF g/r (ALeRCE)"),
        Line2D([0], [0], marker="*", ls="none", ms=13, color="#ff6b00", mec="black", mew=0.9, label="SN 2021dlb HSC-r2 (this work)"),
        Line2D([0], [0], marker="D", ls="none", ms=5.2, color=c_dlb, mec="#5a2400", label="SN 2021dlb ZTF g/r (ALeRCE)"),
        Line2D([0], [0], marker="s", ls="--", lw=0.9, ms=5, mfc="white", mec="#555555", color="#666666", label="SN 2011fe g/V (Ni+23)"),
        Line2D([0], [0], marker="o", ls="none", ms=5, mfc="white", mec="#6ba85a", label="SN 2018aoz UBVri (Ni+23)"),
        Line2D([0], [0], marker="o", ls="none", ms=5, mfc="white", mec="#b5b5b5", label="SN 2018oh K2 / 2017cbv V (Ni+23)"),
    ] + [
        Line2D([0], [0], marker="v", ls="none", ms=9, mfc=st["color"], mec="black", mew=0.8,
               label=st["label"] + " 5-sigma upper limit")
        for sn, st in UL_STYLE.items() if sn not in DROP_LABELED_UL
    ]
    ax.legend(handles=handles, loc="lower right", ncol=1, fontsize=8.8, frameon=True, framealpha=0.93, edgecolor="#cccccc")


    # Intermediate full-archive overlay: all reduced detections and 5-sigma limits.
    pts_path = RES / "intermediate_readout_points.csv"
    if pts_path.exists():
        pts = pd.read_csv(pts_path)
        pts = pts[pts["M_V"].notna() & pts["phase_bmax_rest_d"].notna()].copy()
        # Do not redraw the three highlighted HSC supernovae or the four labeled deep limits.
        skip = {"SN 2023agm", "SN 2021sve", "SN 2021dlb", "SN 2022joj", "SN 2022lxq", "SN 2023eqp", "SN 2023jdk"}
        pts = pts[~pts["iau_name"].isin(skip)]
        n_overlay_before = len(pts)
        is_proxy = ~pts["bmax_method"].astype(str).str.startswith("SALT2")
        # Final chart rules (Peter, 2026-12-28):
        # 1. Keep only 5-sigma upper limits fainter than M_V = -13 (below the dashed line).
        drop_shallow_ul = (pts["kind"] == "upper_limit") & ~(pts["M_V"] > -13.0)
        # 2. Drop proxy-phased (open-symbol) points of the non-strict detection classes.
        #    Strict early detections stay even when they use the proxy B-max (SN 2013bz).
        nonstrict = pts["kind"].isin(["near_miss", "brighter_detection", "pre_tfl_detection", "post_2d_detection"])
        drop_proxy = nonstrict & is_proxy
        print("dropped shallow upper limits", int(drop_shallow_ul.sum()),
              "| dropped proxy non-strict detections", int(drop_proxy.sum()))
        # 3. Drop every detection before estimated first light (the blue squares), Peter 2026-12-28.
        drop_pre_tfl = pts["kind"] == "pre_tfl_detection"
        print("dropped detections before estimated first light", int((drop_pre_tfl & ~(drop_shallow_ul | drop_proxy)).sum()))
        # 4. Drop the purple "Brighter pre-discovery / early detection" series entirely, Peter 2026-12-28.
        #    These are bright near-misses above the M_V = -13 goal, plus the dust-reddened SN 2021jag.
        drop_brighter = pts["kind"] == "brighter_detection"
        print("dropped brighter pre-discovery / early detections", int((drop_brighter & ~(drop_shallow_ul | drop_proxy | drop_pre_tfl)).sum()))
        pts = pts[~(drop_shallow_ul | drop_proxy | drop_pre_tfl | drop_brighter)].copy()
        styles = {
            "strict": dict(marker="*", s=160, c="#e31a1c", label="Strict early detection (age < 2 d, M_V > -13)"),
            "near_miss": dict(marker="o", s=42, c="#ff7f00", label="Near-miss early detection (age < 2 d, M_V near -13)"),
            "pre_tfl_detection": dict(marker="s", s=24, c="#1f78b4", label="Detection before estimated first light"),
            "post_2d_detection": dict(marker="D", s=24, c="#b15928", label="Detection after age 2 d"),
            "upper_limit": dict(marker="v", s=28, c="#4d4d4d", label="5-sigma upper limit"),
        }
        for kind, st in styles.items():
            sub = pts[pts["kind"] == kind]
            if sub.empty:
                continue
            salt = sub[sub["bmax_method"].astype(str).str.startswith("SALT2")]
            prox = sub[~sub["bmax_method"].astype(str).str.startswith("SALT2")]
            if len(salt):
                ax.scatter(salt["phase_bmax_rest_d"], salt["M_V"], marker=st["marker"], s=st["s"],
                           c=st["c"], edgecolors="black", linewidths=0.35, alpha=0.78, zorder=6)
            if len(prox):
                ax.scatter(prox["phase_bmax_rest_d"], prox["M_V"], marker=st["marker"], s=st["s"],
                           facecolors="none", edgecolors=st["c"], linewidths=0.9, alpha=0.85, zorder=6)
            if kind == "upper_limit":
                for _, x in sub.iterrows():
                    ax.annotate("", xy=(x["phase_bmax_rest_d"], x["M_V"] + 0.38),
                                xytext=(x["phase_bmax_rest_d"], x["M_V"] + 0.04),
                                arrowprops=dict(arrowstyle="-|>", color="#4d4d4d", lw=0.6, mutation_scale=6),
                                zorder=5)
        # Label the three new strict DECam detections.
        # Spread the three new DECam strict labels apart, each with a clear leader line.
        strict_label_pos = {
            "SN 2021kvm": (-3.6, -12.45),
            "SN 2022tvz": (-3.6, -11.92),
            "SN 2013bz": (-3.6, -11.39),
        }
        for name, (tx, ty) in strict_label_pos.items():
            sub = pts[(pts["iau_name"] == name) & (pts["kind"] == "strict")]
            if sub.empty:
                continue
            x = sub.iloc[0]
            ax.annotate(
                f"{name}\n{x['phase_bmax_rest_d']:.1f} d, $M_V$={x['M_V']:.2f}",
                xy=(x["phase_bmax_rest_d"], x["M_V"]),
                xytext=(tx, ty), ha="center", va="center",
                fontsize=7.8, fontweight="bold", color="#a50f15",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#a50f15", alpha=0.92),
                arrowprops=dict(arrowstyle="->", color="#a50f15", lw=0.9, shrinkB=4),
                zorder=13,
            )
        extra = []
        for kind, st in styles.items():
            if (pts["kind"] == kind).any():
                extra.append(Line2D([0], [0], marker=st["marker"], ls="none", ms=8 if kind == "strict" else 6,
                                    color=st["c"], markeredgecolor="black", label=st["label"]))
        if (~pts["bmax_method"].astype(str).str.startswith("SALT2")).any():
            extra.append(Line2D([0], [0], marker="o", ls="none", ms=6, markerfacecolor="none",
                                markeredgecolor="#333333", label="Open symbol: B-max from t_fl + 18.5 d proxy"))
        old_leg = ax.get_legend()
        handles = list(old_leg.legend_handles) if old_leg is not None else []
        ax.legend(handles=handles + extra, loc="lower right", ncol=1, fontsize=7.4,
                  frameon=True, framealpha=0.93, edgecolor="#cccccc")
        print("overlay points", len(pts), "of", n_overlay_before, pts["kind"].value_counts().to_dict())
        print("overlay proxy points kept", int((~pts["bmax_method"].astype(str).str.startswith("SALT2")).sum()),
              pts[~pts["bmax_method"].astype(str).str.startswith("SALT2")]["kind"].value_counts().to_dict())
        xl = ax.get_xlim()
        inwin = pts[(pts["phase_bmax_rest_d"] >= xl[0]) & (pts["phase_bmax_rest_d"] <= xl[1])]
        print("overlay points inside full x-range", len(inwin), inwin["kind"].value_counts().to_dict())

    fig.tight_layout()
    # Full-range chart
    full_title = ax.get_title()
    full_xlim = ax.get_xlim()
    out_png = PLOTS / "headline_bmax_three_sne_2020_2026.png"
    out_pdf = PLOTS / "headline_bmax_three_sne_2020_2026.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    print(f"Saved {out_png} and {out_pdf}")

    # Zoom chart: early-rise window only, rest-frame -20 to -13 d from B-max
    ZLO, ZHI = -20.0, -13.0
    # Hide any text/annotation whose anchor x falls outside the zoom window, so
    # bbox_inches="tight" does not pad in huge whitespace for off-window labels.
    hidden = []
    for txt in list(ax.texts):
        try:
            tx = txt.get_position()[0]
        except Exception:
            continue
        if tx < ZLO - 0.3 or tx > ZHI + 0.3:
            if txt.get_visible():
                hidden.append(txt)
                txt.set_visible(False)
    # Zoom-only label positions (inside the -20 to -13 d window), chosen in open areas.
    zoom_pos = {
        "SN 2021kvm": (-19.05, -10.55),
        "SN 2022tvz": (-17.35, -10.55),
        "SN 2013bz": (-16.05, -10.55),
        "SN 2023eqp": (-14.05, -10.55),
    }
    for txt in ax.texts:
        t = txt.get_text()
        for key, (zx, zy) in zoom_pos.items():
            if t.startswith(key):
                txt.set_position((zx, zy))
                if not txt.get_visible():
                    txt.set_visible(True)
                    if txt in hidden:
                        hidden.remove(txt)
    # Move the legend below the zoom axes so it covers no point and no callout.
    leg = ax.get_legend()
    if leg is not None:
        leg.set_loc("upper center")
        leg.set_bbox_to_anchor((0.5, -0.13))
        handles_z = list(leg.legend_handles)
        leg.remove()
        ax.legend(handles=handles_z, loc="upper center", bbox_to_anchor=(0.5, -0.13),
                  ncol=4, fontsize=7.4, frameon=True, framealpha=0.93, edgecolor="#cccccc")
    ax.set_xlim(ZLO, ZHI)
    ax.set_title(full_title + "  (early-rise zoom: -20 to -13 d)",
                 fontsize=11.5, fontweight="bold", pad=10)
    fig.tight_layout()
    zoom_png = PLOTS / "headline_bmax_three_sne_2020_2026_zoom_m20_m13.png"
    zoom_pdf = PLOTS / "headline_bmax_three_sne_2020_2026_zoom_m20_m13.pdf"
    fig.savefig(zoom_png, dpi=300, bbox_inches="tight")
    fig.savefig(zoom_pdf, bbox_inches="tight")
    print(f"Saved {zoom_png} and {zoom_pdf}")

    # Restore full range and label visibility before closing
    for txt in hidden:
        txt.set_visible(True)
    ax.set_xlim(full_xlim)
    ax.set_title(full_title, fontsize=13.5, fontweight="bold", pad=10)
    plt.close(fig)


if __name__ == "__main__":
    main()
