#!/usr/bin/env python3
"""Publication-grade B-band maximum headline chart (FINAL 2013/14-2026).

Per-supernova color & multi-telescope dotted light-curve track design (Peter, 2026-12-28):
- Every supernova with multiple epochs across public telescopes (DECam, Subaru HSC,
  ZTF ALeRCE/forced PSF, Pan-STARRS1/OAC) gets its own distinct color and a dotted
  light-curve track connecting its points in time order.
- Supernovae that have ONLY a single non-detection 5-sigma upper limit stay neutral gray
  (gray downward triangle, no unique color, no dotted line).
- Marker shape encodes point type:
    * = strict early detection (age < 2 d, M_V > -13) or highlighted HSC early detection
    v = 5-sigma upper limit (fainter than M_V = -13)
    D = detection after age 2 d
    o = multi-telescope follow-up photometry (ZTF, DECam, PS1/OAC)
    open symbol = B-max from t_fl + 18.5 d proxy
- Ni et al. (2023) benchmark curves (SN 2011fe, SN 2018aoz, SN 2018oh / 2017cbv) are
  rendered in light neutral gray so they do not compete with per-SN colors.
- Emits both the full-range chart and the -20 to -13 d early-rise zoom (PNG + PDF).
"""
import json
import colorsys
import warnings
warnings.filterwarnings("ignore")
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from astropy.table import Table
import sncosmo

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOTS = RES / "plots"
DIG = PLOTS / "digitize"

JY_10PC = 3631.0 * 1e-23  # erg s^-1 cm^-2 Hz^-1 at 10 pc

# Curated high-contrast colors for the 11 featured supernovae
FEATURED_COLORS = {
    "SN 2023agm": "#c51b8a",  # deep magenta (HSC early)
    "SN 2021sve": "#0072b2",  # strong blue (HSC early)
    "SN 2021dlb": "#e66101",  # vermilion orange (HSC early)
    "SN 2021kvm": "#d7191c",  # bright crimson (DECam strict)
    "SN 2022tvz": "#008837",  # emerald green (DECam strict)
    "SN 2013bz":  "#7b3294",  # royal purple (DECam strict)
    "SN 2021qvv": "#00a087",  # bright teal (ZTF strict)
    "SN 2026afco": "#a50026", # dark ruby (ZTF strict)
    "SN 2022joj": "#238b45",  # forest green (HSC deep UL)
    "SN 2022lxq": "#54278f",  # deep indigo (HSC deep UL, 2 nights)
    "SN 2023eqp": "#8c510a",  # rich brown (HSC deep UL)
}


def build_color_map(sn_names):
    """Assign a unique, well-spread color to every multi-point SN."""
    cmap = dict(FEATURED_COLORS)
    remaining = [n for n in sorted(sn_names) if n not in cmap]
    if not remaining:
        return cmap

    # Gather qualitative candidate colors from tab20, tab20b, tab20c, filtering out
    # colors that are too pale (luminance > 0.78) or too gray (saturation < 0.25)
    # or too close to any already-assigned featured color.
    def rgb_dist(c1, c2):
        r1, g1, b1 = mcolors.to_rgb(c1)
        r2, g2, b2 = mcolors.to_rgb(c2)
        return np.sqrt((r1 - r2) ** 2 + (g1 - g2) ** 2 + (b1 - b2) ** 2)

    pool = []
    for name in ("tab20", "tab20b", "tab20c"):
        cm = plt.get_cmap(name)
        for i in range(cm.N):
            hex_c = mcolors.to_hex(cm(i))
            r, g, b = mcolors.to_rgb(hex_c)
            h, l, s = colorsys.rgb_to_hls(r, g, b)
            if l > 0.76 or l < 0.18 or s < 0.28:
                continue
            pool.append(hex_c)

    # Supplement with evenly-spaced HSL colors if needed
    for i in range(36):
        h = (i / 36.0 + 0.03) % 1.0
        l = 0.42 if (i % 2 == 0) else 0.56
        s = 0.72 if (i % 3 != 0) else 0.55
        r, g, b = colorsys.hls_to_rgb(h, l, s)
        pool.append(mcolors.to_hex((r, g, b)))

    used = list(cmap.values())
    chosen = []
    # Greedily pick maximally separated colors from pool
    for _ in remaining:
        best_c = None
        best_d = -1.0
        for cand in pool:
            d = min(rgb_dist(cand, u) for u in used)
            if d > best_d:
                best_d = d
                best_c = cand
        chosen.append(best_c)
        used.append(best_c)

    for sn, col in zip(remaining, chosen):
        cmap[sn] = col
    return cmap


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
        "name": name, "z": z, "n_ztf_points": int(len(sel)),
        "mjd_bmax": mjd_bmax, "mjd_bmax_err": bmax_err,
        "salt2_t0": t0, "x1": salt["x1"], "c": salt["c"],
        "chi2": float(fres.chisq), "ndof": int(fres.ndof),
    }
    print(f"[{name}] SALT2 B-max = MJD {mjd_bmax:.2f} +/- {bmax_err:.2f} (n={len(sel)}, chi2/ndof={chi2_red:.2f})")
    return info


EXT_COEFF = {"HSC-g": 3.237, "HSC-r2": 2.176, "HSC-z": 1.217}
DROP_LABELED_UL = {"2023jdk"}


def load_upper_limits():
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
    # 1. Load SN 2023agm, SN 2021sve, SN 2021dlb
    agm_fit = json.loads((PLOTS / "SN_2023agm_bmax_fit.json").read_text())
    agm_df = pd.read_csv(PLOTS / "SN_2023agm_photometry_assembled.csv")
    agm_hsc = agm_df[(agm_df["source"] == "Subaru HSC") & (agm_df["detection"] == True)].copy()
    agm_ztf = agm_df[(agm_df["source"] == "ZTF") & (agm_df["detection"] == True) & (~agm_df["note"].str.contains("shallow", na=False))].copy()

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

    ul, ul_fits = load_upper_limits()

    # Load multi-telescope overlay photometry gathered by gather_headline_multitel.py
    mt = pd.read_csv(PLOTS / "headline_multitel_photometry.csv")

    # Classify overlay SNe into multi-point (colored + dotted track) vs single-point UL (stay gray)
    single_ul_sne = set()
    multi_sne = set(["SN 2023agm", "SN 2021sve", "SN 2021dlb", "SN 2022joj", "SN 2022lxq", "SN 2023eqp"])
    for name, grp in mt.groupby("iau_name"):
        if name in multi_sne:
            continue
        kinds = set(grp["kind"].unique())
        if len(grp) == 1 and kinds == {"upper_limit"}:
            single_ul_sne.add(name)
        else:
            multi_sne.add(name)

    color_map = build_color_map(multi_sne)
    print(f"Individually colored multi-point SNe: {len(multi_sne)}")
    print(f"Single-point gray upper-limit SNe: {len(single_ul_sne)}")

    # Save color map for reproducibility
    (PLOTS / "headline_bmax_color_map.json").write_text(
        json.dumps({"colored_sne": {k: color_map[k] for k in sorted(multi_sne)},
                    "single_point_gray_ul_sne": sorted(single_ul_sne)}, indent=2) + "\n"
    )

    # 3. Load Ni et al. (2023) digitized comparison curves (neutral light gray background)
    main_comp = pd.read_csv(DIG / "ni2023_digitized_main_clean.csv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 12.0,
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

    fig, ax = plt.subplots(figsize=(12.2, 8.2), dpi=300)

    # M_V = -13 mission threshold line
    ax.axhline(-13.0, color="#333333", ls="--", lw=1.25, alpha=0.85, zorder=2)
    ax.text(2.4, -13.30, r"Search threshold ($M_V = -13$)", ha="right", va="top",
            fontsize=10.2, color="#333333", style="italic")

    # Ni et al. 2023 benchmark curves in light neutral gray so per-SN colors stand out
    COMP_STYLE = {
        "2018aoz U": dict(color="#bbbbbb", marker="o", alpha=0.35, ms=3.8),
        "2018aoz B": dict(color="#b5b5b5", marker="o", alpha=0.35, ms=3.8),
        "2018aoz V": dict(color="#aeaeae", marker="o", alpha=0.38, ms=3.8),
        "2018aoz r": dict(color="#b5b5b5", marker="o", alpha=0.35, ms=3.8),
        "2018aoz i": dict(color="#bbbbbb", marker="o", alpha=0.35, ms=3.8),
        "2011fe g/V": dict(color="#888888", marker="s", alpha=0.50, ms=4.2),
        "2018oh K2": dict(color="#c0c0c0", marker="o", alpha=0.40, ms=3.6),
        "2017cbv V": dict(color="#999999", marker="D", alpha=0.42, ms=4.0),
    }
    for name, st in COMP_STYLE.items():
        sub = main_comp[main_comp["series"] == name].sort_values("phase_bmax_d")
        if name == "2011fe g/V":
            ax.plot(sub["phase_bmax_d"], sub["abs_mag"], ls="--", lw=0.9, color="#888888", alpha=0.48, zorder=1)
        ax.plot(sub["phase_bmax_d"], sub["abs_mag"], ls="none", marker=st["marker"], ms=st["ms"],
                mfc="white", mec=st["color"], mew=0.85, alpha=st["alpha"], zorder=1)

    # Helper to draw a dotted track for sorted (phase, abs_mag)
    def draw_dotted_track(phases, mags, col, featured=False):
        if len(phases) < 2:
            return
        order = np.argsort(phases)
        ax.plot(np.asarray(phases)[order], np.asarray(mags)[order],
                ls=":", lw=1.45 if featured else 0.95,
                color=col, alpha=0.88 if featured else 0.58,
                zorder=4 if featured else 3)

    # --- Plot the 3 highlighted HSC early SNe (with dotted tracks across HSC + ZTF) ---
    # SN 2023agm
    c_agm = color_map["SN 2023agm"]
    agm_ztf_p = agm_ztf[(agm_ztf["phase_bmax_rest_d"] >= -23.8) & (agm_ztf["phase_bmax_rest_d"] <= 15.0)]
    draw_dotted_track(
        np.concatenate([agm_hsc["phase_bmax_rest_d"].values, agm_ztf_p["phase_bmax_rest_d"].values]),
        np.concatenate([agm_hsc["abs_mag"].values, agm_ztf_p["abs_mag"].values]),
        c_agm, featured=True
    )
    ax.plot(agm_ztf_p["phase_bmax_rest_d"], agm_ztf_p["abs_mag"], ls="none", marker="o", ms=4.8,
            mfc=c_agm, mec="black", mew=0.45, alpha=0.85, zorder=6)
    ax.errorbar(agm_hsc["phase_bmax_rest_d"], agm_hsc["abs_mag"], yerr=agm_hsc["mag_err"],
                fmt="*", ms=14.5, color=c_agm, mec="black", mew=0.95, ecolor="black", elinewidth=0.9,
                capsize=2.2, zorder=10)

    # SN 2021sve
    c_sve = color_map["SN 2021sve"]
    sve_ztf_p = sve_ztf[(sve_ztf["phase_bmax"] >= -23.8) & (sve_ztf["phase_bmax"] <= 15.0)]
    draw_dotted_track(
        np.concatenate([sve_hsc["phase_bmax"].values, sve_ztf_p["phase_bmax"].values]),
        np.concatenate([sve_hsc["abs_mag"].values, sve_ztf_p["abs_mag"].values]),
        c_sve, featured=True
    )
    ax.plot(sve_ztf_p["phase_bmax"], sve_ztf_p["abs_mag"], ls="none", marker="o", ms=4.8,
            mfc=c_sve, mec="black", mew=0.45, alpha=0.85, zorder=6)
    sve_hsc_err = 1.0857362 / sve_hsc["snr"]
    ax.errorbar(sve_hsc["phase_bmax"], sve_hsc["abs_mag"], yerr=sve_hsc_err,
                fmt="*", ms=15.0, color=c_sve, mec="black", mew=0.95, ecolor="black", elinewidth=0.9,
                capsize=2.2, zorder=10)

    # SN 2021dlb
    c_dlb = color_map["SN 2021dlb"]
    dlb_ztf_p = dlb_ztf[(dlb_ztf["phase_bmax"] >= -23.8) & (dlb_ztf["phase_bmax"] <= 15.0)]
    draw_dotted_track(
        np.concatenate([dlb_hsc["phase_bmax"].values, dlb_ztf_p["phase_bmax"].values]),
        np.concatenate([dlb_hsc["abs_mag"].values, dlb_ztf_p["abs_mag"].values]),
        c_dlb, featured=True
    )
    ax.plot(dlb_ztf_p["phase_bmax"], dlb_ztf_p["abs_mag"], ls="none", marker="o", ms=4.8,
            mfc=c_dlb, mec="black", mew=0.45, alpha=0.85, zorder=6)
    dlb_hsc_err = 1.0857362 / dlb_hsc["snr"]
    ax.errorbar(dlb_hsc["phase_bmax"], dlb_hsc["abs_mag"], yerr=dlb_hsc_err,
                fmt="*", ms=15.5, color=c_dlb, mec="black", mew=0.95, ecolor="black", elinewidth=0.9,
                capsize=2.2, zorder=11)

    # --- Plot the 3 labeled deep HSC upper-limit targets (colored + dotted track to their ZTF LC) ---
    for sn_id, iau_name in [("2022joj", "SN 2022joj"), ("2022lxq", "SN 2022lxq"), ("2023eqp", "SN 2023eqp")]:
        col = color_map[iau_name]
        sub_ul = ul[ul["sn_id"] == sn_id]
        sub_lc = mt[(mt["iau_name"] == iau_name) & (mt["kind"] == "lc_det")]
        all_ph = np.concatenate([sub_ul["phase_bmax_rest_d"].values, sub_lc["phase_bmax_rest_d"].values])
        all_mg = np.concatenate([sub_ul["M_V_lim5"].values, sub_lc["abs_mag"].values])
        draw_dotted_track(all_ph, all_mg, col, featured=True)
        if not sub_lc.empty:
            ax.plot(sub_lc["phase_bmax_rest_d"], sub_lc["abs_mag"], ls="none", marker="o", ms=4.2,
                    mfc=col, mec="black", mew=0.4, alpha=0.82, zorder=6)
        ax.plot(sub_ul["phase_bmax_rest_d"], sub_ul["M_V_lim5"], ls="none", marker="v", ms=10.5,
                mfc=col, mec="black", mew=0.85, zorder=9)
        for _, x in sub_ul.iterrows():
            tip = 0.40 if sn_id in ("2022joj", "2022lxq") else 0.58
            ax.annotate("", xy=(x["phase_bmax_rest_d"], x["M_V_lim5"] + tip),
                        xytext=(x["phase_bmax_rest_d"], x["M_V_lim5"] + 0.05),
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=1.35, mutation_scale=10), zorder=8)

    # --- Plot all remaining overlay SNe from headline_multitel_photometry.csv ---
    # 1) Single-point non-detection upper-limit SNe -> STAY GRAY, no dotted line
    gray_col = "#595959"
    for iau_name in sorted(single_ul_sne):
        grp = mt[mt["iau_name"] == iau_name]
        for _, x in grp.iterrows():
            is_p = bool(x["is_proxy"])
            ax.scatter([x["phase_bmax_rest_d"]], [x["abs_mag"]], marker="v", s=34,
                       facecolors="none" if is_p else gray_col,
                       edgecolors=gray_col if is_p else "black",
                       linewidths=0.9 if is_p else 0.4, alpha=0.78, zorder=5)
            ax.annotate("", xy=(x["phase_bmax_rest_d"], x["abs_mag"] + 0.36),
                        xytext=(x["phase_bmax_rest_d"], x["abs_mag"] + 0.04),
                        arrowprops=dict(arrowstyle="-|>", color=gray_col, lw=0.65, mutation_scale=6),
                        zorder=4)

    # 2) Multi-point overlay SNe -> INDIVIDUAL COLOR + DOTTED LIGHT-CURVE TRACK
    already_plotted = {"SN 2023agm", "SN 2021sve", "SN 2021dlb", "SN 2022joj", "SN 2022lxq", "SN 2023eqp"}
    for iau_name in sorted(multi_sne - already_plotted):
        grp = mt[mt["iau_name"] == iau_name].sort_values("phase_bmax_rest_d")
        if grp.empty:
            continue
        col = color_map[iau_name]
        is_feat = iau_name in FEATURED_COLORS
        draw_dotted_track(grp["phase_bmax_rest_d"].values, grp["abs_mag"].values, col, featured=is_feat)
        for _, x in grp.iterrows():
            kind = x["kind"]
            is_p = bool(x["is_proxy"])
            ph, mg = float(x["phase_bmax_rest_d"]), float(x["abs_mag"])
            if kind == "strict":
                ax.scatter([ph], [mg], marker="*", s=210,
                           facecolors="white" if is_p else col,
                           edgecolors=col if is_p else "black",
                           linewidths=1.35 if is_p else 0.75, alpha=0.96, zorder=11)
            elif kind == "post_2d_detection":
                ax.scatter([ph], [mg], marker="D", s=46,
                           facecolors="white" if is_p else col,
                           edgecolors=col if is_p else "black",
                           linewidths=1.0 if is_p else 0.55, alpha=0.90, zorder=8)
            elif kind == "upper_limit":
                ax.scatter([ph], [mg], marker="v", s=44,
                           facecolors="white" if is_p else col,
                           edgecolors=col if is_p else "black",
                           linewidths=1.0 if is_p else 0.50, alpha=0.88, zorder=7)
                ax.annotate("", xy=(ph, mg + 0.38), xytext=(ph, mg + 0.04),
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=0.85, mutation_scale=7),
                            zorder=6)
            else:  # lc_det (follow-up photometry from ZTF, DECam, PS1/OAC)
                ax.scatter([ph], [mg], marker="o", s=22 if is_feat else 13,
                           facecolors="white" if is_p else col,
                           edgecolors=col if is_p else "black",
                           linewidths=0.75 if is_p else 0.30,
                           alpha=0.85 if is_feat else 0.68, zorder=6 if is_feat else 5)

    # --- Clean callout annotations for the 11 featured supernovae (in each SN's own color) ---
    box = lambda col: dict(boxstyle="round,pad=0.25", fc="white", ec=col, alpha=0.93, lw=1.0)
    arr = lambda col, rad=0.0: dict(arrowstyle="->", color=col, lw=1.1, connectionstyle=f"arc3,rad={rad}", shrinkB=4)

    agm_x0, agm_y0 = float(agm_hsc["phase_bmax_rest_d"].iloc[0]), float(agm_hsc["abs_mag"].iloc[0])
    sve_x0, sve_y0 = float(sve_hsc["phase_bmax"].iloc[0]), float(sve_hsc["abs_mag"].iloc[0])
    dlb_x0, dlb_y0 = float(dlb_hsc["phase_bmax"].iloc[0]), float(dlb_hsc["abs_mag"].iloc[0])

    ax.annotate(
        f"SN 2023agm (HSC-r2)\n4 nights ({agm_x0:.1f} to {float(agm_hsc['phase_bmax_rest_d'].iloc[-1]):.1f} d), M={agm_y0:.2f}",
        xy=(float(agm_hsc["phase_bmax_rest_d"].iloc[1]), float(agm_hsc["abs_mag"].iloc[1])),
        xytext=(-10.2, -15.35), fontsize=8.4, fontweight="bold", color=c_agm,
        bbox=box(c_agm), arrowprops=arr(c_agm, 0.12), zorder=13
    )
    ax.annotate(
        f"SN 2021sve (HSC-g)\n{sve_x0:.1f} d, +0.53 mag in 3.1 h",
        xy=(sve_x0, sve_y0), xytext=(-9.5, -14.45),
        fontsize=8.4, fontweight="bold", color=c_sve,
        bbox=box(c_sve), arrowprops=arr(c_sve, 0.35), zorder=13
    )
    ax.annotate(
        f"SN 2021dlb (HSC-r2)\n{dlb_x0:.1f} d, M={dlb_y0:.2f}",
        xy=(dlb_x0, dlb_y0), xytext=(-11.5, -13.65),
        fontsize=8.4, fontweight="bold", color=c_dlb,
        bbox=box(c_dlb), arrowprops=arr(c_dlb, -0.15), zorder=13
    )

    def ul_row(sn, i=0):
        return ul[ul["sn_id"] == sn].iloc[i]
    joj = ul_row("2022joj")
    lxq0, lxq1 = ul_row("2022lxq", 0), ul_row("2022lxq", 1)
    eqp = ul_row("2023eqp")

    ax.annotate(
        f"SN 2022joj (HSC-g)\n{joj['phase_bmax_rest_d']:.1f} d, $M_V$ > {joj['M_V_lim5']:.2f}",
        xy=(joj["phase_bmax_rest_d"], joj["M_V_lim5"]), xytext=(-23.45, -10.05),
        fontsize=8.0, fontweight="bold", color=color_map["SN 2022joj"],
        bbox=box(color_map["SN 2022joj"]), arrowprops=arr(color_map["SN 2022joj"]), zorder=13
    )
    ax.annotate(
        f"SN 2022lxq (HSC-g, 2 nights)\n{lxq0['phase_bmax_rest_d']:.1f} d ({lxq0['M_V_lim5']:.2f}), {lxq1['phase_bmax_rest_d']:.1f} d ({lxq1['M_V_lim5']:.2f})",
        xy=(lxq1["phase_bmax_rest_d"], lxq1["M_V_lim5"]), xytext=(-13.7, -9.98),
        fontsize=7.8, fontweight="bold", color=color_map["SN 2022lxq"],
        bbox=box(color_map["SN 2022lxq"]), arrowprops=arr(color_map["SN 2022lxq"]), zorder=13
    )
    ax.annotate(
        f"SN 2023eqp (HSC-g)\n{eqp['phase_bmax_rest_d']:.1f} d, $M_V$ > {eqp['M_V_lim5']:.2f}",
        xy=(eqp["phase_bmax_rest_d"], eqp["M_V_lim5"] + 0.52), xytext=(-5.2, -10.35),
        fontsize=8.0, fontweight="bold", color=color_map["SN 2023eqp"],
        bbox=box(color_map["SN 2023eqp"]), arrowprops=arr(color_map["SN 2023eqp"]), zorder=13
    )

    # Label all 5 strict early detections cleanly in their own colors
    strict_label_pos = {
        "SN 2021kvm":  (-3.8, -12.68),
        "SN 2026afco": (-3.8, -12.15),
        "SN 2022tvz":  (-3.8, -11.62),
        "SN 2013bz":   (-3.8, -11.09),
        "SN 2021qvv":  (-9.6, -11.12),
    }
    for name, (tx, ty) in strict_label_pos.items():
        sub = mt[(mt["iau_name"] == name) & (mt["kind"] == "strict")]
        if sub.empty:
            continue
        x = sub.iloc[0]
        col = color_map[name]
        ax.annotate(
            f"{name} ({x['telescope']})\n{x['phase_bmax_rest_d']:.1f} d, $M_V$={x['abs_mag']:.2f}",
            xy=(x["phase_bmax_rest_d"], x["abs_mag"]),
            xytext=(tx, ty), ha="center", va="center",
            fontsize=7.6, fontweight="bold", color=col,
            bbox=box(col), arrowprops=arr(col), zorder=13
        )

    ax.set_xlim(-23.8, 15.0)
    ax.set_ylim(-9.8, -19.85)
    ax.set_xlabel("Rest-frame days since $B$-band maximum (SALT2)", fontsize=13.0)
    ax.set_ylabel("AB absolute magnitude (MW extinction corrected)", fontsize=13.0)
    ax.set_title(r"FINAL 2013/14–2026: Early Type Ia Detections and 5$\sigma$ Upper Limits vs. B-band Maximum",
                 fontsize=12.5, fontweight="bold", pad=10)

    # Right y-axis: Flux at 10 pc
    axr = ax.twinx()
    axr.set_yscale("log")
    y_lo, y_hi = ax.get_ylim()
    axr.set_ylim(JY_10PC * 10**(-0.4 * y_lo), JY_10PC * 10**(-0.4 * y_hi))
    axr.set_ylabel(r"Flux at 10 pc (erg s$^{-1}$ cm$^{-2}$ Hz$^{-1}$)", fontsize=12.5)
    axr.tick_params(direction="in", which="both")

    # Compact shape-key legend inside lower right (clear of points)
    shape_handles = [
        Line2D([0], [0], marker="*", ls="none", ms=12, color="#333333", mec="black", mew=0.8,
               label="Strict early (< 2 d, $M_V$ > -13) or HSC early detection"),
        Line2D([0], [0], marker="v", ls="none", ms=8, color="#333333", mec="black", mew=0.7,
               label="5-sigma upper limit (colored = multi-epoch SN)"),
        Line2D([0], [0], marker="v", ls="none", ms=7, color=gray_col, mec="black", mew=0.5,
               label=f"Single-point 5-sigma upper limit ({len(single_ul_sne)} SNe, no track)"),
        Line2D([0], [0], marker="D", ls="none", ms=6.5, color="#333333", mec="black", mew=0.6,
               label="Detection after age 2 d"),
        Line2D([0], [0], marker="o", ls=":", lw=1.3, ms=5, color="#333333", mec="black", mew=0.4,
               label="Multi-telescope follow-up & dotted per-SN track"),
        Line2D([0], [0], marker="o", ls="none", ms=6, mfc="white", mec="#333333", mew=1.0,
               label="Open symbol: B-max from $t_{fl}$ + 18.5 d proxy"),
        Line2D([0], [0], marker="s", ls="--", lw=0.9, ms=4.5, mfc="white", mec="#888888", color="#888888",
               label="Ni+23 benchmarks (2011fe, 2018aoz, 2018oh/17cbv)"),
    ]
    shape_leg = ax.legend(handles=shape_handles, loc="lower right", ncol=1, fontsize=7.6,
                          frameon=True, framealpha=0.94, edgecolor="#bbbbbb",
                          title="Marker Shape & Reference Key", title_fontsize=8.0)
    ax.add_artist(shape_leg)

    # Full per-SN color key below the axes (7 columns, zero overlap with data)
    ordered_colored = [n for n in FEATURED_COLORS if n in multi_sne] + sorted(multi_sne - set(FEATURED_COLORS))
    sn_handles = [
        Line2D([0], [0], color=color_map[n], ls=":", lw=1.8, marker="o", ms=4.2,
               mfc=color_map[n], mec="black", mew=0.35, label=n)
        for n in ordered_colored
    ]
    color_leg = fig.legend(handles=sn_handles, loc="upper center", bbox_to_anchor=(0.5, 0.015),
                           ncol=7, fontsize=7.3, frameon=True, framealpha=0.95, edgecolor="#cccccc",
                           title=f"Per-Supernova Color Key ({len(ordered_colored)} multi-epoch SNe with dotted light-curve tracks; DECam, HSC, ZTF, PS1/OAC)",
                           title_fontsize=8.2, handlelength=2.2, columnspacing=1.0)

    fig.tight_layout()
    full_title = ax.get_title()
    full_xlim = ax.get_xlim()
    out_png = PLOTS / "headline_bmax_three_sne_2020_2026.png"
    out_pdf = PLOTS / "headline_bmax_three_sne_2020_2026.pdf"
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_pdf, bbox_inches="tight")
    print(f"Saved {out_png} and {out_pdf}")

    # --- Zoom chart: rest-frame -20 to -13 d from B-max ---
    ZLO, ZHI = -20.0, -13.0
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

    # Zoom-only callout positions inside [-20, -13] in open areas
    zoom_pos = {
        "SN 2021kvm":  (-19.05, -10.55),
        "SN 2026afco": (-18.10, -11.20),
        "SN 2022tvz":  (-17.15, -10.45),
        "SN 2013bz":   (-15.70, -10.55),
        "SN 2023eqp":  (-14.20, -10.45),
        "SN 2021qvv":  (-13.75, -11.15),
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

    # Identify which colored SNe actually have points inside [-20, -13]
    zoom_sne = set(["SN 2023agm", "SN 2021sve", "SN 2021dlb", "SN 2023eqp"])
    for name in multi_sne:
        sub = mt[(mt["iau_name"] == name) & (mt["phase_bmax_rest_d"] >= ZLO) & (mt["phase_bmax_rest_d"] <= ZHI)]
        if not sub.empty:
            zoom_sne.add(name)
    ordered_zoom = [n for n in ordered_colored if n in zoom_sne]

    # Remove inside shape legend & full color legend; place both cleanly below zoom axes
    shape_leg.remove()
    color_leg.remove()
    zoom_shape_leg = ax.legend(handles=shape_handles, loc="upper center", bbox_to_anchor=(0.5, -0.11),
                               ncol=2, fontsize=7.6, frameon=True, framealpha=0.94, edgecolor="#bbbbbb")
    ax.add_artist(zoom_shape_leg)
    zoom_sn_handles = [
        Line2D([0], [0], color=color_map[n], ls=":", lw=1.8, marker="o", ms=4.2,
               mfc=color_map[n], mec="black", mew=0.35, label=n)
        for n in ordered_zoom
    ]
    fig.legend(handles=zoom_sn_handles, loc="upper center", bbox_to_anchor=(0.5, -0.165),
               ncol=7, fontsize=7.3, frameon=True, framealpha=0.95, edgecolor="#cccccc",
               title=f"Per-Supernova Color Key ({len(ordered_zoom)} colored SNe with points in -20 to -13 d)",
               title_fontsize=8.0, handlelength=2.2, columnspacing=1.0)

    ax.set_xlim(ZLO, ZHI)
    ax.set_title(full_title + "  (early-rise zoom: -20 to -13 d)",
                 fontsize=11.5, fontweight="bold", pad=10)
    fig.tight_layout()
    zoom_png = PLOTS / "headline_bmax_three_sne_2020_2026_zoom_m20_m13.png"
    zoom_pdf = PLOTS / "headline_bmax_three_sne_2020_2026_zoom_m20_m13.pdf"
    fig.savefig(zoom_png, dpi=300, bbox_inches="tight")
    fig.savefig(zoom_pdf, bbox_inches="tight")
    print(f"Saved {zoom_png} and {zoom_pdf}")
    plt.close(fig)


if __name__ == "__main__":
    main()
