#!/usr/bin/env python3
"""Compile Phase 2 master summary CSV and generate diagnostic lightcurve + cutout PNG plots.

Outputs:
  results/phase2_photometry_summary.csv
  results/plots/SN_2025mbz_decam_diagnostic.png
  results/plots/SN_2021jag_ztf_diagnostic.png
  results/plots/SN_2022dmf_decam_diagnostic.png
  results/plots/SN_2024kce_ztf_diagnostic.png
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
LC_DIR = RES / "lightcurves"
PLOT_DIR = RES / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)


def build_common_wcs(ra, dec, npix=161, scale_arcsec=0.263):
    w = WCS(naxis=2)
    w.wcs.crpix = [npix / 2.0 + 0.5, npix / 2.0 + 0.5]
    w.wcs.cdelt = [-scale_arcsec / 3600.0, scale_arcsec / 3600.0]
    w.wcs.crval = [ra, dec]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


def load_decam_diff_stamp(sn_id, ra, dec, band, target_md5, ref_md5s):
    cut_dir = ROOT / "data" / "decam_cutouts" / sn_id
    grid_wcs = build_common_wcs(ra, dec, npix=161, scale_arcsec=0.263)
    yy, xx = np.mgrid[0:161, 0:161]
    ra_g, dec_g = grid_wcs.pixel_to_world_values(xx, yy)

    def load_one(md5):
        p = cut_dir / f"{md5}_{band}.fits"
        if not p.exists():
            return None
        with fits.open(p) as hdul:
            data = hdul[0].data.astype(np.float64)
            hdr = hdul[0].header
            w = WCS(hdr)
        exptime = float(hdr.get("EXPTIME", 60.0))
        magzero = hdr.get("MAGZERO", np.nan)
        magzpt = hdr.get("MAGZPT", np.nan)
        zp = float(magzero) if np.isfinite(magzero) else float(magzpt) + 2.5 * np.log10(max(exptime, 1.0))
        sky = float(np.median(data[np.isfinite(data)]))
        xin, yin = w.world_to_pixel_values(ra_g, dec_g)
        res = map_coordinates(np.nan_to_num(data - sky, nan=0.0), [yin, xin], order=3, mode="constant", cval=np.nan)
        return res * (10.0 ** (-0.4 * (zp - 23.9)))

    sci = load_one(target_md5)
    refs = [load_one(m) for m in ref_md5s if m != target_md5]
    refs = [r for r in refs if r is not None]
    if sci is None or not refs:
        return None
    diff = sci - np.nanmedian(np.stack(refs, axis=0), axis=0)
    # Crop 51x51 (~13.4"x13.4") around center (80, 80)
    return diff[55:106, 55:106]


def load_ztf_diff_stamp(sn_id, tag, ra, dec):
    p = ROOT / "data" / "ztf_cutouts" / sn_id / f"{tag}_diff.fits"
    if not p.exists():
        return None
    with fits.open(p) as hdul:
        hdu = next((h for h in hdul if h.data is not None), None)
        data = hdu.data.astype(np.float64)
        w = WCS(hdu.header)
    x0, y0 = w.world_to_pixel_values(ra, dec)
    ix, iy = int(np.round(float(x0))), int(np.round(float(y0)))
    h = 20  # 41x41 pixels (~41"x41")
    if ix - h < 0 or iy - h < 0 or ix + h + 1 > data.shape[1] or iy + h + 1 > data.shape[0]:
        return None
    return data[iy - h : iy + h + 1, ix - h : ix + h + 1]


def plot_diagnostic(title, subtitle, df, t_fl, disc_mjd, stamps, out_path, xlim=(-6, 8)):
    fig = plt.figure(figsize=(11, 7.2), dpi=150)
    gs = fig.add_gridspec(2, max(len(stamps), 3), height_ratios=[1.5, 1.0], hspace=0.35, wspace=0.25)
    ax = fig.add_subplot(gs[0, :])

    colors = {"zg": "#1f77b4", "g": "#1f77b4", "zr": "#d62728", "r": "#d62728", "zi": "#9467bd", "i": "#9467bd", "z": "#8c564b"}
    g = df[df["good"]].copy()
    g = g[(g["mjd"] - t_fl >= xlim[0]) & (g["mjd"] - t_fl <= xlim[1])]
    for band, sub in g.groupby("filter"):
        c = colors.get(band, "black")
        det = sub[sub["snr"] >= 3.0]
        nd = sub[sub["snr"] < 3.0]
        if len(det):
            ax.errorbar(det["mjd"] - t_fl, det["M_V"], yerr=1.0857 / np.maximum(det["snr"], 1.0),
                        fmt="o", color=c, ms=6, capsize=2, label=f"{band} (>=3$\sigma$)")
        if len(nd):
            ax.scatter(nd["mjd"] - t_fl, nd["M_V_lim3"], marker="v", facecolors="none", edgecolors=c, s=36, alpha=0.8, label=f"{band} (3$\sigma$ lim)")

    ax.axvline(0.0, color="k", ls="--", lw=1.2, label=f"Refined $t_{{fl}}$ (MJD {t_fl:.2f})")
    ax.axvline(disc_mjd - t_fl, color="green", ls=":", lw=1.5, label=f"TNS discovery (MJD {disc_mjd:.2f})")
    ax.axhline(-13.0, color="orange", ls="-.", lw=1.3, label="$M_V = -13$ threshold")
    ax.axvspan(0.0, 2.0, color="gold", alpha=0.12, label="Target window: age 0-2 d")
    ax.invert_yaxis()
    ax.set_xlim(xlim)
    ax.set_xlabel("Phase relative to refined $t_{fl}$ (days)")
    ax.set_ylabel("Absolute magnitude $M_V$ (MW-corrected)")
    ax.set_title(f"{title}\n{subtitle}", fontsize=11)
    ax.grid(True, alpha=0.25)
    ax.legend(loc="lower right", fontsize=8, ncol=2)

    for i, (label, img) in enumerate(stamps):
        sax = fig.add_subplot(gs[1, i])
        if img is not None:
            fin = img[np.isfinite(img)]
            med = np.median(fin)
            mad = 1.4826 * np.median(np.abs(fin - med))
            vmin, vmax = med - 3 * mad, med + 6 * mad
            sax.imshow(img, origin="lower", cmap="gray_r", vmin=vmin, vmax=vmax)
            cy, cx = img.shape[0] / 2.0, img.shape[1] / 2.0
            sax.plot([cx - 5, cx - 2], [cy, cy], color="red", lw=1.2)
            sax.plot([cx + 2, cx + 5], [cy, cy], color="red", lw=1.2)
            sax.plot([cx, cx], [cy - 5, cy - 2], color="red", lw=1.2)
            sax.plot([cx, cx], [cy + 2, cy + 5], color="red", lw=1.2)
        sax.set_title(label, fontsize=8.5)
        sax.set_xticks([])
        sax.set_yticks([])

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    print("Saved plot:", out_path)


def main():
    ztf_sum = pd.read_csv(RES / "ztf_phase2_summary.csv")
    dec_sum = pd.read_csv(RES / "decam_phase2_summary.csv")
    pri = pd.read_csv(RES / "priority_ztf_decam.csv")
    tns = pd.read_csv("/workspace/early-snia-tess/data/raw/tns_public_objects.csv", skiprows=1, low_memory=False)
    tns_map = tns.set_index(tns["name"].astype(str))["redshift"].to_dict()

    # Deduplicate SN 2022dmf epochs by (round(mjd, 5), filter) cleanly
    dmf_p = LC_DIR / "2022dmf_decam_epochs.csv"
    dmf_df = pd.read_csv(dmf_p)
    dmf_df["mjd_r"] = dmf_df["mjd"].round(5)
    dmf_df = dmf_df.drop_duplicates(subset=["mjd_r", "filter"]).drop(columns=["mjd_r"])
    dmf_df.to_csv(dmf_p, index=False)

    # Update SN 2022dmf epoch counts after dedup
    m_dmf = dec_sum["iau_name"] == "SN 2022dmf"
    dec_sum.loc[m_dmf, "n_epochs_total"] = int(dmf_df["good"].sum())
    dec_sum.loc[m_dmf, "n_epochs_early_0_2d"] = int((dmf_df["good"] & (dmf_df["age_d"] >= 0) & (dmf_df["age_d"] < 2)).sum())

    # Combine master summary
    master = pd.concat([ztf_sum, dec_sum], ignore_index=True)
    master["cat_z"] = master["iau_name"].map(pri.set_index("iau_name")["z"].to_dict())
    master["tns_z"] = master["sn_id"].astype(str).map(tns_map)
    master["redshift_verified"] = np.where(
        master["tns_z"].notna(),
        np.abs(master["cat_z"] - master["tns_z"]) / np.maximum(master["tns_z"], 1e-4) < 0.25,
        True,
    )

    # Add vetting notes for special cases
    vet_notes = {
        "SN 2021euj": "CATALOG z MISMATCH: TNS z=0.070 (~315 Mpc), not Rochester z_host=0.0038 (16.3 Mpc); excluded from M_V>-13 claims.",
        "SN 2022weq": "CATALOG z MISMATCH: TNS z=0.165 (~790 Mpc), not Rochester z_host=0.0020 (10.1 Mpc); excluded from M_V>-13 claims.",
        "SN 2024aaut": "CATALOG z MISMATCH: TNS z=0.083 (~380 Mpc), not Rochester z_host=0.0161 (69.7 Mpc); excluded from M_V>-13 claims.",
        "SN 2021jag": "PRE-DISCOVERY DETECTION: MJD 59313.22 zr (5.67s, r=20.49, M_V,obs=-12.34) & 59313.24 zg (3.24s, g=21.32, M_V,obs=-11.53), 2.02 d before TNS disc (age ~2.00-2.16 d); strong host reddening (g-r=+1.47 near peak, A_V,host~3 mag -> intrinsic M_V~-15.3).",
        "SN 2024kce": "BOUNDARY EARLY DETECTION: MJD 60463.20 zg (96s, M_V=-13.09) & 60463.24 zr (137s, M_V=-13.02) at age 1.0 d (already TNS discovery epoch; published in arXiv:2610.30674). Pre-explosion MJD 60462 non-det to M_V>-8.43.",
        "SN 2025mbz": "PRE-DISCOVERY DECAM DETECTIONS: MJD 60818.21 g (9.20s, g=22.19, M_V=-13.90) & i (5.21s, i=22.75, M_V=-13.10) at age 0.86 d (3.86 d before GOTO TNS disc); plus 2.62s g (M_V=-12.52) + 1.40s i (M_V=-11.92) hint at MJD 60817.21 (combined 2.84s, 4.86 d pre-disc).",
        "SN 2022dmf": "PRE-DISCOVERY DECAM DETECTION: MJD 59631.35 g (18.9s, M_V=-15.84) & i (19.7s, M_V=-14.51) at age 1.06 d (5.95 d before ATLAS TNS disc); deep non-det 24h earlier to M_V>-11.75.",
        "SN 2021bzs": "HOST-CORE RESIDUAL: sits on bright host nucleus; direct LOO subtraction shows dipole residuals; needs PSF-matched difference imaging.",
        "SN 2021aabw": "Deep i/z non-dets to M_V>-13.0; 2.53s i-band hint at MJD 59481.35 (M_V=-12.45); strong i/z detections at MJD 59483.37 (3.2 d pre-disc, M_V=-14.8).",
    }
    master["vetting_summary"] = master["iau_name"].map(lambda n: vet_notes.get(n, "Deep early non-detection / no M_V > -13 candidate at age < 2 d."))
    master.to_csv(RES / "phase2_photometry_summary.csv", index=False)
    print("Saved results/phase2_photometry_summary.csv with", len(master), "rows.")

    # Generate 4 diagnostic plots
    pri_idx = pri.set_index("iau_name")

    # 1. SN 2025mbz (DECam)
    r = pri_idx.loc["SN 2025mbz"]
    df = pd.read_csv(LC_DIR / "2025mbz_decam_epochs.csv")
    # Find ext ref md5s in data/decam_cutouts/2025mbz
    cut_dir = ROOT / "data" / "decam_cutouts" / "2025mbz"
    g_refs, i_refs = [], []
    for p in cut_dir.glob("*.fits"):
        with fits.open(p) as h:
            if h[0].header.get("ROLE") == "reference":
                if h[0].header.get("BAND") == "g":
                    g_refs.append(h[0].header.get("MD5SUM"))
                elif h[0].header.get("BAND") == "i":
                    i_refs.append(h[0].header.get("MD5SUM"))
    st_25 = []
    for mjd_t, band, lbl in [
        (60814.2258, "i", "Pre-exp MJD 60814.23 i\n(0.5$\sigma$, age -3.1 d)"),
        (60817.2093, "g", "Hint MJD 60817.21 g\n(2.6$\sigma$, $M_V$=-12.5)"),
        (60818.2074, "g", "Pre-disc MJD 60818.21 g\n(9.2$\sigma$, $M_V$=-13.9, +0.9 d)"),
        (60818.2123, "i", "Pre-disc MJD 60818.21 i\n(5.2$\sigma$, $M_V$=-13.1, +0.9 d)"),
    ]:
        row = df.iloc[(df["mjd"] - mjd_t).abs().argsort().iloc[0]]
        refs = g_refs if band == "g" else i_refs
        st_25.append((lbl, load_decam_diff_stamp("2025mbz", float(r.ra_deg), float(r.dec_deg), band, row["md5"], refs)))
    plot_diagnostic(
        "SN 2025mbz (DECam, d = 154.1 Mpc, z = 0.034)",
        "Pre-discovery DECam detections 3.86 d before GOTO TNS discovery + 2.6$\sigma$ g-band hint at -4.86 d",
        df, 60817.35, float(r.disc_mjd), st_25, PLOT_DIR / "SN_2025mbz_decam_diagnostic.png", xlim=(-8, 6)
    )

    # 2. SN 2021jag (ZTF)
    r = pri_idx.loc["SN 2021jag"]
    df = pd.read_csv(LC_DIR / "2021jag_ztf_epochs.csv")
    st_jag = []
    for mjd_t, lbl in [
        (59311.166, "Pre-exp MJD 59311.17 zr\n(0.6$\sigma$, non-det)"),
        (59313.225, "Pre-disc MJD 59313.22 zr\n(5.7$\sigma$, $M_{V,obs}$=-12.3)"),
        (59313.238, "Pre-disc MJD 59313.24 zg\n(3.2$\sigma$, $M_{V,obs}$=-11.5)"),
        (59315.242, "TNS Disc MJD 59315.24 zr\n(13.8$\sigma$, $M_{V,obs}$=-13.9)"),
    ]:
        row = df.iloc[(df["mjd"] - mjd_t).abs().argsort().iloc[0]]
        st_jag.append((lbl, load_ztf_diff_stamp("2021jag", row["tag"], float(r.ra_deg), float(r.dec_deg))))
    plot_diagnostic(
        "SN 2021jag (ZTF, d = 36.1 Mpc, z = 0.00838, NGC 4108)",
        "Pre-discovery ZTF detections 2.02 d before ALeRCE TNS discovery (note strong host dust: g-r = +1.47 near peak)",
        df, 59311.07, float(r.disc_mjd), st_jag, PLOT_DIR / "SN_2021jag_ztf_diagnostic.png", xlim=(-6, 11)
    )

    # 3. SN 2022dmf (DECam)
    r = pri_idx.loc["SN 2022dmf"]
    df = pd.read_csv(LC_DIR / "2022dmf_decam_epochs.csv")
    # Build reference pools from pre-explosion epochs (mjd < 59630.3)
    cut_dir = ROOT / "data" / "decam_cutouts" / "2022dmf"
    g_refs, i_refs = [], []
    for p in cut_dir.glob("*.fits"):
        with fits.open(p) as h:
            if float(h[0].header.get("MJD_CEN", 99999)) < 59630.3:
                if h[0].header.get("BAND") == "g":
                    g_refs.append(h[0].header.get("MD5SUM"))
                elif h[0].header.get("BAND") == "i":
                    i_refs.append(h[0].header.get("MD5SUM"))
    st_dmf = []
    for mjd_t, band, lbl in [
        (59630.3551, "i", "Non-det MJD 59630.36 i\n(-0.2$\sigma$, $M_V$>-11.75)"),
        (59631.3448, "g", "Pre-disc MJD 59631.34 g\n(18.9$\sigma$, $M_V$=-15.8, +1.1 d)"),
        (59631.3469, "i", "Pre-disc MJD 59631.35 i\n(19.7$\sigma$, $M_V$=-14.5, +1.1 d)"),
    ]:
        sub = df[df["filter"] == band]
        row = sub.iloc[(sub["mjd"] - mjd_t).abs().argsort().iloc[0]]
        refs = g_refs if band == "g" else i_refs
        st_dmf.append((lbl, load_decam_diff_stamp("2022dmf", float(r.ra_deg), float(r.dec_deg), band, row["md5"], refs)))
    plot_diagnostic(
        "SN 2022dmf (DECam, d = 131.4 Mpc, z = 0.030)",
        "Deep non-detection to $M_V$ > -11.75 at MJD 59630.36; bright pre-discovery detection 24h later (5.95 d pre-ATLAS)",
        df, 59630.28, float(r.disc_mjd), st_dmf, PLOT_DIR / "SN_2022dmf_decam_diagnostic.png", xlim=(-3, 8)
    )

    # 4. SN 2024kce (ZTF)
    r = pri_idx.loc["SN 2024kce"]
    df = pd.read_csv(LC_DIR / "2024kce_ztf_epochs.csv")
    st_kce = []
    for mjd_t, lbl in [
        (60462.26, "Pre-exp MJD 60462.26\n(non-det, $M_V$ > -8.4)"),
        (60463.195, "Disc MJD 60463.20 zg\n(96$\sigma$, $M_V$=-13.09, +1.0 d)"),
        (60463.239, "Disc MJD 60463.24 zr\n(137$\sigma$, $M_V$=-13.02, +1.0 d)"),
    ]:
        row = df.iloc[(df["mjd"] - mjd_t).abs().argsort().iloc[0]]
        st_kce.append((lbl, load_ztf_diff_stamp("2024kce", row["tag"], float(r.ra_deg), float(r.dec_deg))))
    plot_diagnostic(
        "SN 2024kce (ZTF, d = 12.9 Mpc, z = 0.003, Ia-pec)",
        "Deep pre-explosion limit ($M_V$ > -8.43) 22h before age ~1.0 d detection at $M_V$ = -13.02 (arXiv:2610.30674)",
        df, 60462.21, float(r.disc_mjd), st_kce, PLOT_DIR / "SN_2024kce_ztf_diagnostic.png", xlim=(-5, 6)
    )


if __name__ == "__main__":
    main()
