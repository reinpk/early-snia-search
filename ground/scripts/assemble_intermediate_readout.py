#!/usr/bin/env python3
"""Assemble the 5 AM intermediate readout tables.

Folds DECam full-archive, HSC full-archive, HSC batch, cross-survey, and
SN 2023ema results into results/master_photometry_summary.csv.
Writes results/intermediate_readout_points.csv for the B-max headline chart.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"
CAT = ROOT / "data" / "snia_catalog_2012_2026.csv"

master_path = RES / "master_photometry_summary.csv"
master = pd.read_csv(master_path)
# Keep a backup of the pre-readout master once.
bak = RES / "master_photometry_summary_pre_intermediate_20261228.csv"
if not bak.exists():
    master.to_csv(bak, index=False)

# Drop rows from a previous intermediate fold so this script is idempotent.
if "phase" in master.columns:
    master = master[~master["phase"].astype(str).str.startswith("Full archive")].copy()

base_cols = list(pd.read_csv(bak).columns)
extra_cols = [
    "result_class", "det_filter", "det_mjd", "det_age_rest_d", "det_days_vs_disc",
    "det_snr", "det_mag_ab", "det_M_V",
    "ul5_filter", "ul5_mjd", "ul5_age_rest_d", "ul5_days_vs_disc", "ul5_mag_ab", "ul5_M_V",
    "source_table",
]
for c in extra_cols:
    if c not in master.columns:
        master[c] = pd.Series([pd.NA] * len(master), dtype="object")
    else:
        master[c] = master[c].astype("object")

cat = pd.read_csv(CAT)
cat_i = cat.drop_duplicates("iau_name").set_index("iau_name")

def cat_get(name, col, default=np.nan):
    if name in cat_i.index and col in cat_i.columns:
        v = cat_i.loc[name, col]
        if isinstance(v, pd.Series):
            v = v.iloc[0]
        return v
    return default

def blank_row():
    return {c: np.nan for c in list(master.columns)}

decam = pd.read_csv(RES / "decam_batch_photometry_summary.csv")
hsc = pd.read_csv(RES / "hsc_fullarchive_photometry_summary.csv")
batch = pd.read_csv(RES / "hsc_batch_photometry_summary.csv")

# Update later HSC batch reductions already present in the master.
updates = {
    "SN 2022oie": "CROSS-SURVEY DETECTION (updated 2026-12-27 21:52 MT): HSC-z 2022-06-28, Legacy Survey DR10 MzLS-z template. z=18.80, M_V=-16.81, SNR 200.7, rest-frame age -1.89 d vs t_fl, 6.73 d before discovery. Brighter than M_V=-13.",
    "SN 2024pjj": "CROSS-SURVEY DETECTION (updated 2026-12-27 21:52 MT): HSC-z 2024-07-06, Legacy Survey DR10 DECam-z template. z=20.79, M_V=-17.29, SNR 30.8, rest-frame age -0.76 d vs t_fl, 5.30 d before discovery. Brighter than M_V=-13.",
    "SN 2022lov": "CROSS-SURVEY DETECTION (updated 2026-12-27 21:52 MT): HSC-g 2022-05-26, Legacy Survey DR10 BASS-g template. g=21.59, M_V=-16.55, empirical SNR 32.2, rest-frame age +0.25 d vs t_fl, 4.34 d before discovery. Host color-term systematic about 0.33 mag. Brighter than M_V=-13.",
    "SN 2023ema": "NON_DETECTION_UPPER_LIMIT (rescue 2026-12-27 22:58 MT): template astrometry did not lock. No difference image. Direct 5-sigma limit g>19.75, M_V>-17.23, rest-frame age -1.77 d vs t_fl, 6.5 d before discovery. Not host-subtracted.",
}
for name, text in updates.items():
    m = master["iau_name"].eq(name)
    if m.any():
        master.loc[m, "vetting_summary"] = text
        master.loc[m, "source_table"] = "hsc_batch_photometry_summary.csv"

new_rows = []

def add_decam(r):
    row = blank_row()
    name = r.iau_name
    row.update({
        "phase": "Full archive DECam",
        "archive": "DECam",
        "iau_name": name,
        "sn_id": r.sn_id,
        "sn_type": cat_get(name, "sn_type"),
        "cat_z": r.z,
        "dist_mpc": r.dist_mpc,
        "dist_mod": cat_get(name, "dist_mod"),
        "ebv_mw": cat_get(name, "ebv_mw"),
        "disc_mjd": r.disc_mjd,
        "est_t_fl_mjd": r.t_fl_mjd,
        "t_fl_method": r.t_fl_method,
        "n_epochs_total": r.n_exp_reduced,
        "median_k_emp": r.median_k_emp,
        "result_class": r.classification,
        "det_filter": r.det_filter,
        "det_mjd": r.det_mjd,
        "det_age_rest_d": r.det_age_rest_d,
        "det_days_vs_disc": r.det_days_vs_disc,
        "det_snr": r.det_snr,
        "det_mag_ab": r.det_mag_ab,
        "det_M_V": r.det_M_V,
        "ul5_filter": r.ul5_filter,
        "ul5_mjd": r.ul5_mjd,
        "ul5_age_rest_d": r.ul5_age_rest_d,
        "ul5_days_vs_disc": r.ul5_days_vs_disc,
        "ul5_mag_ab": r.ul5_mag_ab,
        "ul5_M_V": r.ul5_M_V,
        "source_table": "decam_batch_photometry_summary.csv",
    })
    bits = [str(r.classification)]
    if pd.notna(r.det_M_V) or pd.notna(r.det_mag_ab):
        bits.append(
            f"det {r.det_filter} MJD {r.det_mjd:.3f} age {r.det_age_rest_d:+.2f} d "
            f"vs disc {r.det_days_vs_disc:+.2f} d SNR {r.det_snr:.2f} "
            f"m={r.det_mag_ab:.2f} M_V={r.det_M_V if pd.notna(r.det_M_V) else 'n/a'}"
        )
    if pd.notna(r.ul5_mag_ab):
        mv = f"{r.ul5_M_V:.2f}" if pd.notna(r.ul5_M_V) else "n/a"
        age = f"{r.ul5_age_rest_d:+.2f}" if pd.notna(r.ul5_age_rest_d) else "n/a"
        bits.append(
            f"5sig UL {r.ul5_filter} MJD {r.ul5_mjd:.3f} age {age} d m>{r.ul5_mag_ab:.2f} M_V>{mv}"
        )
    if isinstance(r.caveats, str) and r.caveats:
        bits.append("caveats: " + r.caveats)
    if isinstance(r.templates, str) and r.templates:
        bits.append("templates: " + r.templates)
    row["vetting_summary"] = "; ".join(bits)
    row["notes"] = "Intermediate full-archive DECam reduction, snapshot 2026-12-28 05:00 MT."
    new_rows.append(row)

for _, r in decam.iterrows():
    add_decam(r)

# HSC full archive: one master row per target, key bin chosen by priority.
priority = {
    "early_bright_detection": 0,
    "pre_tfl_bright_detection": 1,
    "post_2d_detection": 2,
    "non_detection_upper_limit": 3,
    "off_ccd_or_chip_gap": 4,
}

def hsc_target_class(g):
    cls = set(g.classification.dropna().astype(str))
    st = set(g.status.dropna().astype(str))
    if "early_bright_detection" in cls:
        return "EARLY_BRIGHT_NEARMISS"
    if "pre_tfl_bright_detection" in cls:
        return "PRE_TFL_BRIGHT_DETECTION"
    if "post_2d_detection" in cls:
        return "POST_2D_DETECTION"
    if "non_detection_upper_limit" in cls:
        return "NON_DETECTION_UPPER_LIMIT"
    if any("off_ccd" in s for s in st) or "off_ccd_or_chip_gap" in cls:
        return "NO_VALID_DATA"
    return "REDUCTION_FAILED"

for name, g in hsc.groupby("iau_name", sort=False):
    g = g.copy()
    g["_p"] = g.classification.map(lambda x: priority.get(str(x), 9))
    g = g.sort_values(["_p", "mjd_mean"])
    key = g.iloc[0]
    klass = hsc_target_class(g)
    row = blank_row()
    row.update({
        "phase": "Full archive HSC",
        "archive": "Subaru HSC",
        "iau_name": name,
        "sn_id": key.sn_id,
        "sn_type": cat_get(name, "sn_type"),
        "cat_z": key.z,
        "dist_mpc": key.dist_mpc,
        "dist_mod": cat_get(name, "dist_mod"),
        "ebv_mw": cat_get(name, "ebv_mw"),
        "disc_mjd": cat_get(name, "disc_mjd"),
        "est_t_fl_mjd": cat_get(name, "est_t_fl_mjd"),
        "t_fl_method": cat_get(name, "est_t_fl_method"),
        "result_class": klass,
        "source_table": "hsc_fullarchive_photometry_summary.csv",
        "notes": "Intermediate full-archive HSC reduction, snapshot 2026-12-28 05:00 MT.",
    })
    # detection fields from best detection-like bin
    det_bins = g[g.classification.isin(["early_bright_detection", "pre_tfl_bright_detection", "post_2d_detection"])]
    if len(det_bins):
        d0 = det_bins.iloc[0]
        row.update({
            "det_filter": d0["filter"],
            "det_mjd": d0.mjd_mean,
            "det_age_rest_d": d0.age_rest_fl_d,
            "det_days_vs_disc": d0.age_rest_disc_d,
            "det_snr": d0.snr_emp,
            "det_mag_ab": d0.m_ab,
            "det_M_V": d0.M_V,
        })
    ul_bins = g[g.classification.eq("non_detection_upper_limit") & g.M_V_lim5.notna()]
    if len(ul_bins):
        # deepest limit = largest M_V_lim5 (least negative? Wait: deeper means fainter, larger magnitude)
        u0 = ul_bins.sort_values("M_V_lim5", ascending=False).iloc[0]
        row.update({
            "ul5_filter": u0["filter"],
            "ul5_mjd": u0.mjd_mean,
            "ul5_age_rest_d": u0.age_rest_fl_d,
            "ul5_days_vs_disc": u0.age_rest_disc_d,
            "ul5_mag_ab": u0.m_lim5_ab,
            "ul5_M_V": u0.M_V_lim5,
        })
    parts = [klass]
    for _, b in g.iterrows():
        desc = f"{b.bin_id} {b['filter']} status={b.status} class={b.classification}"
        if pd.notna(b.M_V):
            desc += f" M_V={b.M_V:.2f} SNR={b.snr_emp:.1f} age={b.age_rest_fl_d:+.2f} d MJD={b.mjd_mean:.3f}"
        elif pd.notna(b.M_V_lim5):
            desc += f" M_V_lim5>{b.M_V_lim5:.2f} m_lim5>{b.m_lim5_ab:.2f} age={b.age_rest_fl_d:+.2f} d MJD={b.mjd_mean:.3f}"
        parts.append(desc)
    row["vetting_summary"] = " | ".join(parts)
    new_rows.append(row)

added = pd.DataFrame(new_rows)
out = pd.concat([master, added], ignore_index=True)
out.to_csv(master_path, index=False)

# Plot points: one row per epoch/bin that is a detection or a 5-sigma limit.
points = []

def add_point(**kw):
    points.append(kw)

for _, r in decam.iterrows():
    if r.classification in ("STRICT_EARLY_DETECTION", "EARLY_BRIGHT_NEARMISS") and pd.notna(r.det_mjd):
        kind = "strict" if r.classification == "STRICT_EARLY_DETECTION" else "detection"
        # split near-miss vs brighter later in plot by age and M_V
        if kind == "detection":
            age = r.det_age_rest_d
            mv = r.det_M_V
            if pd.notna(age) and 0 <= age < 2 and pd.notna(mv) and -14 < mv <= -13:
                kind = "near_miss"
            elif pd.notna(age) and age < 0:
                kind = "pre_tfl_detection"
            else:
                kind = "brighter_detection"
        add_point(
            iau_name=r.iau_name, sn_id=r.sn_id, archive="DECam", kind=kind,
            source_class=r.classification, filter=r.det_filter, mjd=r.det_mjd,
            age_rest_fl_d=r.det_age_rest_d, days_vs_disc=r.det_days_vs_disc,
            snr=r.det_snr, mag_ab=r.det_mag_ab, M_V=r.det_M_V,
            z=r.z, t_fl_mjd=r.t_fl_mjd, t_fl_method=r.t_fl_method, disc_mjd=r.disc_mjd,
            is_limit=False,
        )
    if r.classification == "NON_DETECTION_UPPER_LIMIT" and pd.notna(r.ul5_mjd) and pd.notna(r.ul5_M_V):
        add_point(
            iau_name=r.iau_name, sn_id=r.sn_id, archive="DECam", kind="upper_limit",
            source_class=r.classification, filter=r.ul5_filter, mjd=r.ul5_mjd,
            age_rest_fl_d=r.ul5_age_rest_d, days_vs_disc=r.ul5_days_vs_disc,
            snr=np.nan, mag_ab=r.ul5_mag_ab, M_V=r.ul5_M_V,
            z=r.z, t_fl_mjd=r.t_fl_mjd, t_fl_method=r.t_fl_method, disc_mjd=r.disc_mjd,
            is_limit=True,
        )
    # also keep a limit measured alongside a detection? Instruction says all upper limits.
    # Include UL attached to detections/strict if it is a real 5-sigma limit and not the detection epoch itself.
    if r.classification in ("STRICT_EARLY_DETECTION", "EARLY_BRIGHT_NEARMISS") and pd.notna(r.ul5_mjd) and pd.notna(r.ul5_M_V):
        same = pd.notna(r.det_mjd) and abs(float(r.ul5_mjd) - float(r.det_mjd)) < 0.02 and str(r.ul5_filter) == str(r.det_filter)
        if not same:
            add_point(
                iau_name=r.iau_name, sn_id=r.sn_id, archive="DECam", kind="upper_limit",
                source_class=r.classification + "+limit", filter=r.ul5_filter, mjd=r.ul5_mjd,
                age_rest_fl_d=r.ul5_age_rest_d, days_vs_disc=r.ul5_days_vs_disc,
                snr=np.nan, mag_ab=r.ul5_mag_ab, M_V=r.ul5_M_V,
                z=r.z, t_fl_mjd=r.t_fl_mjd, t_fl_method=r.t_fl_method, disc_mjd=r.disc_mjd,
                is_limit=True,
            )

for _, r in hsc.iterrows():
    z = r.z
    name = r.iau_name
    tfl = cat_get(name, "est_t_fl_mjd")
    method = cat_get(name, "est_t_fl_method")
    disc = cat_get(name, "disc_mjd")
    if r.classification in ("early_bright_detection", "pre_tfl_bright_detection", "post_2d_detection") and pd.notna(r.mjd_mean) and pd.notna(r.M_V):
        if r.classification == "pre_tfl_bright_detection":
            kind = "pre_tfl_detection"
        elif r.classification == "early_bright_detection" and pd.notna(r.M_V) and -14 < r.M_V <= -13 and pd.notna(r.age_rest_fl_d) and 0 <= r.age_rest_fl_d < 2:
            kind = "near_miss"
        elif r.classification == "early_bright_detection":
            kind = "brighter_detection"
        else:
            kind = "post_2d_detection"
        add_point(
            iau_name=name, sn_id=r.sn_id, archive="Subaru HSC", kind=kind,
            source_class=r.classification, filter=r["filter"], mjd=r.mjd_mean,
            age_rest_fl_d=r.age_rest_fl_d, days_vs_disc=r.age_rest_disc_d,
            snr=r.snr_emp, mag_ab=r.m_ab, M_V=r.M_V,
            z=z, t_fl_mjd=tfl, t_fl_method=method, disc_mjd=disc, is_limit=False,
        )
    if r.classification == "non_detection_upper_limit" and pd.notna(r.mjd_mean) and pd.notna(r.M_V_lim5):
        add_point(
            iau_name=name, sn_id=r.sn_id, archive="Subaru HSC", kind="upper_limit",
            source_class=r.classification, filter=r["filter"], mjd=r.mjd_mean,
            age_rest_fl_d=r.age_rest_fl_d, days_vs_disc=r.age_rest_disc_d,
            snr=r.snr_emp, mag_ab=r.m_lim5_ab, M_V=r.M_V_lim5,
            z=z, t_fl_mjd=tfl, t_fl_method=method, disc_mjd=disc, is_limit=True,
        )

# HSC batch points not already in full archive
for _, r in batch.iterrows():
    name = r.iau_name
    z = cat_get(name, "z")
    tfl = cat_get(name, "est_t_fl_mjd")
    method = cat_get(name, "est_t_fl_method")
    disc = cat_get(name, "disc_mjd")
    flag = str(r.flag)
    if flag in ("early_bright_detection", "cross_survey_early_bright_detection") and pd.notna(r.M_V):
        if name in ("SN 2021sve", "SN 2021dlb"):
            kind = "near_miss"
        else:
            kind = "brighter_detection"
        add_point(
            iau_name=name, sn_id=r.sn_id, archive="Subaru HSC", kind=kind,
            source_class=flag, filter=r["filter"], mjd=r.mjd_mean,
            age_rest_fl_d=r.age_rest_fl_d, days_vs_disc=r.age_rest_disc_d,
            snr=r.snr, mag_ab=r.mag_ab, M_V=r.M_V,
            z=z, t_fl_mjd=tfl, t_fl_method=method, disc_mjd=disc, is_limit=False,
        )
    if flag in ("upper_limit", "NON_DETECTION_UPPER_LIMIT") and pd.notna(r.M_V_lim5) and pd.notna(r.mjd_mean):
        add_point(
            iau_name=name, sn_id=r.sn_id, archive="Subaru HSC", kind="upper_limit",
            source_class=flag, filter=r["filter"], mjd=r.mjd_mean,
            age_rest_fl_d=r.age_rest_fl_d, days_vs_disc=r.age_rest_disc_d,
            snr=r.snr, mag_ab=r.mag_lim5, M_V=r.M_V_lim5,
            z=z, t_fl_mjd=tfl, t_fl_method=method, disc_mjd=disc, is_limit=True,
        )

# Prior headline detections from the 2020-2026 report, with published numbers.
prior = [
    # name, archive, kind, filter, mjd, age, mv, snr
    ("SN 2021qvv", "ZTF", "strict", "zi", 59386.23, 0.05, -11.89, 6.83),
    ("SN 2026afco", "ZTF", "strict", "zi", 61321.43, 1.81, -12.81, 3.34),
    ("SN 2022hrs", "ZTF", "brighter_detection", "zr", 59682.32, 0.25, -12.21, 14.94),
    ("SN 2021jag", "ZTF", "brighter_detection", "zr", 59313.22, np.nan, -12.34, 5.67),
]
# Use light-curve MJD when available for prior DECam detections.
for sn, archive, label in [
    ("2025mbz", "DECam", "brighter_detection"),
    ("2022dmf", "DECam", "brighter_detection"),
    ("2021aabw", "DECam", "brighter_detection"),
]:
    p = RES / "lightcurves" / f"{sn}_decam_stacked.csv"
    if not p.exists():
        continue
    df = pd.read_csv(p)
    if "snr" not in df.columns:
        continue
    det = df[(df.snr >= 5) & df.M_V.notna()].copy()
    if det.empty:
        continue
    # earliest significant detection
    det = det.sort_values("mjd_mean")
    row = det.iloc[0]
    prior.append((f"SN {sn}", archive, label, row["filter"], float(row.mjd_mean), float(row.age_rest_d) if "age_rest_d" in det.columns else np.nan, float(row.M_V), float(row.snr)))

for name, archive, kind, filt, mjd, age, mv, snr in prior:
    sid = name.split()[-1].lower()
    add_point(
        iau_name=name, sn_id=sid, archive=archive, kind=kind,
        source_class="prior_master", filter=filt, mjd=mjd,
        age_rest_fl_d=age, days_vs_disc=np.nan, snr=snr, mag_ab=np.nan, M_V=mv,
        z=cat_get(name, "z"), t_fl_mjd=cat_get(name, "est_t_fl_mjd"),
        t_fl_method=cat_get(name, "est_t_fl_method"), disc_mjd=cat_get(name, "disc_mjd"),
        is_limit=False,
    )

pts = pd.DataFrame(points)
pts.to_csv(RES / "intermediate_readout_points.csv", index=False)

summary = {
    "master_rows": int(len(out)),
    "master_existing_kept": int(len(master)),
    "decam_rows_added": int(len(decam)),
    "hsc_targets_added": int(hsc.iau_name.nunique()),
    "points": int(len(pts)),
    "point_kinds": pts.kind.value_counts().to_dict(),
    "decam_class": decam.classification.value_counts().to_dict(),
}
(RES / "intermediate_readout_counts.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
