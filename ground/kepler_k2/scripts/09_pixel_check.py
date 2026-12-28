#!/usr/bin/env python3
"""Step 3b: pixel-mask check. For each downloaded TPF, map the SN position to
stamp pixels with the APERTURE WCS and test whether the pixel was collected.

Output: kepler_k2_pixel_check.csv (one row per SN x TPF file)
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

ROOT = Path(__file__).resolve().parents[1]
FC = ROOT / "fits_cache"
BKJD0 = 2454833.0
MJD0 = 2400000.5

cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv").set_index("sn_id")
man = pd.read_csv(ROOT / "tpf_download_manifest.csv")
man = man[man.filename.notna() & (man.filename != "")]


def cube(arr, ny, nx):
    a = np.asarray(arr)
    if a.ndim == 3:
        return a
    return a.reshape(a.shape[0], ny, nx)


rows = []
for j in man.itertuples():
    sn = cat.loc[j.sn_id]
    rec = dict(sn_id=j.sn_id, obs_collection=j.obs_collection, target_id=j.target_id, proposal_id=j.proposal_id,
               cone_dist_arcsec=j.cone_dist_arcsec, filename=j.filename, ra=sn.ra_deg, dec=sn.dec_deg,
               disc_mjd=sn.disc_mjd)
    try:
        with fits.open(FC / j.filename) as h:
            h0 = h[0].header
            ap = h[2]
            apd = np.asarray(ap.data)
            ny, nx = apd.shape
            w = WCS(ap.header)
            col, row_ = w.all_world2pix([[sn.ra_deg, sn.dec_deg]], 0)[0]
            ci, ri = int(round(col)), int(round(row_))
            inside = (0 <= ci < nx) and (0 <= ri < ny)
            fl = cube(h[1].data["FLUX"], ny, nx)
            t = np.asarray(h[1].data["TIME"], dtype=float)
            tt = t[np.isfinite(t)] + BKJD0 - MJD0
            dt = np.nanmedian(np.diff(t))
            rec.update(mission=h0.get("MISSION"), quarter=h0.get("QUARTER"), campaign=h0.get("CAMPAIGN"),
                       channel=h0.get("CHANNEL"), module=h0.get("MODULE"), kepid=h0.get("KEPLERID"),
                       object=h0.get("OBJECT"), obsmode=h0.get("OBSMODE"), kepmag=h0.get("KEPMAG"),
                       ra_obj=h0.get("RA_OBJ"), dec_obj=h0.get("DEC_OBJ"),
                       ncols=nx, nrows=ny, col=float(col), row=float(row_), inside_stamp=inside,
                       cadence_min=float(dt * 1440), n_cadences=len(t),
                       file_mjd_min=float(tt.min()) if len(tt) else np.nan,
                       file_mjd_max=float(tt.max()) if len(tt) else np.nan)
            rec["file_time_overlap"] = bool(len(tt) and tt.min() <= sn.disc_mjd + 15 and tt.max() >= sn.disc_mjd - 30)
            # nearest collected pixel distance
            ys, xs = np.nonzero(apd & 1)
            if len(xs):
                rec["dist_to_nearest_collected_pix"] = float(np.min(np.hypot(xs - col, ys - row_)))
            rec["n_collected_pix"] = int(len(xs))
            if inside:
                a = int(apd[ri, ci])
                pix = fl[:, ri, ci]
                rec["aperture_value"] = a
                rec["collected_bit1"] = bool(a & 1)
                rec["n_finite_flux"] = int(np.isfinite(pix).sum())
                rec["on_collected_pixel"] = bool((a & 1) and np.isfinite(pix).sum() > 0)
            else:
                dc = max(0 - col, col - (nx - 1), 0)
                dr = max(0 - row_, row_ - (ny - 1), 0)
                rec["dist_outside_pix"] = float(np.hypot(dc, dr))
                rec["on_collected_pixel"] = False
    except Exception as e:
        rec["error"] = repr(e)
    rows.append(rec)

R = pd.DataFrame(rows)
R.to_csv(ROOT / "kepler_k2_pixel_check.csv", index=False)
show = ["sn_id", "obs_collection", "target_id", "quarter", "campaign", "cadence_min", "file_mjd_min", "file_mjd_max",
        "disc_mjd", "file_time_overlap", "ncols", "nrows", "n_collected_pix", "col", "row", "inside_stamp",
        "dist_outside_pix", "dist_to_nearest_collected_pix", "aperture_value", "collected_bit1", "n_finite_flux",
        "on_collected_pixel", "proposal_id", "cone_dist_arcsec", "error"]
S = R[[c for c in show if c in R.columns]].sort_values(["sn_id", "target_id", "file_mjd_min"])
pd.set_option("display.width", 300)
pd.set_option("display.max_rows", 500)
pd.set_option("display.max_columns", 40)
# print only time-overlapping files plus any hit
P = S[(S.file_time_overlap == True) | (S.on_collected_pixel == True)]
for r in P.itertuples(index=False):
    print(" ".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in r), flush=True)
print("rows total", len(R), "time-overlap files", int((R.file_time_overlap == True).sum()), flush=True)
hits = R[(R.on_collected_pixel == True)]
print("on-pixel rows (any time):", len(hits), flush=True)
print(hits[["sn_id", "target_id", "quarter", "campaign", "file_mjd_min", "file_mjd_max", "file_time_overlap"]].to_string(), flush=True)
