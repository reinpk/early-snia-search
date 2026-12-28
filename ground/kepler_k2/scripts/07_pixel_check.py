#!/usr/bin/env python3
"""Step 3: download long-cadence TPFs for time-overlapping Kepler/K2 cone matches
and test whether the SN position falls on a collected pixel.

Output: kepler_k2_pixel_check.csv (one row per SN x TPF file)
FITS go to fits_cache/ (not for git).
"""
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astroquery.mast import Observations

ROOT = Path(__file__).resolve().parents[1]
FC = ROOT / "fits_cache"
FC.mkdir(exist_ok=True)
Observations.TIMEOUT = 300

cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv").set_index("sn_id")
m = pd.read_csv(ROOT / "kepler_k2_cone_matches.csv")
ts = m[(m.dataproduct_type == "timeseries") & (m.time_overlap)].copy()
# Drop HLSP duplicates (kegs/polar re-reductions of the same K2 pixels) when an official row exists.
ts["is_hlsp"] = ts.provenance_name.astype(str).str.startswith("hlsp")
keep = []
for (sid, tn, seq), g in ts.groupby(["sn_id", ts.target_name.astype(str).str.extract(r"(\d+)")[0], "sequence_number"], dropna=False):
    off = g[~g.is_hlsp]
    keep.append(off if len(off) else g)
ts = pd.concat(keep, ignore_index=True)
print("time-overlap timeseries rows after HLSP de-dup:", len(ts))


def products(row):
    for a in range(4):
        try:
            return Observations.get_product_list(str(row.obsid)).to_pandas()
        except Exception as e:
            err = e
            time.sleep(5 * (a + 1))
    raise err


def download(uri, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return "cached"
    for a in range(4):
        try:
            Observations.download_file(uri, local_path=str(dest))
            return "ok"
        except Exception as e:
            err = e
            time.sleep(5 * (a + 1))
    return f"FAILED {err}"


jobs = []
for row in ts.itertuples():
    p = products(row)
    tpf = p[p.productFilename.str.contains("targ.fits", regex=False)]
    lc = tpf[tpf.productFilename.str.contains("lpd-targ")]
    if len(lc) == 0:
        lc = tpf[~tpf.productFilename.str.contains("spd-targ")]
    sn = cat.loc[row.sn_id]
    for pr in lc.itertuples():
        jobs.append(dict(sn_id=row.sn_id, obs_collection=row.obs_collection, obs_id=row.obs_id,
                         target_name=row.target_name, provenance_name=row.provenance_name,
                         sequence_number=row.sequence_number, proposal_id=row.proposal_id,
                         cone_dist_arcsec=row.distance, filename=pr.productFilename, dataURI=pr.dataURI,
                         size=pr.size, ra=sn.ra_deg, dec=sn.dec_deg, disc_mjd=sn.disc_mjd))
J = pd.DataFrame(jobs)
print("TPF files to consider:", len(J))


def fetch(j):
    return j["filename"], download(j["dataURI"], FC / j["filename"])


with ThreadPoolExecutor(max_workers=6) as ex:
    for f in as_completed([ex.submit(fetch, j) for j in jobs]):
        fn, st = f.result()
        if st not in ("ok", "cached"):
            print("download", fn, st)

rows = []
for j in jobs:
    fn = FC / j["filename"]
    rec = dict(j)
    try:
        with fits.open(fn) as h:
            hdr0 = h[0].header
            ap = h[2]
            apd = ap.data
            w = WCS(ap.header)
            col, row_ = w.all_world2pix([[j["ra"], j["dec"]]], 0)[0]
            ny, nx = apd.shape
            ci, ri = int(round(col)), int(round(row_))
            inside = (0 <= ci < nx) and (0 <= ri < ny)
            rec.update(quarter=hdr0.get("QUARTER"), campaign=hdr0.get("CAMPAIGN"), channel=hdr0.get("CHANNEL"),
                       module=hdr0.get("MODULE"), output=hdr0.get("OUTPUT"), kepid=hdr0.get("KEPLERID"),
                       object=hdr0.get("OBJECT"), tstart_mjd=hdr0.get("TSTART", np.nan) + 54832.5 if hdr0.get("TSTART") is not None else np.nan,
                       tstop_mjd=hdr0.get("TSTOP", np.nan) + 54832.5 if hdr0.get("TSTOP") is not None else np.nan,
                       ncols=nx, nrows=ny, col=float(col), row=float(row_), crpix1=ap.header.get("CRPIX1"),
                       crpix2=ap.header.get("CRPIX2"), inside_stamp=inside)
            if inside:
                a = int(apd[ri, ci])
                rec["aperture_value"] = a
                rec["collected_bit1"] = bool(a & 1)
                fl = h[1].data["FLUX"]
                pix = fl[:, ri, ci]
                rec["n_cadences"] = len(pix)
                rec["n_finite_flux"] = int(np.isfinite(pix).sum())
                rec["on_collected_pixel"] = bool((a & 1) and np.isfinite(pix).sum() > 0)
            else:
                # distance in pixels from the stamp edge
                dc = max(0 - col, col - (nx - 1), 0)
                dr = max(0 - row_, row_ - (ny - 1), 0)
                rec["dist_outside_pix"] = float(np.hypot(dc, dr))
                rec["on_collected_pixel"] = False
            # cadence
            t = h[1].data["TIME"]
            dt = np.nanmedian(np.diff(t))
            rec["cadence_min"] = float(dt * 1440)
            # time overlap of this file with SN window
            tt = t[np.isfinite(t)] + 54832.5
            rec["file_mjd_min"] = float(tt.min()) if len(tt) else np.nan
            rec["file_mjd_max"] = float(tt.max()) if len(tt) else np.nan
            rec["file_time_overlap"] = bool(len(tt) and tt.min() <= j["disc_mjd"] + 15 and tt.max() >= j["disc_mjd"] - 30)
    except Exception as e:
        rec["error"] = repr(e)
    rows.append(rec)

R = pd.DataFrame(rows)
R = R.drop(columns=["ra", "dec"])
R.to_csv(ROOT / "kepler_k2_pixel_check.csv", index=False)
pd.set_option("display.width", 250)
show = [c for c in ["sn_id", "obs_collection", "target_name", "filename", "campaign", "quarter", "cadence_min",
                    "file_mjd_min", "file_mjd_max", "file_time_overlap", "ncols", "nrows", "col", "row",
                    "inside_stamp", "dist_outside_pix", "aperture_value", "collected_bit1", "n_finite_flux",
                    "on_collected_pixel", "proposal_id", "error"] if c in R.columns]
for r in R.sort_values(["sn_id", "file_mjd_min"])[show].itertuples(index=False):
    print(" ".join(str(x) for x in r))
hits = R[R.on_collected_pixel == True]
print("SN with >=1 on-pixel TPF:", sorted(hits.sn_id.unique()))
