#!/usr/bin/env python3
"""Step 2: MAST cone search (90 arcsec) for Kepler/K2 observations around each pre-filtered SN.

Queries every unique SN in kepler_k2_prefilter.csv (plus a small list of control SNe).
Saves:
  raw/mast_cone_all_<sn>.csv    all MAST rows (any mission) for audit
  kepler_k2_cone_matches.csv   Kepler/K2 rows, with time-overlap flag
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
from astroquery.mast import Observations

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "raw" / "cone"
CACHE.mkdir(parents=True, exist_ok=True)
Observations.TIMEOUT = 300

pre = pd.read_csv(ROOT / "kepler_k2_prefilter.csv")
cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv")
sns = pre.drop_duplicates("sn_id")[["sn_id", "ra_deg", "dec_deg", "disc_mjd"]].copy()
sns["control"] = False
# Control SNe: known K2 SNe Ia that the footprint/time pre-filter did not keep.
ctrl_ids = [s for s in ["2016jhr", "2017fzw"] if s not in set(sns.sn_id)]
ctrl = cat[cat.sn_id.isin(ctrl_ids)][["sn_id", "ra_deg", "dec_deg", "disc_mjd"]].copy()
ctrl["control"] = True
sns = pd.concat([sns, ctrl], ignore_index=True)


def safe(s):
    return "".join(ch if ch.isalnum() else "_" for ch in str(s))


def query(row):
    fn = CACHE / f"mast_cone_all_{safe(row.sn_id)}.csv"
    if fn.exists():
        return row.sn_id, pd.read_csv(fn), 0.0, "cached"
    last = None
    for attempt in range(4):
        t = time.time()
        try:
            r = Observations.query_region(f"{row.ra_deg} {row.dec_deg}", radius="0.025 deg")
            d = r.to_pandas() if len(r) else pd.DataFrame()
            d.to_csv(fn, index=False)
            return row.sn_id, d, time.time() - t, "ok"
        except Exception as e:  # retry politely
            last = e
            time.sleep(5 * (attempt + 1))
    return row.sn_id, None, 0.0, f"FAILED {last}"


results = {}
with ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(query, r) for r in sns.itertuples()]
    for f in as_completed(futs):
        sid, d, dt, st = f.result()
        results[sid] = d
        print(f"{sid}: {st} rows={None if d is None else len(d)} sec={dt:.1f}", flush=True)

out = []
summary = []
for r in sns.itertuples():
    d = results.get(r.sn_id)
    if d is None or len(d) == 0:
        summary.append(dict(sn_id=r.sn_id, control=r.control, n_mast_all=0 if d is not None else -1, n_kepler_k2=0, n_kk_timeseries=0, n_kk_ts_timeoverlap=0))
        continue
    k = d[d.obs_collection.isin(["Kepler", "K2"])].copy()
    ts = k[k.dataproduct_type == "timeseries"]
    # time overlap: [t_min, t_max] overlaps [disc-30, disc+15]
    ov = (ts.t_min <= r.disc_mjd + 15) & (ts.t_max >= r.disc_mjd - 30) if len(ts) else pd.Series([], dtype=bool)
    summary.append(dict(sn_id=r.sn_id, control=r.control, n_mast_all=len(d), n_kepler_k2=len(k),
                        n_kk_timeseries=len(ts), n_kk_ts_timeoverlap=int(ov.sum()) if len(ts) else 0))
    if len(k):
        k.insert(0, "sn_id", r.sn_id)
        k.insert(1, "control", r.control)
        k.insert(2, "sn_disc_mjd", r.disc_mjd)
        k["time_overlap"] = (k.t_min <= r.disc_mjd + 15) & (k.t_max >= r.disc_mjd - 30)
        out.append(k)

cols_first = ["sn_id", "control", "sn_disc_mjd", "obs_collection", "obs_id", "target_name", "dataproduct_type",
              "provenance_name", "t_min", "t_max", "time_overlap", "s_ra", "s_dec", "distance", "sequence_number",
              "proposal_id", "proposal_pi", "obs_title", "obsid", "dataURL"]
if out:
    m = pd.concat(out, ignore_index=True)
    cols = [c for c in cols_first if c in m.columns] + [c for c in m.columns if c not in cols_first]
    m = m[cols].sort_values(["sn_id", "t_min"])
else:
    m = pd.DataFrame(columns=cols_first)
m.to_csv(ROOT / "kepler_k2_cone_matches.csv", index=False)
s = pd.DataFrame(summary)
s.to_csv(ROOT / "kepler_k2_cone_summary.csv", index=False)
print(s.to_string(index=False))
print("cone match rows", len(m))
