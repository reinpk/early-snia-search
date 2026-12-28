#!/usr/bin/env python3
"""Cone-search every catalog SN Ia in the public ALeRCE LSST database.

Endpoint: https://api-lsst.alerce.online/lightcurve_api/conesearch/objects_by_coordinates (no login).
Radius: 5 arcsec (API radius unit is degrees). Keeps LSST objects only.
The Fink cone search missed some known Rubin objects, so ALeRCE is the primary cross-match.
Checkpoint: cache/alerce_conesearch_checkpoint.csv
Output: cache/alerce_conesearch_matches.csv
"""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CAT = ROOT / "catalog" / "rubin_snia_catalog_2024_2026.csv"
CKPT = ROOT / "cache" / "alerce_conesearch_checkpoint.csv"
OUT = ROOT / "cache" / "alerce_conesearch_matches.csv"
URL = "https://api-lsst.alerce.online/lightcurve_api/conesearch/objects_by_coordinates"
RADIUS_DEG = 5.0 / 3600.0


def query(row):
    params = {"ra": row.ra_deg, "dec": row.dec_deg, "radius": RADIUS_DEG, "neighbors": 50}
    err = ""
    for attempt in range(5):
        try:
            r = requests.get(URL, params=params, timeout=120)
            if r.status_code == 200:
                d = r.json()
                if isinstance(d, list):
                    return row.sn_id, "ok", [o for o in d if o.get("survey_id") == "lsst"]
            err = f"HTTP {r.status_code}"
        except Exception as e:  # noqa: BLE001
            err = type(e).__name__
        time.sleep(4 * (attempt + 1))
    return row.sn_id, "error:" + err, []


def main():
    cat = pd.read_csv(CAT, dtype={"sn_id": str})
    done = pd.read_csv(CKPT, dtype={"sn_id": str}) if CKPT.exists() else pd.DataFrame(columns=["sn_id", "status", "n_match", "payload"])
    ok_ids = set(done.loc[done.status == "ok", "sn_id"].astype(str))
    done = done[done.status == "ok"]
    todo = cat[~cat.sn_id.isin(ok_ids)]
    print("todo", len(todo), "done", len(done), flush=True)
    buf = []
    t0 = time.time()
    with ThreadPoolExecutor(4) as ex:
        for i, (sid, status, d) in enumerate(ex.map(query, todo.itertuples())):
            buf.append({"sn_id": sid, "status": status, "n_match": len(d), "payload": json.dumps(d)})
            if len(buf) >= 100:
                done = pd.concat([done, pd.DataFrame(buf)], ignore_index=True)
                done.to_csv(CKPT, index=False)
                buf = []
                print(i + 1, "elapsed %.0fs" % (time.time() - t0), flush=True)
    if buf:
        done = pd.concat([done, pd.DataFrame(buf)], ignore_index=True)
        done.to_csv(CKPT, index=False)
    rows = []
    for r in done.itertuples():
        for o in json.loads(r.payload):
            o = dict(o)
            o["sn_id"] = r.sn_id
            rows.append(o)
    pd.DataFrame(rows).to_csv(OUT, index=False)
    print(done.status.value_counts().to_string())
    print("SNe with >=1 LSST match:", int((done.n_match > 0).sum()), " matched objects:", len(rows))


if __name__ == "__main__":
    main()
