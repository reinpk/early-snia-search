#!/usr/bin/env python3
"""Cone-search every catalog SN Ia in the public Fink/LSST alert database.

Endpoint: https://api.lsst.fink-portal.org/api/v1/conesearch (no login).
Radius: 5 arcsec. No date filter (the date filter returned HTTP 500 in tests).
Checkpoints to cache/fink_conesearch_checkpoint.csv so the run can resume.
Output: cache/fink_conesearch_matches.csv (one row per matched Rubin diaObject).
"""
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CAT = ROOT / "catalog" / "rubin_snia_catalog_2024_2026.csv"
CKPT = ROOT / "cache" / "fink_conesearch_checkpoint.csv"
OUT = ROOT / "cache" / "fink_conesearch_matches.csv"
URL = "https://api.lsst.fink-portal.org/api/v1/conesearch"
RADIUS = 5.0
COLS = ("r:diaObjectId,r:ra,r:dec,r:band,r:midpointMjdTai,r:psfFlux,r:psfFluxErr,r:snr,"
        "r:nDiaSources,f:firstDiaSourceMjdTaiFink,r:isNegative,r:observation_reason")


def query(row):
    body = {"ra": str(row.ra_deg), "dec": str(row.dec_deg), "radius": str(RADIUS), "columns": COLS, "n": "50"}
    for attempt in range(4):
        try:
            r = requests.post(URL, json=body, timeout=120)
            if r.status_code == 200:
                d = r.json()
                if isinstance(d, list):
                    return row.sn_id, "ok", d
            err = f"HTTP {r.status_code}"
        except Exception as e:  # noqa: BLE001
            err = type(e).__name__
        time.sleep(3 * (attempt + 1))
    return row.sn_id, "error:" + err, []


def main():
    cat = pd.read_csv(CAT)
    done = pd.read_csv(CKPT, dtype={"sn_id": str}) if CKPT.exists() else pd.DataFrame(columns=["sn_id", "status", "n_match", "payload"])
    todo = cat[~cat.sn_id.astype(str).isin(done.sn_id.astype(str))]
    print("todo", len(todo), "done", len(done), flush=True)
    buf = []
    t0 = time.time()
    with ThreadPoolExecutor(6) as ex:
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
    print("SNe with >=1 match:", int((done.n_match > 0).sum()), " matched objects:", len(rows))


if __name__ == "__main__":
    main()
