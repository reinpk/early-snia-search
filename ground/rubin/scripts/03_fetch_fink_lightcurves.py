#!/usr/bin/env python3
"""Fetch Rubin alert DIA sources and DIA forced photometry from the public Fink/LSST API.

Input: cache/fink_conesearch_matches.csv
Outputs: cache/fink_sources.csv, cache/fink_forced.csv (JSON responses cached in cache/fink_lc/).
Fluxes are in nJy (AB zeropoint 31.4).
"""
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache"
LC = CACHE / "fink_lc"
LC.mkdir(exist_ok=True)
B = "https://api.lsst.fink-portal.org/api/v1"


def post(endpoint, oid):
    fn = LC / f"{endpoint}_{oid}.json"
    if fn.exists():
        return json.loads(fn.read_text())
    for attempt in range(4):
        try:
            r = requests.post(f"{B}/{endpoint}", json={"diaObjectId": str(oid)}, timeout=120)
            if r.status_code == 200:
                d = r.json()
                if isinstance(d, list):
                    fn.write_text(json.dumps(d))
                    return d
        except Exception:  # noqa: BLE001
            pass
        time.sleep(3 * (attempt + 1))
    return None


def main():
    m = pd.read_csv(CACHE / "fink_conesearch_matches.csv", dtype={"sn_id": str, "r:diaObjectId": str})
    src, fp = [], []
    fail = []
    for i, row in enumerate(m.itertuples(index=False)):
        oid = getattr(row, "_2") if hasattr(row, "_2") else None
        oid = str(m["r:diaObjectId"].iloc[i])
        sid = m["sn_id"].iloc[i]
        s = post("sources", oid)
        f = post("fp", oid)
        if s is None or f is None:
            fail.append(oid)
        for o in s or []:
            o = dict(o); o["sn_id"] = sid; o["match_diaObjectId"] = oid; src.append(o)
        for o in f or []:
            o = dict(o); o["sn_id"] = sid; o["match_diaObjectId"] = oid; fp.append(o)
        if (i + 1) % 20 == 0:
            print(i + 1, "of", len(m), flush=True)
    pd.DataFrame(src).to_csv(CACHE / "fink_sources.csv", index=False)
    pd.DataFrame(fp).to_csv(CACHE / "fink_forced.csv", index=False)
    print("objects", len(m), "sources", len(src), "forced", len(fp), "failed", fail)


if __name__ == "__main__":
    main()
