#!/usr/bin/env python3
"""Fetch Rubin DIA detections and DIA forced photometry from the public ALeRCE LSST API.

Input: cache/alerce_conesearch_matches.csv
Outputs: cache/alerce_detections.csv, cache/alerce_forced.csv (JSON cached in cache/alerce_lc/).
Fluxes are in nJy (AB zeropoint 31.4).
"""
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache"
LC = CACHE / "alerce_lc"
LC.mkdir(exist_ok=True)
A = "https://api-lsst.alerce.online/lightcurve_api"


def get(endpoint, oid):
    fn = LC / f"{endpoint}_{oid}.json"
    if fn.exists():
        return json.loads(fn.read_text())
    for attempt in range(5):
        try:
            r = requests.get(f"{A}/{endpoint}", params={"survey_id": "lsst", "oid": oid}, timeout=120)
            if r.status_code == 200:
                d = r.json()
                if isinstance(d, list):
                    fn.write_text(json.dumps(d))
                    return d
        except Exception:  # noqa: BLE001
            pass
        time.sleep(4 * (attempt + 1))
    return None


def main():
    m = pd.read_csv(CACHE / "alerce_conesearch_matches.csv", dtype={"sn_id": str, "objectId": str})
    det, fp, fail = [], [], []
    for i, row in m.iterrows():
        oid, sid = row["objectId"], row["sn_id"]
        d = get("detections", oid)
        f = get("forced-photometry", oid)
        if d is None or f is None:
            fail.append(oid)
        for o in d or []:
            o = dict(o); o["sn_id"] = sid; o["match_objectId"] = oid; det.append(o)
        for o in f or []:
            o = dict(o); o["sn_id"] = sid; o["match_objectId"] = oid; fp.append(o)
    pd.DataFrame(det).to_csv(CACHE / "alerce_detections.csv", index=False)
    pd.DataFrame(fp).to_csv(CACHE / "alerce_forced.csv", index=False)
    print("objects", len(m), "detections", len(det), "forced", len(fp), "failed", fail)


if __name__ == "__main__":
    main()
