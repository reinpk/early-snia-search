#!/usr/bin/env python3
"""Download public DECam instcal image metadata from the NOIRLab Astro Data Archive.

Endpoint: POST https://astroarchive.noirlab.edu/api/adv_search/find/?limit=0
One request per calendar month, 2020-11 to 2026-12.
Output: data/decam_meta/decam_instcal_YYYY-MM.csv and data/decam_meta/decam_instcal_all.csv
"""
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "decam_meta"
OUT.mkdir(parents=True, exist_ok=True)
URL = "https://astroarchive.noirlab.edu/api/adv_search/find/"
FIELDS = ["md5sum", "archive_filename", "ra_center", "dec_center", "dateobs_center", "exposure", "ifilter",
          "proposal", "release_date", "seeing", "CORN1RA", "CORN1DEC", "CORN2RA", "CORN2DEC",
          "CORN3RA", "CORN3DEC", "CORN4RA", "CORN4DEC", "OBJECT"]


def months():
    y, m = 2020, 11
    while (y, m) <= (2026, 12):
        yield y, m
        m += 1
        if m == 13:
            y, m = y + 1, 1


def fetch(ym):
    y, m = ym
    y2, m2 = (y + 1, 1) if m == 12 else (y, m + 1)
    path = OUT / f"decam_instcal_{y}-{m:02d}.csv"
    if path.exists() and path.stat().st_size > 100:
        return path, "cached"
    body = {"outfields": FIELDS, "search": [
        ["instrument", "decam"], ["proc_type", "instcal"], ["prod_type", "image"], ["obs_type", "object"],
        ["dateobs_center", f"{y}-{m:02d}-01", f"{y2}-{m2:02d}-01"]]}
    for attempt in range(4):
        try:
            r = requests.post(URL, json=body, params={"limit": 0, "format": "csv"}, timeout=900)
            if r.ok:
                df = pd.read_csv(io.StringIO(r.text))
                df = df[[c for c in df.columns if not c.startswith("file:")]]
                df.to_csv(path, index=False)
                return path, f"ok {len(df)}"
            msg = f"http {r.status_code}"
        except Exception as e:  # noqa: BLE001
            msg = f"error {e}"
        time.sleep(5 * (attempt + 1))
    return path, msg


def main():
    with ThreadPoolExecutor(4) as ex:
        for path, status in ex.map(fetch, list(months())):
            print(path.name, status, flush=True)
    parts = [pd.read_csv(p) for p in sorted(OUT.glob("decam_instcal_????-??.csv"))]
    allev = pd.concat(parts, ignore_index=True).drop_duplicates("md5sum")
    allev.to_csv(OUT / "decam_instcal_all.csv", index=False)
    print("total rows", len(allev))


if __name__ == "__main__":
    main()
