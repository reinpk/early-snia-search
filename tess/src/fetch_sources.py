#!/usr/bin/env python3
"""Download the public source tables used to build the nearby SN Ia catalog.

Sources (no API key required):
  * ZTF Bright Transient Survey explorer CSV (all subsamples, with discovery dates)
  * Rochester Astronomy / David Bishop Latest Supernovae yearly archives 2020-2026
    and the current supernova.html page (recent months)
  * MIT TESS FFI observation times and orbit times
  * STScI MAST TESS data release notes page (latest released sector)

Raw files go to data/raw/. A provenance log is written to data/raw/fetch_log.csv.
"""
import csv
import datetime as dt
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "Mozilla/5.0 (early-snia-tess catalog builder; research use)"}

SOURCES = [
    ("bts_all.csv",
     "https://sites.astro.caltech.edu/ztf/bts/explorer.php?f=s&subsample=all&format=csv&showdiscdate=y&discname=y"),
]
for y in range(2020, 2027):
    SOURCES.append((f"rochester_sn{y}.html", f"https://www.rochesterastronomy.org/sn{y}/"))
SOURCES += [
    ("rochester_latest.html", "https://www.rochesterastronomy.org/supernova.html"),
    ("TESS_FFI_observation_times.csv", "https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv"),
    ("TESS_orbit_times.csv", "https://tess.mit.edu/public/files/TESS_orbit_times.csv"),
    ("tess_drn.html", "https://archive.stsci.edu/tess/tess_drn.html"),
    ("tns_public_objects.csv.zip",
     "https://www.wis-tns.org/sites/default/files/tns_public_objects/tns_public_objects.csv.zip"),
]


def main():
    log = []
    for fname, url in SOURCES:
        t = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
        try:
            r = requests.get(url, headers=UA, timeout=300)
            status = r.status_code
            if r.ok:
                (RAW / fname).write_bytes(r.content)
                if fname.endswith(".zip"):
                    import zipfile
                    with zipfile.ZipFile(RAW / fname) as z:
                        z.extractall(RAW)
            size = len(r.content)
        except Exception as e:  # noqa: BLE001
            status, size = f"error: {e}", 0
        print(f"{fname}: {status} {size} bytes")
        log.append({"file": fname, "url": url, "retrieved_utc": t, "http_status": status, "bytes": size})
    with open(RAW / "fetch_log.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(log[0].keys()))
        w.writeheader()
        w.writerows(log)


if __name__ == "__main__":
    main()
