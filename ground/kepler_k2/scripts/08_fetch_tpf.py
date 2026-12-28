#!/usr/bin/env python3
"""Step 3a: fetch long-cadence TPF files for the 32 time-overlapping Kepler/K2
timeseries cone-match rows (after HLSP de-dup).

The MAST invoke API (Mast.Caom.Products) timed out from this box on 2026-12-28,
so TPF files are taken from the public MAST archive file tree at
https://archive.stsci.edu/missions/{k2,kepler}/target_pixel_files/ .
Every HTTP call uses requests with an explicit timeout. Progress is printed
line by line with flush=True.

Output: tpf_download_manifest.csv, files in fits_cache/
"""
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
FC = ROOT / "fits_cache"
FC.mkdir(exist_ok=True)
ARCH = "https://archive.stsci.edu"

m = pd.read_csv(ROOT / "kepler_k2_cone_matches.csv")
ts = m[(m.dataproduct_type == "timeseries") & (m.time_overlap)].copy()
ts["is_hlsp"] = ts.provenance_name.astype(str).str.startswith("hlsp")
keep = []
for key, g in ts.groupby(["sn_id", ts.target_name.astype(str).str.extract(r"(\d+)")[0], "sequence_number"], dropna=False):
    off = g[~g.is_hlsp]
    keep.append(off if len(off) else g)
ts = pd.concat(keep, ignore_index=True)
print("time-overlap timeseries rows after HLSP de-dup:", len(ts), flush=True)


def get(url, timeout=30, tries=3):
    err = None
    for a in range(tries):
        try:
            r = requests.get(url, timeout=timeout)
            return r
        except Exception as e:
            err = e
            print(f"  retry {a+1} {url}: {e!r}", flush=True)
            time.sleep(3)
    raise err


def download(url, dest, timeout=30, tries=3):
    if dest.exists() and dest.stat().st_size > 0:
        return "cached", dest.stat().st_size
    tmp = dest.with_suffix(dest.suffix + ".part")
    err = None
    for a in range(tries):
        try:
            with requests.get(url, timeout=timeout, stream=True) as r:
                if r.status_code != 200:
                    return f"HTTP {r.status_code}", 0
                n = 0
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
                        n += len(chunk)
            tmp.rename(dest)
            return "ok", n
        except Exception as e:
            err = e
            print(f"  retry {a+1} {url}: {e!r}", flush=True)
            time.sleep(3)
    return f"FAILED {err!r}", 0


rows = []
for row in ts.itertuples():
    tid = re.search(r"(\d+)", str(row.target_name)).group(1)
    if row.obs_collection == "K2":
        camp = int(row.sequence_number)
        # directory layout from the MAST dataURL of the light curve
        mm = re.search(r"lightcurves/(c\d+)/(\d+)/(\d+)/", str(row.dataURL))
        cdir, d1, d2 = mm.group(1), mm.group(2), mm.group(3)
        base = f"{ARCH}/missions/k2/target_pixel_files/{cdir}/{d1}/{d2}/"
        listing = get(base, timeout=30).text
        names = sorted(set(re.findall(r'href="([^"]*targ\.fits(?:\.gz)?)"', listing)))
        want = [n for n in names if n.startswith(f"ktwo{int(tid):09d}-")]
        lc = [n for n in want if "lpd-targ" in n]
        if not lc:
            lc = [n for n in want if "spd-targ" not in n]
        print(f"{row.sn_id} K2 C{camp} {tid}: dir files {len(names)}, matching TPF {lc}", flush=True)
        for n in lc:
            st, sz = download(base + n, FC / n)
            print(f"   {n}: {st} {sz}", flush=True)
            rows.append(dict(sn_id=row.sn_id, obsid=row.obsid, obs_collection="K2", target_name=row.target_name,
                             target_id=int(tid), campaign=camp, proposal_id=row.proposal_id,
                             cone_dist_arcsec=row.distance, sn_disc_mjd=row.sn_disc_mjd,
                             filename=n, url=base + n, status=st, size=sz))
        if not lc:
            rows.append(dict(sn_id=row.sn_id, obsid=row.obsid, obs_collection="K2", target_name=row.target_name,
                             target_id=int(tid), campaign=camp, proposal_id=row.proposal_id,
                             cone_dist_arcsec=row.distance, sn_disc_mjd=row.sn_disc_mjd,
                             filename="", url=base, status="NO_TPF_FOUND", size=0))
    else:
        base = f"{ARCH}/missions/kepler/target_pixel_files/{tid[:4]}/{int(tid):09d}/"
        listing = get(base, timeout=30).text
        names = sorted(set(re.findall(r'href="([^"]*lpd-targ\.fits(?:\.gz)?)"', listing)))
        print(f"{row.sn_id} Kepler {tid}: LC files {len(names)}", flush=True)
        for n in names:
            st, sz = download(base + n, FC / n)
            print(f"   {n}: {st} {sz}", flush=True)
            rows.append(dict(sn_id=row.sn_id, obsid=row.obsid, obs_collection="Kepler", target_name=row.target_name,
                             target_id=int(tid), campaign=-1, proposal_id=row.proposal_id,
                             cone_dist_arcsec=row.distance, sn_disc_mjd=row.sn_disc_mjd,
                             filename=n, url=base + n, status=st, size=sz))

D = pd.DataFrame(rows)
D.to_csv(ROOT / "tpf_download_manifest.csv", index=False)
print("manifest rows:", len(D), "status counts:", D.status.value_counts().to_dict(), flush=True)
