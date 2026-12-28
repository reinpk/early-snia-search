#!/usr/bin/env python3
"""Fetch Pan-STARRS DR2 mean catalog (radius 0.25 deg) for all 16 HSC batch targets."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time
import pandas as pd
import requests

ROOT = Path('/workspace/early-snia-ground')
BATCH = ROOT / 'data' / 'hsc_batch'
URL = 'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
COLS = 'objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,rMeanKronMag,iMeanKronMag'


def fetch_one(row):
    tdir = BATCH / row.sn_id
    tdir.mkdir(parents=True, exist_ok=True)
    out = tdir / 'ps1_dr2.csv'
    if out.exists() and out.stat().st_size > 2000:
        df = pd.read_csv(out)
        return row.sn_id, 'cached', len(df)
    params = {
        'ra': f'{row.ra_deg:.6f}',
        'dec': f'{row.dec_deg:.6f}',
        'radius': '0.25',
        'nDetections.gte': '2',
        'columns': f'[{COLS}]',
        'pagesize': '50000',
    }
    for attempt in range(4):
        try:
            r = requests.get(URL, params=params, timeout=60)
            if r.ok and len(r.text) > 100 and 'raMean' in r.text[:300]:
                out.write_text(r.text)
                df = pd.read_csv(out)
                return row.sn_id, 'ok', len(df)
        except Exception as e:
            err = str(e)
        time.sleep(2 * (attempt + 1))
    return row.sn_id, 'failed', 0


def main():
    df = pd.read_csv(ROOT / 'results' / 'hsc_batch_summary.csv')
    with ThreadPoolExecutor(6) as ex:
        res = list(ex.map(fetch_one, df.itertuples()))
    for sid, st, n in res:
        print(f'  {sid:10s}: {st:8s} ({n} PS1 sources)', flush=True)
    n_ok = sum(1 for _, st, n in res if n > 50)
    print(f'Fetched PS1 DR2 for {n_ok}/{len(res)} targets.')


if __name__ == '__main__':
    main()
