#!/usr/bin/env python3
"""Download 41x41 TESS FFI cutouts from MAST TESScut for the Phase 2 targets."""
import sys
import time
from pathlib import Path

import pandas as pd
from astroquery.mast import Tesscut
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "cutouts"
SIZE = 41

TARGETS = {
    "SN 2023bee": [61],
    "SN 2026ayz": [99],
    "SN 2025yii": [97],
    "SN 2026gvk": [100, 101],
    "SN 2026amms": [111],
    "SN 2026afco": [109],
    "SN 2025siq": [94],
    "SN 2025wmj": [95],
    "SN 2021dov": [34],
    "SN 2022abwi": [59],
    "SN 2023hym": [65],
    "SN 2023bsr": [61, 62],
}


def main(only=None):
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv").set_index("iau_name")
    for name, sectors in TARGETS.items():
        if only and name not in only:
            continue
        ra, dec = float(cat.loc[name, "ra_deg"]), float(cat.loc[name, "dec_deg"])
        tag = name.replace(" ", "")
        d = OUT / tag
        d.mkdir(parents=True, exist_ok=True)
        for s in sectors:
            existing = list(d.glob(f"tess-s{s:04d}-*_astrocut.fits"))
            if existing:
                print(name, s, "already downloaded", existing[0].name, flush=True)
                continue
            ok = False
            for attempt in range(4):
                try:
                    t0 = time.time()
                    Tesscut.download_cutouts(coordinates=SkyCoord(ra * u.deg, dec * u.deg),
                                             size=SIZE, sector=s, path=str(d))
                    got = list(d.glob(f"tess-s{s:04d}-*_astrocut.fits"))
                    print(name, s, "ok" if got else "no file", f"{time.time()-t0:.0f}s",
                          [g.name for g in got], flush=True)
                    ok = bool(got)
                    if ok:
                        break
                except Exception as e:  # noqa: BLE001
                    print(name, s, "attempt", attempt, "error", str(e)[:200], flush=True)
                    time.sleep(10 * (attempt + 1))
            if not ok:
                print(name, s, "FAILED", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] or None)
