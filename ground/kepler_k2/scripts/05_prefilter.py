#!/usr/bin/env python3
"""Step 1: Kepler prime + K2 campaign footprint and time pre-filter.

Input:  snia_catalog_2009_2018.csv (already built; not rebuilt here)
Fields: raw/k2-campaign-parameters.json (KeplerGO/K2fov, official campaign boresights)
Output: kepler_k2_prefilter.csv
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
cat = pd.read_csv(ROOT / "snia_catalog_2009_2018.csv")
fields = json.load(open(ROOT / "raw" / "k2-campaign-parameters.json"))

RADIUS = 9.5  # deg
rows = []
# Kepler prime
rows.append(dict(field="KeplerPrime", campaign=-1, ra=290.6667, dec=44.5000,
                 start_mjd=54953.0, end_mjd=56423.0))
for c in list(range(0, 20)) + [20]:
    f = fields[f"c{c}"]
    rows.append(dict(field=f"K2C{c:02d}", campaign=c, ra=f["ra"] % 360, dec=f["dec"],
                     start_mjd=Time(f["start"]).mjd, end_mjd=Time(f["stop"]).mjd))
fld = pd.DataFrame(rows)
fld.to_csv(ROOT / "kepler_k2_fields.csv", index=False)
print(fld.to_string(index=False))

sn = SkyCoord(cat.ra_deg.values * u.deg, cat.dec_deg.values * u.deg)
keep = []
for _, f in fld.iterrows():
    fc = SkyCoord(f.ra * u.deg, f.dec * u.deg)
    sep = sn.separation(fc).deg
    spatial = sep <= RADIUS
    # field window [start-15, end+30] overlaps SN window [disc-30, disc+10]
    t_ok = ((f.start_mjd - 15) <= (cat.disc_mjd + 10)) & ((f.end_mjd + 30) >= (cat.disc_mjd - 30))
    m = spatial & t_ok.values
    print(f"{f.field}: spatial {int(spatial.sum())}, spatial+time {int(m.sum())}")
    for i in np.where(m)[0]:
        keep.append(dict(idx=i, field=f.field, campaign=int(f.campaign), sep_deg=round(float(sep[i]), 3),
                         field_start_mjd=f.start_mjd, field_end_mjd=f.end_mjd))
k = pd.DataFrame(keep)
out = cat.loc[k.idx].reset_index(drop=True)
out.insert(0, "field", k.field.values)
out.insert(1, "campaign", k.campaign.values)
out.insert(2, "sep_boresight_deg", k.sep_deg.values)
out["field_start_mjd"] = k.field_start_mjd.values
out["field_end_mjd"] = k.field_end_mjd.values
out = out.sort_values(["sn_id", "field"]).reset_index(drop=True)
out.to_csv(ROOT / "kepler_k2_prefilter.csv", index=False)
main = out[out.campaign <= 19]
print("prefilter rows (SN x field), incl C20:", len(out), " unique SNe:", out.sn_id.nunique())
print("prefilter rows C0-19 + prime:", len(main), " unique SNe:", main.sn_id.nunique())
print(out[["sn_id", "all_names", "sn_type", "field", "sep_boresight_deg", "z", "dist_mpc", "disc_date_utc", "disc_mjd"]].to_string(index=False))
