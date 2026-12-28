#!/usr/bin/env python3
"""Download the MAST CAOM list of all Kepler and K2 time-series observations (metadata only).

Output: raw/mast_kepler_k2_timeseries_obs.csv
"""
from pathlib import Path

from astroquery.mast import Observations

ROOT = Path(__file__).resolve().parents[1]
Observations.TIMEOUT = 900
r = Observations.query_criteria(obs_collection=["Kepler", "K2"], dataproduct_type="timeseries")
d = r.to_pandas()
d.to_csv(ROOT / "raw" / "mast_kepler_k2_timeseries_obs.csv", index=False)
print("rows", len(d))
print(d.groupby(["obs_collection", "provenance_name"]).size().to_string())
