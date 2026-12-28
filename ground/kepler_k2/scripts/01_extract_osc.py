#!/usr/bin/env python3
"""Extract one metadata row per Open Supernova Catalog event (astrocats GitHub, 2005-2019 repos).

Output: raw/osc_meta_2005_2019.csv
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OSC = ROOT / "raw" / "osc"


def vals(lst):
    out = []
    if isinstance(lst, list):
        for x in lst:
            if isinstance(x, dict) and "value" in x:
                out.append(str(x["value"]))
    return out


def first(lst):
    v = vals(lst)
    return v[0] if v else ""


rows = []
for d in sorted(OSC.glob("sne-*")):
    for f in sorted(d.glob("*.json")):
        try:
            j = json.load(open(f))
        except Exception as e:  # noqa: BLE001
            print("bad json", f, e)
            continue
        for key, ev in j.items():
            if not isinstance(ev, dict):
                continue
            rows.append({
                "osc_file": f"{d.name}/{f.name}",
                "osc_name": ev.get("name", key),
                "aliases": ";".join(vals(ev.get("alias"))),
                "ra": first(ev.get("ra")),
                "dec": first(ev.get("dec")),
                "claimedtypes": ";".join(vals(ev.get("claimedtype"))),
                "discoverdate": first(ev.get("discoverdate")),
                "maxdate": first(ev.get("maxdate")),
                "redshift": first(ev.get("redshift")),
                "all_redshift": ";".join(vals(ev.get("redshift"))),
                "host": first(ev.get("host")),
                "hostredshift": first(ev.get("hostredshift")),
            })
df = pd.DataFrame(rows)
df.to_csv(ROOT / "raw" / "osc_meta_2005_2019.csv", index=False)
print(len(df), "events")
