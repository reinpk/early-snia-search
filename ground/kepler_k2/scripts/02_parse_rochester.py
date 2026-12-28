#!/usr/bin/env python3
"""Parse Rochester Astronomy yearly SN pages 2009-2018, keeping every list entry (IAU and survey names).

Coordinates: wikisky link when present (RA in decimal hours), else the sexagesimal R.A./Decl. in the text.
Inputs: raw/rochester_sn2009..2011.html (downloaded 2026-12-28),
        /workspace/early-snia-ground/data/rochester_pre2020/rochester_sn2012..2018.html
Output: raw/rochester_parsed_2009_2018_all.csv
"""
import re
from pathlib import Path

import pandas as pd
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
PRE = Path("/workspace/early-snia-ground/data/rochester_pre2020")

COORD_RE = re.compile(
    r"R\.A\.\s*=\s*(\d+)h\s*(\d+)m\s*([\d.]+)s\s*,?\s*Decl\.\s*=\s*([+-]?)\s*(\d+)\s*[\u00b0d]\s*(\d+)\s*['\u2032]\s*([\d.]+)")


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_entry(obj_id, text, html, page):
    text = re.sub(r"\s+", " ", text).strip()
    rec = {"rochester_id": obj_id, "source_page": page, "raw_text": text[:1500]}
    m = re.match(r"(SN|AT)\s*" + re.escape(obj_id), text)
    rec["designation_prefix"] = m.group(1) if m else ""
    rec["aliases"] = ";".join(a.strip() for a in re.findall(r"\(=\s*([^)]+?)\s*\)", text))
    m = re.search(r"discovered\s+(\d{4}/\d{2}/\d{2}(?:\.\d+)?)", text)
    rec["disc_datestr"] = m.group(1) if m else ""
    m = re.search(r"wikisky\.org/\?ra=([-+0-9.]+)&(?:amp;)?de=([-+0-9.]+)", html)
    rec["ra_deg"], rec["dec_deg"], rec["coord_from"] = None, None, ""
    if m:
        rec["ra_deg"] = float(m.group(1)) * 15.0
        rec["dec_deg"] = float(m.group(2))
        rec["coord_from"] = "wikisky"
    else:
        m = COORD_RE.search(text)
        if m:
            h, mi, s, sign, dd, dm, ds = m.groups()
            ra = (float(h) + float(mi) / 60 + float(s) / 3600) * 15.0
            dec = float(dd) + float(dm) / 60 + float(ds) / 3600
            if sign == "-":
                dec = -dec
            rec["ra_deg"], rec["dec_deg"], rec["coord_from"] = ra, dec, "text sexagesimal"
    m = re.search(r"Type\s+(.+?)(?=\s*\(z|\s*\(host|\s*\(References|\s*\(Possible|\s*$)", text)
    rec["type_raw"] = m.group(1).strip(" ,") if m else ""
    m = re.search(r"\(z=\s*([-+0-9.]+)", text)
    rec["z_sn"] = num(m.group(1)) if m else None
    m = re.search(r"\(zhost=\s*([-+0-9.]+)", text)
    rec["z_host"] = num(m.group(1)) if m else None
    m = re.search(r"\(host\s+(.+?)\s*\)", text)
    host = m.group(1).strip() if m else ""
    if not host:
        m = re.search(r"Found in\s+(.+?)\s+at R\.A\.", text)
        host = m.group(1).strip() if m else ""
    rec["host"] = host
    return rec


def parse_page(path, label):
    soup = BeautifulSoup(open(path, encoding="latin-1"), "lxml")
    rows = []
    for li in soup.find_all("li", id=True):
        oid = li["id"].strip()
        txt = li.get_text(" ", strip=True)
        if "discovered" not in txt and "Type" not in txt:
            continue
        rows.append(parse_entry(oid, txt, str(li), label))
    return rows


rows = []
for y in range(2009, 2019):
    p = ROOT / "raw" / f"rochester_sn{y}.html" if y <= 2011 else PRE / f"rochester_sn{y}.html"
    r = parse_page(p, f"rochesterastronomy.org/sn{y}/")
    print(y, len(r))
    rows.extend(r)
df = pd.DataFrame(rows)
df.to_csv(ROOT / "raw" / "rochester_parsed_2009_2018_all.csv", index=False)
print("total", len(df), "no coords", int(df.ra_deg.isna().sum()))
