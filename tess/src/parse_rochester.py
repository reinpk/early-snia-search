#!/usr/bin/env python3
"""Parse David Bishop's Latest Supernovae pages (rochesterastronomy.org).

Reads the yearly archive pages sn2020/ ... sn2026/ plus the current
supernova.html page (which holds the most recent months before they are
moved into the yearly archive) and writes one row per listed object.

Output: data/rochester_parsed.csv
"""
import re
from pathlib import Path

import pandas as pd
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

ID_RE = re.compile(r"^(\d{4}[A-Z]*[a-z]*)$")


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_entry(obj_id, text, html, page):
    text = re.sub(r"\s+", " ", text).strip()
    rec = {"rochester_id": obj_id, "source_page": page, "raw_text": text[:1500]}
    # designation prefix: SN or AT
    m = re.match(r"(SN|AT)\s*" + re.escape(obj_id), text)
    rec["designation_prefix"] = m.group(1) if m else ""
    aliases = re.findall(r"\(=\s*([^)]+?)\s*\)", text)
    rec["aliases"] = ";".join(a.strip() for a in aliases)
    m = re.search(r"discovered\s+(\d{4}/\d{2}/\d{2}(?:\.\d+)?)", text)
    rec["disc_datestr"] = m.group(1) if m else ""
    # coordinates from wikisky link (decimal degrees)
    m = re.search(r"wikisky\.org/\?ra=([-+0-9.]+)&(?:amp;)?de=([-+0-9.]+)", html)
    if m:
        # The wikisky link stores RA in decimal HOURS and Dec in decimal degrees.
        rec["ra_deg"] = float(m.group(1)) * 15.0
        rec["dec_deg"] = float(m.group(2))
    else:
        rec["ra_deg"] = None
        rec["dec_deg"] = None
    m = re.search(r"Type\s+(.+?)(?=\s*\(z|\s*\(host|\s*\(References|\s*\(Possible|\s*$)", text)
    rec["type_raw"] = m.group(1).strip(" ,") if m else ""
    m = re.search(r"\(z=\s*([-+0-9.]+)", text)
    rec["z_sn"] = _num(m.group(1)) if m else None
    m = re.search(r"\(zhost=\s*([-+0-9.]+)", text)
    rec["z_host"] = _num(m.group(1)) if m else None
    m = re.search(r"\(host\s+(.+?)\s*\)", text)
    host = m.group(1).strip() if m else ""
    if not host:
        m = re.search(r"Found in\s+(.+?)\s+at R\.A\.", text)
        host = m.group(1).strip() if m else ""
    rec["host"] = host
    mags = re.findall(r"Mag\s+([<>]?\s*[0-9.]+)", text)
    rec["mag_strings"] = ";".join(x.replace(" ", "") for x in mags)
    return rec


def parse_page(path, page_label):
    soup = BeautifulSoup(open(path, encoding="latin-1"), "lxml")
    rows = []
    seen = set()
    # yearly archive format: <li id="2021abc"> ... </li>
    for li in soup.find_all("li", id=True):
        oid = li["id"].strip()
        if not ID_RE.match(oid):
            continue
        rows.append(parse_entry(oid, li.get_text(" ", strip=True), str(li), page_label))
        seen.add(oid)
    # current-page bright-SN format: <td> ... <a id="2026aaiv"> ... </td>
    for a in soup.find_all("a", id=True):
        oid = a["id"].strip()
        if not ID_RE.match(oid) or oid in seen:
            continue
        td = a.find_parent("td")
        if td is None:
            continue
        txt = td.get_text(" ", strip=True)
        if "discovered" not in txt:
            continue
        rows.append(parse_entry(oid, txt, str(td), page_label))
        seen.add(oid)
    return rows


def main():
    rows = []
    for y in range(2020, 2027):
        p = RAW / f"rochester_sn{y}.html"
        r = parse_page(p, f"rochesterastronomy.org/sn{y}/")
        print(p.name, len(r))
        rows.extend(r)
    p = RAW / "rochester_latest.html"
    r = parse_page(p, "rochesterastronomy.org/supernova.html")
    print(p.name, len(r))
    rows.extend(r)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "data" / "rochester_parsed.csv", index=False)
    print("total rows", len(df), "unique ids", df.rochester_id.nunique())


if __name__ == "__main__":
    main()
