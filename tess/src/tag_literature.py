#!/usr/bin/env python3
"""Tag TESS-matched SNe Ia by whether a TESS light curve is already public.

Evidence used (downloaded into data/raw/lit and data/raw/tesstransients):
  * Fausnaugh et al. 2023, ApJ 956, 108, VizieR J/ApJ/956/108 table 1
    (307 SNe Ia from the first 4 years of TESS).
  * Wang et al. 2023, arXiv:2305.03779 (SN 2023bee with TESS).
  * MIT TESS Transients pages (tess.mit.edu/public/tesstransients), supernova
    pages for sectors 1-92. These are public reduced TESS light curves, not a
    refereed paper, but the observation is already extracted.

in_tess_lit:
  yes       - in Fausnaugh et al. 2023 sample, Wang et al. 2023, or MIT TessTransients SN pages
  no        - matched sector <= 92, and not found in those sources
  uncertain - matched sector > 92 (MIT pages stop at sector 92) and no paper found

Output: data/tess_matched_snia.csv (adds columns)
        results/tess_matched_targets_ranked.csv
        results/unpublished_tess_candidates_ranked.csv
"""
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
LIT = DATA / "raw" / "lit"
TT = DATA / "raw" / "tesstransients"

# Manual checks recorded from the sources above. Keys are IAU names without "SN ".
PUBLISHED = {
    "2021soe": "Fausnaugh et al. 2023, ApJ 956, 108 (VizieR J/ApJ/956/108); MIT TessTransients sector 40",
    "2021udg": "Fausnaugh et al. 2023, ApJ 956, 108 (VizieR J/ApJ/956/108); MIT TessTransients sector 41",
    "2022fw": "Fausnaugh et al. 2023, ApJ 956, 108 (VizieR J/ApJ/956/108); MIT TessTransients sector 46",
    "2022eyw": "Fausnaugh et al. 2023, ApJ 956, 108 (VizieR J/ApJ/956/108); MIT TessTransients sector 49",
    "2023bee": "Wang et al. 2023, arXiv:2305.03779; MIT TessTransients sector 61",
}
MIT_PUBLIC = {
    "2022abwi": "MIT TessTransients sector 59 supernova page (public TESS light curve; not in Fausnaugh et al. 2023 table)",
    "2023bsr": "MIT TessTransients sector 62 supernova page (public TESS light curve)",
    "2023hym": "MIT TessTransients sector 65 supernova page (public TESS light curve)",
    "2023txv": "MIT TessTransients sector 69 supernova page (public TESS light curve)",
    "2024igg": "MIT TessTransients sector 77 supernova page (public TESS light curve)",
    "2025akv": "MIT TessTransients sector 88 supernova page (public TESS light curve)",
}


def verify_sources():
    """Confirm the manual tags against the downloaded source files."""
    fau = pd.read_csv(LIT / "fausnaugh2023_sample.csv", dtype=str)
    fau_ids = set(fau["id"].str.strip())
    for k in ["2021soe", "2021udg", "2022fw", "2022eyw"]:
        assert k in fau_ids, k
    wang = (LIT / "2305.03779.txt").read_text(errors="replace")
    assert "2023bee" in wang
    sn_pages = "\n".join(p.read_text(errors="replace") for p in (TT / "sectors").glob("*.html"))
    for k in MIT_PUBLIC:
        assert f">{k}<" in sn_pages, k
    return fau_ids, sn_pages


def main():
    fau_ids, sn_pages = verify_sources()
    m = pd.read_csv(DATA / "tess_matched_snia.csv")
    tags, refs = [], []
    for r in m.itertuples():
        rid = r.iau_name.replace("SN ", "")
        if rid in PUBLISHED:
            tags.append("yes")
            refs.append(PUBLISHED[rid])
        elif rid in MIT_PUBLIC:
            tags.append("yes")
            refs.append(MIT_PUBLIC[rid])
        elif rid in fau_ids or f">{rid}<" in sn_pages:
            tags.append("yes")
            refs.append("found in downloaded literature/MIT pages during verification")
        elif int(r.sector) <= 92:
            tags.append("no")
            refs.append("not in Fausnaugh et al. 2023 VizieR sample and not on MIT TessTransients sector pages 1-92")
        else:
            tags.append("uncertain")
            refs.append("no TESS paper found by search; MIT TessTransients pages only cover sectors 1-92")
    m["in_tess_lit"] = tags
    m["lit_ref"] = refs
    m.to_csv(DATA / "tess_matched_snia.csv", index=False)

    # one row per target
    rows = []
    for name, g in m.groupby("iau_name"):
        g = g.sort_values("sector")
        order = {"yes": 0, "uncertain": 1, "no": 2}
        lit = sorted(g.in_tess_lit, key=lambda x: order[x])[0]
        rows.append({
            "iau_name": name,
            "sn_type": g.sn_type.iloc[0],
            "disc_date_utc": g.disc_date_utc.iloc[0],
            "dist_mpc": g.dist_mpc.iloc[0],
            "m_v_at_M13": g.m_v_at_M13.iloc[0],
            "distance_uncertain": bool(g.distance_uncertain.iloc[0]),
            "sectors": ";".join(
                f"S{int(s)}/cam{int(c)}/ccd{int(d)}" for s, c, d in zip(g.sector, g.camera, g.ccd)),
            "early_window_sectors": ";".join(f"S{int(s)}" for s, e in zip(g.sector, g.overlap_early_window) if e),
            "wide_only_sectors": ";".join(f"S{int(s)}" for s, e, w in zip(g.sector, g.overlap_early_window, g.overlap_wide_window) if w and not e),
            "mast_ffi_available": bool(g.mast_ffi_available.all()),
            "sector_end_minus_disc_days": ";".join(f"{v:.1f}" for v in g.days_sector_end_minus_disc),
            "in_tess_lit": lit,
            "lit_ref": g.lit_ref.iloc[0],
        })
    t = pd.DataFrame(rows).sort_values("m_v_at_M13").reset_index(drop=True)
    t.insert(0, "rank_by_m_v_at_M13", range(1, len(t) + 1))
    t.to_csv(RESULTS / "tess_matched_targets_ranked.csv", index=False)
    unpub = t[t.in_tess_lit != "yes"].sort_values("m_v_at_M13").reset_index(drop=True)
    unpub["rank_by_m_v_at_M13"] = range(1, len(unpub) + 1)
    unpub.to_csv(RESULTS / "unpublished_tess_candidates_ranked.csv", index=False)
    print(t.to_string())
    print("targets", len(t), t.in_tess_lit.value_counts().to_dict())


if __name__ == "__main__":
    main()
