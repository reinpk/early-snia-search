#!/usr/bin/env python3
"""Compile public redshift constraints for the 16 SNe Ia that had no redshift
in Rochester, BTS, or NED, and decide whether any can be nearby (z <= 0.015).

Inputs already cached by earlier steps:
  results/missing_redshift_ia.csv
  results/missing_redshift_xcorr.csv   (SNID-style template cross-correlation)
  data/redshift_cache/                 (NED cones, GLADE+ via VizieR)

Adopted redshifts are literature values when a published SN or host redshift
exists, otherwise the template cross-correlation of the public TNS
classification spectrum. Template redshifts are not host spectroscopic
redshifts; the scatter column is the spread among the best templates.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.cosmology import FlatLambdaCDM

ROOT = Path(__file__).resolve().parents[1]
COSMO = FlatLambdaCDM(H0=70, Om0=0.3)

# Literature / catalog constraints gathered from public pages.
LIT = {
    "2020abqq": dict(z_lit=0.040, z_lit_kind="SN template fit (Gelato), approximate",
                    source="ATel 14263: Gelato best fit z~0.040 from Si II; no host redshift. NED nearest galaxy WISEA J230946.60+185836.1 photometric z=0.113612 at 0.09 arcmin. No public TNS spectrum downloaded.",
                    adopt=0.040, adopt_src="ATel 14263 Gelato z~0.040"),
    "2021acnw": dict(z_lit=np.nan, z_lit_kind="",
                    source="NED nearest galaxy WISEA J225450.61+291638.8 photometric z=0.055038 at 0.38 arcmin. Template xcorr of TNS spectrum.",
                    adopt=None, adopt_src="template cross-correlation"),
    "2022fjy": dict(z_lit=0.078091, z_lit_kind="GLADE+ host photometric redshift",
                   source="GLADE+ (VizieR VII/291) WISEA J152054.92+682100.5 z=0.078091 at 0.04 arcmin, photometric. Template xcorr is weak (r=0.205).",
                   adopt=None, adopt_src="template cross-correlation; GLADE+ photometric z=0.078 supports z >> 0.015"),
    "2023bry": dict(z_lit=np.nan, z_lit_kind="TNS z=0 is a placeholder",
                   source="TNS classification redshift 0 treated as placeholder. AstroNote 2023-37 gives no redshift. Host WISEA J130217.71-055403.4 has no z; LCRS galaxy at 1.75 arcmin z=0.101. Spectrum is emission-dominated, so template xcorr is uncertain.",
                   adopt=None, adopt_src="template cross-correlation (uncertain, emission-dominated spectrum)"),
    "2025cnf": dict(z_lit=0.08, z_lit_kind="reported SN redshift",
                   source="TNS AstroNote 2025-72 reports redshift 0.08. Template xcorr 0.0775 agrees.",
                   adopt=0.08, adopt_src="TNS AstroNote 2025-72 z=0.08"),
    "2025osd": dict(z_lit=0.097296, z_lit_kind="GLADE+ host photometric redshift",
                   source="GLADE+ WISEA host z=0.097296, photometric. Template xcorr 0.1164.",
                   adopt=None, adopt_src="template cross-correlation; GLADE+ photometric z=0.097 supports z >> 0.015"),
    "2026jjk": dict(z_lit=0.074680, z_lit_kind="GLADE+ photometric redshift (HyperLEDA entry 0.173369)",
                   source="GLADE+ host LEDA 3274209: HyperLEDA z=0.173369 and WISE photometric z=0.074680. Template xcorr 0.1202.",
                   adopt=None, adopt_src="template cross-correlation; catalog host redshifts 0.075-0.173 support z >> 0.015"),
    "2026anlq": dict(z_lit=0.070314, z_lit_kind="GLADE+ host photometric redshift",
                    source="GLADE+ host LEDA 1029816 / LCRS B105626.2-062555 photometric z=0.070314. Template xcorr 0.1911, with a secondary cluster near 0.065.",
                    adopt=None, adopt_src="template cross-correlation; GLADE+ photometric z=0.070 supports z >> 0.015"),
    "2026amwn": dict(z_lit=0.110043, z_lit_kind="GLADE+ host photometric redshift",
                    source="GLADE+ host WISEA J133655.44+022911.6 photometric z=0.110043. Template xcorr 0.0728.",
                    adopt=None, adopt_src="template cross-correlation; GLADE+ photometric z=0.110 supports z >> 0.015"),
    "2026akql": dict(z_lit=0.098823, z_lit_kind="GLADE+ host photometric redshift",
                    source="GLADE+ host WISEA J005652.54-022925.8 photometric z=0.098823. Template xcorr 0.0858.",
                    adopt=None, adopt_src="template cross-correlation; GLADE+ photometric z=0.099 supports z >> 0.015"),
}


def main():
    miss = pd.read_csv(ROOT / "results" / "missing_redshift_ia.csv")
    xc = pd.read_csv(ROOT / "results" / "missing_redshift_xcorr.csv").set_index("id")
    rows = []
    for m in miss.itertuples():
        sid = str(m.rochester_id)
        lit = LIT.get(sid, {})
        z_xc = float(xc.loc[sid, "z_xcorr"]) if sid in xc.index else np.nan
        z_sc = float(xc.loc[sid, "z_xcorr_scatter"]) if sid in xc.index else np.nan
        rbest = float(xc.loc[sid, "best_r"]) if sid in xc.index else np.nan
        if lit.get("adopt") is not None:
            z = float(lit["adopt"])
            zsrc = lit["adopt_src"]
        elif np.isfinite(z_xc):
            z = z_xc
            zsrc = lit.get("adopt_src", "template cross-correlation of public TNS classification spectrum")
        else:
            z = float(lit.get("z_lit", np.nan))
            zsrc = lit.get("adopt_src", "")
        dist = float(COSMO.luminosity_distance(z).value) if np.isfinite(z) and z > 0 else np.nan
        # conservative: qualify only if adopted z and, when present, xcorr z are both <= 0.015
        checks = [v for v in (z, z_xc, lit.get("z_lit", np.nan)) if v is not None and np.isfinite(v) and v > 0]
        nearby = bool(checks) and all(v <= 0.015 for v in checks)
        rows.append({
            "iau_name": f"SN {sid}",
            "rochester_id": sid,
            "type_raw": m.type_raw,
            "host": m.host,
            "ra_deg": m.ra_deg,
            "dec_deg": m.dec_deg,
            "disc_datestr": m.disc_datestr,
            "z_adopted": z,
            "z_adopted_source": zsrc,
            "z_xcorr": z_xc,
            "z_xcorr_scatter": z_sc,
            "xcorr_best_r": rbest,
            "z_literature_or_catalog": lit.get("z_lit", np.nan),
            "z_literature_kind": lit.get("z_lit_kind", ""),
            "dist_mpc": dist,
            "dist_kind": "luminosity distance, FlatLCDM H0=70 Om0=0.3" if np.isfinite(dist) else "",
            "source": lit.get("source", "No host redshift in NED/GLADE+. Template cross-correlation of the public TNS classification spectrum."),
            "z_le_0p015": nearby,
            "nearby_sample": "no" if not nearby else "yes",
            "tess_followup": "not required: not nearby" if not nearby else "cross-match TESS",
        })
    df = pd.DataFrame(rows)
    out = ROOT / "results" / "missing_redshift_resolved.csv"
    df.to_csv(out, index=False)
    print(df[["iau_name", "z_adopted", "z_xcorr", "dist_mpc", "z_le_0p015"]].to_string(index=False))
    print("wrote", out, "nearby", int(df.z_le_0p015.sum()))


if __name__ == "__main__":
    main()
