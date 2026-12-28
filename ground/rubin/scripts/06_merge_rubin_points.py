#!/usr/bin/env python3
"""Merge Rubin alert DIA detections and DIA forced photometry from ALeRCE/LSST and Fink/LSST.

Inputs (already on disk):
  cache/alerce_detections.csv, cache/alerce_forced.csv   (from scripts/05_fetch_alerce_lightcurves.py)
  cache/fink_sources.csv, cache/fink_forced.csv
  cache/alerce_conesearch_matches.csv, cache/fink_conesearch_matches.csv
  catalog/rubin_snia_catalog_2024_2026.csv, catalog/irsa_dust_cache.csv
Output: results/rubin_points_merged.csv (one row per unique measurement; broker duplicates removed).

Flux unit: nJy. AB magnitude = 31.4 - 2.5 log10(flux_nJy).
M_V = m_band - A_band + dV_band - dist_mod, with the project band-to-V offsets.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache"
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
ZP = 31.4
BANDMAP = {6: "u", 1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}
# Schlafly & Finkbeiner (2011), R_V = 3.1. LSST u,g,r,i,z,y are close to SDSS u,g,r,i,z and UKIDSS Y.
EXT_COEFF = {"u": 4.239, "g": 3.303, "r": 2.285, "i": 1.698, "z": 1.263, "y": 1.088}
# Early blue SN Ia band-to-V offsets. u,g,r,i,z follow scripts/run_decam_batch_full.py; y uses the Y value.
BAND_TO_V = {"u": -0.20, "g": -0.01, "r": -0.01, "i": 0.15, "z": 0.30, "y": 0.40}
MATCH_SEP_MAX = 1.5  # arcsec; larger offsets are kept but flagged as off-position objects


def mag_from_flux(f):
    f = np.asarray(f, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(f > 0, ZP - 2.5 * np.log10(np.where(f > 0, f, 1.0)), np.nan)


def main():
    cat = pd.read_csv(ROOT / "catalog/rubin_snia_catalog_2024_2026.csv", dtype={"sn_id": str})
    dust = pd.read_csv(ROOT / "catalog/irsa_dust_cache.csv", dtype={"key": str}).rename(columns={"key": "sn_id", "ebv_mw": "ebv_irsa"})
    cat = cat.merge(dust, on="sn_id", how="left")
    am = pd.read_csv(CACHE / "alerce_conesearch_matches.csv", dtype={"sn_id": str, "objectId": str})
    fm = pd.read_csv(CACHE / "fink_conesearch_matches.csv", dtype={"sn_id": str, "r:diaObjectId": str})
    cs = cat.set_index("sn_id")

    def seps(df, ra, dec):
        s = cs.loc[df.sn_id]
        return SkyCoord(s.ra_deg.values * u.deg, s.dec_deg.values * u.deg).separation(
            SkyCoord(df[ra].astype(float).values * u.deg, df[dec].astype(float).values * u.deg)).arcsec

    am["sep_arcsec"] = seps(am, "ra", "dec")
    objs = am[["objectId", "sn_id", "sep_arcsec"]].rename(columns={"objectId": "object_id"})
    fobjs = fm[["r:diaObjectId", "sn_id"]].rename(columns={"r:diaObjectId": "object_id"})
    fobjs["sep_arcsec"] = fm["v:separation_degree"].astype(float) * 3600.0
    objs = pd.concat([objs, fobjs[~fobjs.object_id.isin(objs.object_id)]], ignore_index=True)
    sepmap = objs.set_index("object_id").sep_arcsec

    rows = []
    ad = pd.read_csv(CACHE / "alerce_detections.csv", dtype={"sn_id": str, "match_objectId": str}, low_memory=False)
    for r in ad.itertuples(index=False):
        d = r._asdict()
        rows.append(dict(sn_id=r.sn_id, object_id=r.match_objectId, meas_id=str(int(r.measurement_id)), kind="det",
                         band=BANDMAP[int(r.band)], mjd=r.mjd, visit=r.visit, flux=r.psfFlux, flux_err=r.psfFluxErr,
                         ap_flux=r.apFlux, ap_flux_err=r.apFluxErr, science_flux=r.scienceFlux,
                         is_negative=bool(r.isNegative), reliability=r.reliability,
                         flag_cr=bool(r.pixelFlags_cr), flag_bad=bool(r.pixelFlags_bad), flag_suspect=bool(r.pixelFlags_suspect),
                         flag_saturated=bool(r.pixelFlags_saturated), is_dipole=bool(r.isDipole), broker="ALeRCE"))
    af = pd.read_csv(CACHE / "alerce_forced.csv", dtype={"sn_id": str, "match_objectId": str}, low_memory=False)
    for r in af.itertuples(index=False):
        rows.append(dict(sn_id=r.sn_id, object_id=r.match_objectId, meas_id=str(int(r.measurement_id)), kind="fp",
                         band=BANDMAP[int(r.band)], mjd=r.mjd, visit=r.visit, flux=r.psfFlux, flux_err=r.psfFluxErr,
                         ap_flux=np.nan, ap_flux_err=np.nan, science_flux=r.scienceFlux,
                         is_negative=bool(r.psfFlux < 0), reliability=np.nan,
                         flag_cr=False, flag_bad=False, flag_suspect=False, flag_saturated=False, is_dipole=False, broker="ALeRCE"))
    p = pd.DataFrame(rows)
    # Fink rows: add only measurements that ALeRCE does not have, and tag broker overlap.
    fs = pd.read_csv(CACHE / "fink_sources.csv", dtype={"sn_id": str, "match_diaObjectId": str}, low_memory=False)
    ff = pd.read_csv(CACHE / "fink_forced.csv", dtype={"sn_id": str, "match_diaObjectId": str}, low_memory=False)
    fink_det_ids = set(fs["r:diaSourceId"].astype("int64").astype(str))
    fink_fp_ids = set(ff["r:diaForcedSourceId"].astype("int64").astype(str))
    p["in_fink"] = np.where(p.kind == "det", p.meas_id.isin(fink_det_ids), p.meas_id.isin(fink_fp_ids))
    ids = set(p.meas_id)
    extra = [m for m in fink_det_ids | fink_fp_ids if m not in ids]
    print("Fink measurements not in ALeRCE:", len(extra))
    p["broker"] = np.where(p.in_fink, "ALeRCE+Fink", "ALeRCE")
    p["obj_sep_arcsec"] = p.object_id.map(sepmap)
    p["off_position_object"] = p.obj_sep_arcsec > MATCH_SEP_MAX
    # invalid sentinel: forced flux exactly 0.0 while the science image has flux
    p["invalid_zero_flux"] = (p.kind == "fp") & (p.flux == 0.0)
    # catalog columns
    keep = ["iau_name", "sn_type", "z", "dist_mod", "dist_mpc", "disc_mjd", "disc_date_utc", "tns_rubin_link",
            "tns_source_group", "tns_reporting_group", "ebv_mw", "ebv_irsa"]
    p = p.merge(cat[["sn_id"] + keep], on="sn_id", how="left")
    p["ebv_used"] = p.ebv_irsa.fillna(p.ebv_mw)
    p["snr"] = p.flux / p.flux_err
    p["ap_snr"] = p.ap_flux / p.ap_flux_err
    p["mag_ab"] = mag_from_flux(p.flux)
    p["mag_err"] = np.where(p.flux > 0, 1.0857 / p.snr.where(p.snr > 0, np.nan), np.nan)
    # 5-sigma limit: flux_lim = max(flux, 0) + 5 sigma  (conservative when measured flux is positive but < 5 sigma)
    p["flux_lim5"] = np.clip(p.flux, 0, None) + 5.0 * p.flux_err
    p["mag_lim5"] = ZP - 2.5 * np.log10(p.flux_lim5)
    p["A_band"] = p.band.map(EXT_COEFF) * p.ebv_used
    p["dV_band"] = p.band.map(BAND_TO_V)
    p["M_V"] = p.mag_ab - p.A_band + p.dV_band - p.dist_mod
    p["M_V_lim5"] = p.mag_lim5 - p.A_band + p.dV_band - p.dist_mod
    p["M_band"] = p.mag_ab - p.A_band - p.dist_mod
    p = p.sort_values(["sn_id", "mjd", "kind"]).reset_index(drop=True)
    p.to_csv(RES / "rubin_points_merged.csv", index=False)
    print("rows", len(p), "SNe", p.sn_id.nunique(), "objects", p.object_id.nunique())
    print(p.groupby(["kind", "broker"]).size().to_string())
    print("off-position rows", int(p.off_position_object.sum()), "objects", p.loc[p.off_position_object, "object_id"].nunique())
    print("invalid zero flux", int(p.invalid_zero_flux.sum()))
    print("ebv catalog vs irsa max diff", float((cat.ebv_mw - cat.ebv_irsa).abs().max()))


if __name__ == "__main__":
    main()
