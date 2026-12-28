#!/usr/bin/env python3
"""Fit SALT2 (sncosmo) B-band maximum to public ZTF g/r detections (ALeRCE) for the
four deep upper-limit HSC targets (SN 2022joj, SN 2022lxq, SN 2023eqp, SN 2023jdk).

Uses the same procedure as scripts/plot_headline_bmax_three_sne.py:
  - ALeRCE ZTF detections, fid 1/2, flux in uJy at zp 23.9 AB
  - flux error floor 3 percent
  - sncosmo.fit_lc with free t0, x0, x1, c and fixed z
  - B-max = MJD of maximum Bessell B flux of the fitted model
  - B-max error = t0 error * max(1, sqrt(chi2/ndof))

Writes results/lightcurves/<sn>_ztf_alerce.csv and
results/plots/upper_limit_targets_bmax_fits.json.
"""
import json
import warnings
warnings.filterwarnings("ignore")
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
import sncosmo

ROOT = Path("/workspace/early-snia-ground")
RES = ROOT / "results"
LC = RES / "lightcurves"

TARGETS = {
    # sn_id: (ZTF oid, fit window [mjd_min, mjd_max])
    "2022joj": ("ZTF22aajijjf", (59690.0, 59760.0)),
    "2022lxq": ("ZTF22aamtomc", (59720.0, 59785.0)),
    "2023eqp": ("ZTF23aaeaptm", (60020.0, 60080.0)),
    "2023jdk": ("ZTF23aakprat", (60070.0, 60140.0)),
}


def fetch(sn_id, oid):
    out = LC / f"{sn_id}_ztf_alerce.csv"
    if out.exists() and out.stat().st_size > 200:
        return pd.read_csv(out)
    r = requests.get(f"https://api.alerce.online/ztf/v1/objects/{oid}/detections", timeout=60)
    r.raise_for_status()
    rows = []
    for d in r.json():
        fid = d.get("fid")
        if fid not in (1, 2):
            continue
        mag, emag, mjd = d.get("magpsf"), d.get("sigmapsf"), d.get("mjd")
        if mag is None or emag is None or mjd is None:
            continue
        flux = 10.0 ** (0.4 * (23.9 - mag))
        rows.append({"oid": oid, "mjd": float(mjd), "filter": "zg" if fid == 1 else "zr",
                     "band": "ztfg" if fid == 1 else "ztfr", "mag_ab": float(mag),
                     "mag_err": float(emag), "flux_ujy": float(flux),
                     "flux_err_ujy": float(flux * emag / 1.0857362)})
    df = pd.DataFrame(rows).sort_values("mjd").reset_index(drop=True)
    df.to_csv(out, index=False)
    return df


def fit(df, z, lo, hi, name):
    sel = df[(df.mjd >= lo) & (df.mjd <= hi)].copy()
    t = Table()
    t["mjd"] = sel.mjd.values
    t["band"] = sel.band.values
    t["flux"] = sel.flux_ujy.values
    t["fluxerr"] = np.maximum(sel.flux_err_ujy.values, 0.03 * sel.flux_ujy.values)
    t["zp"] = np.full(len(sel), 23.9)
    t["zpsys"] = np.array(["ab"] * len(sel))
    model = sncosmo.Model(source="salt2")
    model.set(z=z)
    fres, fmod = sncosmo.fit_lc(t, model, ["t0", "x0", "x1", "c"])
    t0 = float(fmod.get("t0"))
    tt = np.linspace(t0 - 8, t0 + 10, 1801)
    bf = fmod.bandflux("bessellb", tt, zp=23.9, zpsys="ab")
    bmax = float(tt[np.nanargmax(bf)])
    chi2r = float(fres.chisq / max(1, fres.ndof))
    err = float(fres.errors["t0"]) * max(1.0, np.sqrt(chi2r))
    p = {n: float(v) for n, v in zip(fres.param_names, fres.parameters)}
    # phase coverage of the fitted data relative to SALT2 t0
    ph = (sel.mjd.values - t0) / (1 + z)
    info = dict(name=name, z=z, n_ztf_points=int(len(sel)),
                n_g=int((sel.band == "ztfg").sum()), n_r=int((sel.band == "ztfr").sum()),
                first_ztf_mjd=float(sel.mjd.min()), last_ztf_mjd=float(sel.mjd.max()),
                first_ztf_phase_t0_rest_d=float(ph.min()),
                mjd_bmax=bmax, mjd_bmax_err=err, salt2_t0=t0, x1=p["x1"], c=p["c"],
                chi2=float(fres.chisq), ndof=int(fres.ndof), chi2_red=chi2r,
                success=bool(fres.success))
    print(f"[{name}] B-max {bmax:.2f} +/- {err:.2f}  t0 {t0:.2f}  n={len(sel)} (g {info['n_g']}, r {info['n_r']})  "
          f"x1={p['x1']:.2f} c={p['c']:.2f} chi2/ndof={chi2r:.2f}  first ZTF phase vs t0 {ph.min():.1f} d  ok={fres.success}")
    return info


def main():
    cat = pd.read_csv(RES / "hsc_matches.csv").set_index("sn_id")
    out = {}
    for sn, (oid, (lo, hi)) in TARGETS.items():
        z = float(cat.loc[sn, "z"])
        df = fetch(sn, oid)
        info = fit(df, z, lo, hi, f"SN {sn}")
        info["ztf_oid"] = oid
        info["fit_window_mjd"] = [lo, hi]
        out[f"SN {sn}"] = info
    (RES / "plots" / "upper_limit_targets_bmax_fits.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
