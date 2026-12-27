#!/usr/bin/env python3
"""Cross-match ZTF-tier SN Ia targets with public ZTF science exposures.

Source: IRSA IBE, https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci
Query: POS = target RA,Dec; SIZE = 0; INTERSECT = CENTER (footprint contains the target);
       WHERE obsjd in [t_fl - 5 d, t_fl + 3 d].
One row per ZTF readout-channel image (field, ccdid, qid). Exposures are counted by filefracday.

Outputs:
  data/ztf_cache/<sn_id>.csv          raw IBE rows per target
  results/ztf_exposures.csv          one row per target exposure in the window
  results/ztf_matches.csv            one row per queried target with cadence metrics
"""
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data" / "ztf_cache"
CACHE.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results"
IBE = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
ZTF_DEC_MIN = -30.0  # ZTF is at Palomar; fields below about -30 deg are not observed.


def fetch(row):
    sid = row.sn_id
    path = CACHE / f"{sid}.csv"
    if path.exists():
        return sid, "cached"
    jd0 = row.est_t_fl_mjd + 2400000.5
    params = {"POS": f"{row.ra_deg},{row.dec_deg}", "SIZE": "0", "INTERSECT": "CENTER", "ct": "csv",
              "WHERE": f"obsjd>{jd0 - 5:.5f} and obsjd<{jd0 + 3:.5f}"}
    msg = ""
    for attempt in range(4):
        try:
            r = requests.get(IBE, params=params, timeout=300)
            if r.ok and not r.text.lstrip().startswith("<"):
                path.write_text(r.text)
                return sid, "ok"
            msg = f"http {r.status_code}"
        except Exception as e:  # noqa: BLE001
            msg = f"error {e}"
        time.sleep(5 * (attempt + 1))
    return sid, msg


def night_id(mjd, offset):
    return np.floor(mjd + offset).astype(int)


def cadence_metrics(mjd, night_offset):
    """Cadence metrics for a sorted array of exposure MJDs."""
    mjd = np.sort(np.asarray(mjd, dtype=float))
    out = {"n_exp": len(mjd)}
    if len(mjd) >= 2:
        dt_h = np.diff(mjd) * 24.0
        out["min_dt_h"] = float(np.min(dt_h))
        out["median_dt_h"] = float(np.median(dt_h))
        out["n_pairs_lt_12h"] = int(np.sum(dt_h < 12.0))
    else:
        out["min_dt_h"] = np.nan
        out["median_dt_h"] = np.nan
        out["n_pairs_lt_12h"] = 0
    if len(mjd):
        nid = night_id(mjd, night_offset)
        n_hc = 0
        for n in np.unique(nid):
            t = mjd[nid == n]
            if len(t) >= 2 and np.min(np.diff(np.sort(t))) * 24.0 < 12.0:
                n_hc += 1
        out["n_nights"] = int(len(np.unique(nid)))
        out["n_nights_sub12h"] = n_hc
    else:
        out["n_nights"] = 0
        out["n_nights_sub12h"] = 0
    out["sub12h_cadence"] = bool(out["n_pairs_lt_12h"] > 0)
    return out


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
    tier = cat[cat.ztf_tier].sort_values("dist_mpc").copy()
    query = tier[tier.dec_deg >= ZTF_DEC_MIN]
    print(f"ZTF tier targets: {len(tier)}; queried (dec >= {ZTF_DEC_MIN}): {len(query)}", flush=True)
    t0 = time.time()
    status = {}
    with ThreadPoolExecutor(6) as ex:
        for i, (sid, st) in enumerate(ex.map(fetch, query.itertuples()), 1):
            status[sid] = st
            if i % 25 == 0:
                print(f"{i}/{len(query)} {time.time() - t0:.0f}s", flush=True)
    print("status:", pd.Series(status).value_counts().to_dict(), flush=True)

    exp_rows, summ = [], []
    for row in tier.itertuples():
        base = {"iau_name": row.iau_name, "sn_id": row.sn_id, "ra_deg": row.ra_deg, "dec_deg": row.dec_deg,
                "z": row.z, "dist_mpc": row.dist_mpc, "dist_mod": row.dist_mod, "av_mw": row.av_mw,
                "disc_mjd": row.disc_mjd, "est_t_fl_mjd": row.est_t_fl_mjd, "m_v_at_M13": row.m_v_at_M13}
        if row.sn_id not in status:
            summ.append({**base, "query_status": "not queried: dec < -30 (outside ZTF footprint)", "n_exp": 0})
            continue
        if not status[row.sn_id] in ("ok", "cached"):
            summ.append({**base, "query_status": "query failed: " + status[row.sn_id], "n_exp": 0})
            continue
        p = CACHE / f"{row.sn_id}.csv"
        try:
            d = pd.read_csv(p)
        except Exception:  # noqa: BLE001
            d = pd.DataFrame()
        if len(d) == 0:
            summ.append({**base, "query_status": "ok", **cadence_metrics([], 0.0)})
            continue
        d["mjd"] = d["obsjd"] - 2400000.5
        d = d[(d.mjd >= row.est_t_fl_mjd - 5) & (d.mjd <= row.est_t_fl_mjd + 3)]
        # One exposure can appear once per field overlap; count unique filefracday.
        e = d.sort_values("mjd").drop_duplicates("filefracday").copy()
        e["phase_fl_d"] = e.mjd - row.est_t_fl_mjd
        e["phase_disc_d"] = e.mjd - row.disc_mjd
        for _, x in e.iterrows():
            ffd = str(int(x.filefracday))
            stem = (f"ztf_{ffd}_{int(x.field):06d}_{x.filtercode}_c{int(x.ccdid):02d}_{x.imgtypecode}_q{int(x.qid)}")
            url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{ffd[:4]}/{ffd[4:8]}/{ffd[8:]}/{stem}"
            exp_rows.append({"iau_name": row.iau_name, "sn_id": row.sn_id, "mjd": x.mjd, "obsdate_utc": x.obsdate,
                             "phase_fl_d": x.phase_fl_d, "phase_disc_d": x.phase_disc_d,
                             "filter": x.filtercode, "field": int(x.field), "ccdid": int(x.ccdid), "qid": int(x.qid),
                             "expid": int(x.expid), "exptime_s": x.exptime, "seeing": x.seeing,
                             "maglimit": x.maglimit, "filefracday": ffd,
                             "sciimg_url": url + "_sciimg.fits", "diffimg_url": url + "_scimrefdiffimg.fits.fz"})
        m = cadence_metrics(e.mjd.values, 0.0)
        early = e[(e.mjd >= row.est_t_fl_mjd - 2) & (e.mjd <= row.est_t_fl_mjd + 2)]
        pre = e[(e.mjd >= row.est_t_fl_mjd - 5) & (e.mjd < row.est_t_fl_mjd - 2)]
        post = e[(e.mjd >= row.est_t_fl_mjd) & (e.mjd <= row.est_t_fl_mjd + 2)]
        # exposures per night
        nid = night_id(e.mjd.values, 0.0)
        per_night = pd.Series(nid).value_counts()
        ml = pd.to_numeric(e.maglimit, errors="coerce")
        summ.append({**base, "query_status": "ok", **m,
                     "n_exp_early_pm2d": len(early), "n_exp_pre_baseline": len(pre), "n_exp_fl_to_p2d": len(post),
                     "max_exp_per_night": int(per_night.max()),
                     "filters": ",".join(sorted(e.filtercode.unique())),
                     "fields": ",".join(str(f) for f in sorted(e.field.unique())),
                     "median_exptime_s": float(e.exptime.median()),
                     "median_maglimit": float(ml.median()) if ml.notna().any() else np.nan,
                     "best_maglimit": float(ml.max()) if ml.notna().any() else np.nan,
                     "first_exp_phase_fl_d": float(e.phase_fl_d.min()),
                     "high_cadence_field": bool(per_night.max() >= 4)})
    exps = pd.DataFrame(exp_rows)
    exps.to_csv(RES / "ztf_exposures.csv", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(RES / "ztf_matches.csv", index=False)
    ok = s[s.query_status == "ok"]
    print("queried ok:", len(ok), "with exposures:", int((ok.n_exp > 0).sum()),
          "sub-12h cadence:", int(ok.sub12h_cadence.fillna(False).astype(bool).sum()))


if __name__ == "__main__":
    main()
