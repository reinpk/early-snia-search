#!/usr/bin/env python3
"""Cross-match HSC-tier SN Ia targets with public Subaru HSC exposures in SMOKA.

Source: SMOKA HSC search, POST https://smoka.nao.ac.jp/HSCsearch (ASCII output, SHOT mode).
Query per target: circular search, radius 1 arcmin, field of view "auto".
With these settings SMOKA returns shots whose field of view overlaps the search circle.
Shots are kept when the pointing center is within 0.80 deg of the target (HSC field radius ~0.75 deg).
Only public (released) frames are listed by SMOKA.
Shots in [t_fl - 5 d, t_fl + 3 d] are kept. Time = DATE_OBS + UT_START (start of exposure, UTC).

Outputs:
  data/hsc_cache/<sn_id>.txt        raw SMOKA ASCII response per target
  results/hsc_exposures.csv        one row per target shot in the window
  results/hsc_matches.csv          one row per target with cadence metrics
"""
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from crossmatch_ztf import cadence_metrics  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data" / "hsc_cache"
CACHE.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results"
URL = "https://smoka.nao.ac.jp/HSCsearch"
BANDS = ["EB-gri", "HSC-g", "HSC-r", "HSC-r2", "HSC-i", "HSC-i2", "HSC-z", "HSC-Y"]
COLS = ["FRAMEID", "DATE_OBS", "DATA_TYPE", "OBJECT", "FILTER", "RA2000", "DEC2000", "UT_START",
        "EXPTIME", "EXP_ID", "LIM_MAG"]
SEP_MAX_DEG = 0.80
WORKERS = 8


def fetch(row):
    path = CACHE / f"{row.sn_id}.txt"
    if path.exists():
        cached_txt = path.read_text(errors="replace")
        if "<pre>" in cached_txt or "No matching frame" in cached_txt:
            return row.sn_id, "cached"
    data = [("object", ""), ("resolver", "NONE"), ("coordsys", "Equatorial"), ("equinox", "J2000"),
            ("RadOrRec", "radius"), ("longitudeC", f"{row.ra_deg:.6f}"), ("latitudeC", f"{row.dec_deg:.6f}"),
            ("radius", "1"), ("date_obs", ""), ("asciitable", "Ascii"), ("frameorshot", "Shot"),
            ("obs_mod", "IMAG"), ("data_typ", "OBJECT"), ("obs_cat", "Science Observation"),
            ("seeing", "ALL"), ("elongation", "ALL"), ("limitingMag", "ALL"), ("skyLevel", "ALL"),
            ("calib_typ", "ALL"), ("orderby", "DATE_OBS"), ("diff", "20000"), ("output_equinox", "J2000"),
            ("from", "0"), ("fieldofview", "auto"), ("action", "Search"), ("instruments", "HSC"),
            ("bandwidth_type", "FILTER")]
    data += [("band", b) for b in BANDS] + [("dispcol", c) for c in COLS]
    msg = ""
    for attempt in range(4):
        try:
            with requests.Session() as s:
                r = s.post(URL, data=data, headers={"Connection": "close"}, timeout=(15, 60))
            if r.ok and ("<pre>" in r.text or "No matching frame" in r.text or "No data" in r.text or "not found" in r.text.lower()):
                path.write_text(r.text)
                return row.sn_id, "ok"
            if r.ok:
                # Empty result pages have no <pre>. Store them and mark ok if no error message.
                if "Error" not in r.text:
                    path.write_text(r.text)
                    return row.sn_id, "ok_nopre"
                msg = "smoka error"
            else:
                msg = f"http {r.status_code}"
        except Exception as e:  # noqa: BLE001
            msg = f"error {e}"
        time.sleep(5 * (attempt + 1))
    return row.sn_id, msg


def hms_to_deg(s, is_ra):
    sign = -1 if s.startswith("-") else 1
    a, b, c = map(float, s.lstrip("+-").split(":"))
    v = a + b / 60 + c / 3600
    return 15 * v if is_ra else sign * v


def parse(path):
    txt = path.read_text(errors="replace")
    m = re.search(r"<pre>(.*?)</pre>", txt, re.S)
    if not m:
        return pd.DataFrame()
    lines = [l for l in m.group(1).splitlines() if l.strip()]
    if not lines:
        return pd.DataFrame()
    header = lines[0]
    spans = []
    names = header.split()
    for n in names:
        start = header.index(n, spans[-1][1] if spans else 0)
        spans.append((start, start + len(n)))
    rows = []
    for l in lines[1:]:
        vals = []
        for i, (a, b) in enumerate(spans):
            end = spans[i + 1][0] if i + 1 < len(spans) else None
            # columns are separated by spaces; use split fallback below
        parts = l.split()
        rows.append(parts)
    out = []
    for p in rows:
        idx = [i for i, x in enumerate(p) if re.match(r"^\d\d:\d\d:\d\d", x)]
        if len(idx) < 2 or len(p) < 6:
            continue
        i = idx[0]
        try:
            ra = hms_to_deg(p[i], True)
            dec = hms_to_deg(p[i + 1], False)
            ut = p[i + 2]
            exptime = float(p[i + 3])
        except Exception:  # noqa: BLE001
            continue
        out.append({"frameid": p[0], "date_obs": p[1], "data_type": p[2],
                    "object": " ".join(p[3:i - 1]), "filter": p[i - 1],
                    "ra_deg": ra, "dec_deg": dec, "ut_start": ut, "exptime_s": exptime,
                    "exp_id": p[i + 4] if len(p) > i + 4 else "",
                    "lim_mag": pd.to_numeric(p[i + 5], errors="coerce") if len(p) > i + 5 else np.nan})
    return pd.DataFrame(out)


def sep_deg(ra1, dec1, ra2, dec2):
    ra1, dec1, ra2, dec2 = map(np.radians, (ra1, dec1, ra2, dec2))
    c = np.sin(dec1) * np.sin(dec2) + np.cos(dec1) * np.cos(dec2) * np.cos(ra1 - ra2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def main():
    cat = pd.read_csv(ROOT / "data" / "snia_catalog_2020_2026.csv")
    tier = cat[cat.hsc_tier].sort_values("dist_mpc").copy()
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else None
    query = tier if limit is None else tier.head(limit)
    print(f"HSC tier targets: {len(tier)}; querying {len(query)}", flush=True)
    t0 = time.time()
    status = {}
    n_fetched = 0
    with ThreadPoolExecutor(WORKERS) as ex:
        for i, (sid, st) in enumerate(ex.map(fetch, query.itertuples()), 1):
            status[sid] = st
            if st != "cached":
                n_fetched += 1
                if n_fetched % 50 == 0:
                    el = time.time() - t0
                    print(f"fetched {n_fetched} (total {i}/{len(query)}) {el:.0f}s rate {n_fetched / max(el, 1e-6):.2f}/s last={st}", flush=True)
            elif i % 2000 == 0:
                print(f"cached scan {i}/{len(query)}", flush=True)
    print(f"fetch loop done: {n_fetched} new queries in {time.time() - t0:.0f}s", flush=True)
    print("status:", pd.Series(status).value_counts().to_dict(), flush=True)
    pd.Series(status, name="status").rename_axis("sn_id").to_csv(ROOT / "logs" / "hsc_query_status.csv")

    exp_rows, summ = [], []
    for row in tier.itertuples():
        base = {"iau_name": row.iau_name, "sn_id": row.sn_id, "ra_deg": row.ra_deg, "dec_deg": row.dec_deg,
                "z": row.z, "dist_mpc": row.dist_mpc, "dist_mod": row.dist_mod, "av_mw": row.av_mw,
                "disc_mjd": row.disc_mjd, "est_t_fl_mjd": row.est_t_fl_mjd, "m_v_at_M13": row.m_v_at_M13}
        st = status.get(row.sn_id)
        if st is None:
            summ.append({**base, "query_status": "not queried", "n_exp": 0})
            continue
        if st not in ("ok", "cached", "ok_nopre"):
            summ.append({**base, "query_status": "query failed: " + st, "n_exp": 0})
            continue
        d = parse(CACHE / f"{row.sn_id}.txt")
        n_any = len(d)
        if n_any:
            d = d[d.data_type.astype(str).str.upper().eq("OBJECT")]
            d["sep_deg"] = sep_deg(row.ra_deg, row.dec_deg, d.ra_deg.values, d.dec_deg.values)
            d = d[d.sep_deg <= SEP_MAX_DEG].copy()
        n_cover = len(d)
        if n_cover:
            d["mjd"] = pd.to_datetime(d.date_obs + " " + d.ut_start, utc=True).map(
                lambda t: t.to_julian_date() - 2400000.5)
            w = d[(d.mjd >= row.est_t_fl_mjd - 5) & (d.mjd <= row.est_t_fl_mjd + 3)].copy()
            w = w.sort_values("mjd").drop_duplicates("exp_id")
        else:
            w = pd.DataFrame()
        m = cadence_metrics(w.mjd.values if len(w) else [], 0.0)
        rec = {**base, "query_status": "ok", "n_shots_returned": n_any, "n_shots_covering_any_date": n_cover, **m}
        if len(w):
            w["phase_fl_d"] = w.mjd - row.est_t_fl_mjd
            for _, x in w.iterrows():
                exp_rows.append({"iau_name": row.iau_name, "sn_id": row.sn_id, "mjd": x.mjd,
                                 "obs_start_utc": f"{x.date_obs} {x.ut_start}", "phase_fl_d": x.phase_fl_d,
                                 "phase_disc_d": x.mjd - row.disc_mjd, "filter": x["filter"],
                                 "object": x.object, "frameid": x.frameid, "exp_id": x.exp_id,
                                 "exptime_s": x.exptime_s, "lim_mag": x.lim_mag, "sep_deg": x.sep_deg})
            early = w[(w.mjd >= row.est_t_fl_mjd - 2) & (w.mjd <= row.est_t_fl_mjd + 2)]
            pre = w[(w.mjd >= row.est_t_fl_mjd - 5) & (w.mjd < row.est_t_fl_mjd - 2)]
            nid = np.floor(w.mjd.values).astype(int)
            lm = pd.to_numeric(w.lim_mag, errors="coerce")
            rec.update({"n_exp_early_pm2d": len(early), "n_exp_pre_baseline": len(pre),
                        "max_exp_per_night": int(pd.Series(nid).value_counts().max()),
                        "filters": ",".join(sorted(w["filter"].unique())),
                        "objects": ";".join(sorted(set(map(str, w.object))))[:200],
                        "median_exptime_s": float(w.exptime_s.median()),
                        "median_lim_mag": float(lm.median()) if lm.notna().any() else np.nan,
                        "total_exptime_s": float(w.exptime_s.sum())})
        summ.append(rec)
    pd.DataFrame(exp_rows).to_csv(RES / "hsc_exposures.csv", index=False)
    s = pd.DataFrame(summ)
    s.to_csv(RES / "hsc_matches.csv", index=False)
    ok = s[s.query_status == "ok"]
    print("queried ok:", len(ok), "covered any date:", int((ok.n_shots_covering_any_date > 0).sum()),
          "with exposures in window:", int((ok.n_exp > 0).sum()),
          "sub-12h cadence:", int(ok.sub12h_cadence.fillna(False).astype(bool).sum()))


if __name__ == "__main__":
    main()
