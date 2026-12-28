#!/usr/bin/env python3
"""STEP 1: Find and verify exact single-CCD SMOKA HSC frames (science + templates)
for all 16 remaining 2020-2026 early-coverage Type Ia candidates.
"""
import glob
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

ROOT = Path('/workspace/early-snia-ground')
BATCH_DIR = ROOT / 'data' / 'hsc_batch'
HDR_DIR = BATCH_DIR / 'headers'
HDR_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / 'scripts'))
from crossmatch_hsc import parse, sep_deg  # noqa: E402


def parse_smoka_hdr(html_text):
    m = re.search(r'<pre>(.*?)</pre>', html_text, re.S | re.I)
    if not m:
        return {}
    txt = re.sub(r'<[^>]+>', '', m.group(1))
    d = {}
    for line in txt.splitlines():
        if '=' in line and not line.startswith('COMMENT') and not line.startswith('HISTORY'):
            k = line[:8].strip()
            v = line[10:].split('/')[0].strip().strip("'").strip()
            d[k] = v
    return d


def hdr_to_wcs(h):
    fh = fits.Header()
    fh['NAXIS'] = 2
    fh['NAXIS1'] = int(h['NAXIS1'])
    fh['NAXIS2'] = int(h['NAXIS2'])
    fh['CTYPE1'] = 'RA---TAN'
    fh['CTYPE2'] = 'DEC--TAN'
    fh['CRPIX1'] = float(h['CRPIX1'])
    fh['CRPIX2'] = float(h['CRPIX2'])
    fh['CRVAL1'] = float(h['CRVAL1'])
    fh['CRVAL2'] = float(h['CRVAL2'])
    fh['CD1_1'] = float(h['CD1_1'])
    fh['CD1_2'] = float(h['CD1_2'])
    fh['CD2_1'] = float(h['CD2_1'])
    fh['CD2_2'] = float(h['CD2_2'])
    return WCS(fh)


def fetch_hdr(fid, date):
    for p in [
        HDR_DIR / f'{fid}.html',
        Path(f'/workspace/smoka-agm/headers/{fid}.html'),
        ROOT / 'data' / 'hsc_program_agm' / 'headers' / f'{fid}.html',
    ]:
        if p.exists() and p.stat().st_size > 2000:
            return parse_smoka_hdr(p.read_text(errors='replace'))
    url = f'https://smoka.nao.ac.jp/info.jsp?frameid={fid}&date_obs={date}&i=0'
    for k in range(4):
        try:
            r = requests.get(url, timeout=30)
            if r.ok and 'Original FITS Header' in r.text:
                (HDR_DIR / f'{fid}.html').write_text(r.text)
                return parse_smoka_hdr(r.text)
        except Exception:
            pass
        time.sleep(1.5 * (k + 1))
    return {}


def load_focal_plane():
    h0 = parse_smoka_hdr(Path('/workspace/smoka-agm/headers/HSCA29505600.html').read_text(errors='replace'))
    CD0 = np.array([[float(h0['CD1_1']), float(h0['CD1_2'])],
                    [float(h0['CD2_1']), float(h0['CD2_2'])]])
    CD0_inv = np.linalg.inv(CD0)
    ccds = []
    for f in sorted(glob.glob('/workspace/smoka-agm/headers/HSCA29505[67]*.html')):
        h = parse_smoka_hdr(Path(f).read_text(errors='replace'))
        if 'CRPIX1' not in h:
            continue
        fid = os.path.basename(f).replace('.html', '')
        delta_base = int(fid[4:10]) - 295056
        ccd_num = int(fid[10:12])
        CDk = np.array([[float(h['CD1_1']), float(h['CD1_2'])],
                        [float(h['CD2_1']), float(h['CD2_2'])]])
        R_rel = np.round(CD0_inv @ CDk).astype(int)
        ccds.append({
            'delta_base': delta_base,
            'ccd_num': ccd_num,
            'det_id': int(h.get('DET-ID', -1)),
            'crpix1': float(h['CRPIX1']),
            'crpix2': float(h['CRPIX2']),
            'naxis1': int(h['NAXIS1']),
            'naxis2': int(h['NAXIS2']),
            'R_rel': R_rel,
        })
    return ccds


def predict_ccd(ccds, shot_base_int, h00, ra_sn, dec_sn):
    CD_shot0 = np.array([[float(h00['CD1_1']), float(h00['CD1_2'])],
                         [float(h00['CD2_1']), float(h00['CD2_2'])]])
    crval1 = float(h00['CRVAL1'])
    crval2 = float(h00['CRVAL2'])
    best = None
    best_dist = 1e9
    hits = []
    for c in ccds:
        CDk = CD_shot0 @ c['R_rel']
        fh = fits.Header()
        fh['NAXIS'] = 2
        fh['NAXIS1'] = c['naxis1']
        fh['NAXIS2'] = c['naxis2']
        fh['CTYPE1'] = 'RA---TAN'
        fh['CTYPE2'] = 'DEC--TAN'
        fh['CRPIX1'] = c['crpix1']
        fh['CRPIX2'] = c['crpix2']
        fh['CRVAL1'] = crval1
        fh['CRVAL2'] = crval2
        fh['CD1_1'], fh['CD1_2'] = CDk[0, 0], CDk[0, 1]
        fh['CD2_1'], fh['CD2_2'] = CDk[1, 0], CDk[1, 1]
        w = WCS(fh)
        x, y = w.all_world2pix(ra_sn, dec_sn, 1)
        x, y = float(x), float(y)
        fid = f"HSCA{shot_base_int + c['delta_base']:06d}{c['ccd_num']:02d}"
        margin = min(x, c['naxis1'] - x, y, c['naxis2'] - y)
        if 1 <= x <= c['naxis1'] and 1 <= y <= c['naxis2']:
            hits.append((fid, c['det_id'], x, y, margin))
        dist = max(0.0, 1 - x, x - c['naxis1'], 1 - y, y - c['naxis2'])
        if dist < best_dist:
            best_dist = dist
            best = (fid, c['det_id'], x, y, margin, dist)
    return hits, best


def main():
    ccds = load_focal_plane()
    print(f"Loaded focal-plane geometry: {len(ccds)} CCDs", flush=True)

    matches = pd.read_csv(ROOT / 'results' / 'hsc_matches.csv')
    targets = matches[(matches['n_exp_early_pm2d'] >= 1) & (matches['iau_name'] != 'SN 2023agm')].copy()

    # Priority order: Strong first, then Medium, then Single
    strong = ['2020adeu', '2021apd', '2022joj', '2022mdz', '2022oie', '2023ema', '2024pjj']
    medium = ['2021sve', '2022jdt', '2022lov', '2023eqp', '2025jyw']
    single = ['2021dlb', '2022lxq', '2022mbh', '2023jdk']
    order_map = {sid: (0, i) for i, sid in enumerate(strong)}
    order_map.update({sid: (1, i) for i, sid in enumerate(medium)})
    order_map.update({sid: (2, i) for i, sid in enumerate(single)})
    targets['tier_rank'] = targets['sn_id'].map(lambda s: order_map.get(s, (3, 99)))
    targets = targets.sort_values('tier_rank').reset_index(drop=True)

    # Collect all candidate shots across all 16 targets first so we can batch-fetch 00-headers
    all_shot_jobs = []
    per_target_dfs = {}
    for r in targets.itertuples():
        p = ROOT / 'data' / 'hsc_cache' / f'{r.sn_id}.txt'
        df = parse(p)
        df['sep'] = sep_deg(r.ra_deg, r.dec_deg, df['ra_deg'].values, df['dec_deg'].values)
        df = df[df['sep'] <= 0.80].copy()
        iso = (df['date_obs'] + 'T' + df['ut_start']).tolist()
        df['mjd'] = Time(iso, format='isot', scale='utc').mjd
        df['phase_fl_d'] = df['mjd'] - r.est_t_fl_mjd
        df['phase_disc_d'] = df['mjd'] - r.disc_mjd
        df['fid00'] = df['frameid'].str[:10] + '00'

        sci = df[(df['phase_fl_d'] >= -5.0) & (df['phase_fl_d'] <= 3.0)].copy()
        sci['role'] = 'science'
        sci_filts = set(sci['filter'].unique())

        pre = df[(df['mjd'] < r.est_t_fl_mjd - 15.0) & (df['filter'].isin(sci_filts))].copy()
        pre['role'] = 'template_pre'
        post = df[(df['mjd'] > r.disc_mjd + 180.0) & (df['filter'].isin(sci_filts))].copy()
        post['role'] = 'template_post'

        comb = pd.concat([sci, pre, post], ignore_index=True).sort_values('mjd').reset_index(drop=True)
        per_target_dfs[r.sn_id] = comb
        for _, row in comb.iterrows():
            all_shot_jobs.append((row['fid00'], row['date_obs']))

    uniq_00 = sorted(set(all_shot_jobs))
    print(f"Fetching {len(uniq_00)} unique CCD-00 headers from SMOKA...", flush=True)
    with ThreadPoolExecutor(8) as ex:
        hdrs_00_list = list(ex.map(lambda x: fetch_hdr(x[0], x[1]), uniq_00))
    hdrs_00 = dict(zip(uniq_00, hdrs_00_list))
    n_ok_00 = sum(1 for h in hdrs_00.values() if 'CRVAL1' in h)
    print(f"Loaded {n_ok_00}/{len(uniq_00)} CCD-00 headers with WCS.", flush=True)

    # Predict CCDs for all shots and collect exact CCD headers to verify
    ver_jobs = []
    pred_records = {}
    for r in targets.itertuples():
        comb = per_target_dfs[r.sn_id]
        rows = []
        for _, row in comb.iterrows():
            h00 = hdrs_00.get((row['fid00'], row['date_obs']), {})
            rec = {
                'iau_name': r.iau_name,
                'sn_id': r.sn_id,
                'role': row['role'],
                'shot': row['frameid'],
                'exp_id': row['exp_id'],
                'date': row['date_obs'],
                'ut_start': row['ut_start'],
                'mjd': row['mjd'],
                'phase_fl_d': row['phase_fl_d'],
                'phase_disc_d': row['phase_disc_d'],
                'filter': row['filter'],
                'object': row['object'],
                'exptime_s': row['exptime_s'],
                'lim_mag': row['lim_mag'],
                'sep_deg': row['sep'],
                'prop_id': h00.get('PROP-ID', ''),
                'prop_pi': h00.get('PROP-PI', ''),
            }
            if not h00 or 'CRVAL1' not in h00:
                rec.update({'ccd_fid': '', 'det_id': -1, 'x_pred': np.nan, 'y_pred': np.nan,
                            'edge_margin_px': np.nan, 'pred_status': 'no_hdr00'})
            else:
                base = int(row['frameid'][4:10])
                hits, best = predict_ccd(ccds, base, h00, r.ra_deg, r.dec_deg)
                if hits:
                    fid, det, x, y, margin = hits[0]
                    rec.update({'ccd_fid': fid, 'det_id': det, 'x_pred': round(x, 1), 'y_pred': round(y, 1),
                                'edge_margin_px': round(margin, 1), 'pred_status': 'on_ccd'})
                    ver_jobs.append((fid, row['date_obs']))
                else:
                    fid, det, x, y, margin, dist = best
                    rec.update({'ccd_fid': fid, 'det_id': det, 'x_pred': round(x, 1), 'y_pred': round(y, 1),
                                'edge_margin_px': round(margin, 1), 'pred_status': 'near_edge' if dist <= 80 else 'gap_or_off'})
                    if dist <= 80:
                        ver_jobs.append((fid, row['date_obs']))
            rows.append(rec)
        pred_records[r.sn_id] = pd.DataFrame(rows)

    uniq_ver = sorted(set(ver_jobs))
    print(f"Verifying {len(uniq_ver)} exact single-CCD headers from SMOKA...", flush=True)
    with ThreadPoolExecutor(8) as ex:
        hdrs_ver_list = list(ex.map(lambda x: fetch_hdr(x[0], x[1]), uniq_ver))
    hdrs_ver = dict(zip(uniq_ver, hdrs_ver_list))

    summary_rows = []
    for r in targets.itertuples():
        df = pred_records[r.sn_id].copy()
        df['x_ver'] = np.nan
        df['y_ver'] = np.nan
        df['edge_margin_ver_px'] = np.nan
        df['ver_ok'] = False

        for idx, row in df.iterrows():
            fid = row['ccd_fid']
            if not fid:
                continue
            h = hdrs_ver.get((fid, row['date']), {})
            if h and 'CRVAL1' in h:
                w = hdr_to_wcs(h)
                x, y = w.all_world2pix(r.ra_deg, r.dec_deg, 1)
                x, y = float(x), float(y)
                n1, n2 = int(h['NAXIS1']), int(h['NAXIS2'])
                margin = min(x, n1 - x, y, n2 - y)
                df.loc[idx, 'x_ver'] = round(x, 1)
                df.loc[idx, 'y_ver'] = round(y, 1)
                df.loc[idx, 'edge_margin_ver_px'] = round(margin, 1)
                df.loc[idx, 'ver_ok'] = bool(1 <= x <= n1 and 1 <= y <= n2)
                if not row['prop_id']:
                    df.loc[idx, 'prop_id'] = h.get('PROP-ID', '')

        tdir = BATCH_DIR / r.sn_id
        tdir.mkdir(parents=True, exist_ok=True)
        sci_df = df[df['role'] == 'science'].copy()
        tmpl_df = df[df['role'] != 'science'].copy()
        sci_df.to_csv(tdir / 'science_ccds.csv', index=False)
        tmpl_df.to_csv(tdir / 'template_ccds.csv', index=False)

        sci_ok = sci_df[sci_df['ver_ok']]
        tmpl_pre_ok = tmpl_df[(tmpl_df['role'] == 'template_pre') & (tmpl_df['ver_ok'])]
        tmpl_post_ok = tmpl_df[(tmpl_df['role'] == 'template_post') & (tmpl_df['ver_ok'])]
        tmpl_ok = tmpl_df[tmpl_df['ver_ok']]

        # Check template coverage per science filter
        sci_filts_ok = sorted(sci_ok['filter'].unique())
        tmpl_filts_ok = sorted(tmpl_ok['filter'].unique())
        missing_tmpl_filts = sorted(set(sci_filts_ok) - set(tmpl_filts_ok))

        tier = 'strong' if r.sn_id in strong else ('medium' if r.sn_id in medium else 'single')
        summary_rows.append({
            'tier': tier,
            'iau_name': r.iau_name,
            'sn_id': r.sn_id,
            'ra_deg': r.ra_deg,
            'dec_deg': r.dec_deg,
            'z': r.z,
            'dist_mpc': r.dist_mpc,
            'dist_mod': r.dist_mod,
            'av_mw': r.av_mw,
            'disc_mjd': r.disc_mjd,
            'est_t_fl_mjd': r.est_t_fl_mjd,
            'n_sci_shots': len(sci_df),
            'n_sci_on_ccd': len(sci_ok),
            'sci_filters_on_ccd': ','.join(sci_filts_ok),
            'n_tmpl_pre_on_ccd': len(tmpl_pre_ok),
            'n_tmpl_post_on_ccd': len(tmpl_post_ok),
            'tmpl_filters_on_ccd': ','.join(tmpl_filts_ok),
            'missing_tmpl_filters': ','.join(missing_tmpl_filts),
            'prop_ids': ','.join(sorted(set(x for x in sci_ok['prop_id'].dropna().unique() if x))),
            'min_phase_fl_d': round(float(sci_ok['phase_fl_d'].min()), 3) if len(sci_ok) else np.nan,
            'max_phase_fl_d': round(float(sci_ok['phase_fl_d'].max()), 3) if len(sci_ok) else np.nan,
        })

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(BATCH_DIR / 'step1_ccds_summary.csv', index=False)
    print("\n=== STEP 1 SUMMARY (16 TARGETS) ===")
    cols = ['tier', 'iau_name', 'dist_mpc', 'n_sci_shots', 'n_sci_on_ccd', 'sci_filters_on_ccd',
            'n_tmpl_pre_on_ccd', 'n_tmpl_post_on_ccd', 'missing_tmpl_filters', 'prop_ids']
    print(sum_df[cols].to_string(index=False))


if __name__ == '__main__':
    main()
