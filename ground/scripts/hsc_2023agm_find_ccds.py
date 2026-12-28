#!/usr/bin/env python3
import glob, re, os, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.wcs import WCS
from astropy.io import fits

RA_SN = 185.183833
DEC_SN = 47.663331

os.makedirs('/workspace/smoka-agm/headers', exist_ok=True)
os.makedirs('/workspace/early-snia-ground/data/hsc_2023agm', exist_ok=True)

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
        f'/workspace/smoka-agm/headers/{fid}.html',
        f'/workspace/early-snia-ground/data/hsc_program_agm/headers/{fid}.html',
    ]:
        if os.path.exists(p) and os.path.getsize(p) > 2000:
            return parse_smoka_hdr(open(p).read())
    url = f'https://smoka.nao.ac.jp/info.jsp?frameid={fid}&date_obs={date}&i=0'
    for k in range(3):
        try:
            r = requests.get(url, timeout=30)
            if r.ok and 'Original FITS Header' in r.text:
                open(f'/workspace/smoka-agm/headers/{fid}.html', 'w').write(r.text)
                return parse_smoka_hdr(r.text)
        except Exception:
            pass
        time.sleep(1.5 * (k + 1))
    return {}

# 1. Build 112-CCD focal-plane map relative to CCD 00 using HSCA295056/57
h0 = parse_smoka_hdr(open('/workspace/smoka-agm/headers/HSCA29505600.html').read())
CD0 = np.array([[float(h0['CD1_1']), float(h0['CD1_2'])],
                [float(h0['CD2_1']), float(h0['CD2_2'])]])
CD0_inv = np.linalg.inv(CD0)

ccds = []
for f in sorted(glob.glob('/workspace/smoka-agm/headers/HSCA29505[67]*.html')):
    h = parse_smoka_hdr(open(f).read())
    if 'CRPIX1' not in h:
        continue
    fid = os.path.basename(f).replace('.html', '')
    delta_base = int(fid[4:10]) - 295056
    ccd_num = int(fid[10:12])
    CDk = np.array([[float(h['CD1_1']), float(h['CD1_2'])],
                    [float(h['CD2_1']), float(h['CD2_2'])]])
    # CDk = CD0 @ R_rel  => R_rel = CD0_inv @ CDk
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

def predict_ccd(shot_base_int, h00):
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
        x, y = w.all_world2pix(RA_SN, DEC_SN, 1)
        x, y = float(x), float(y)
        fid = f"HSCA{shot_base_int + c['delta_base']:06d}{c['ccd_num']:02d}"
        margin = min(x, c['naxis1'] - x, y, c['naxis2'] - y)
        if 1 <= x <= c['naxis1'] and 1 <= y <= c['naxis2']:
            hits.append((fid, c['det_id'], x, y, margin))
        dist = max(0, 1 - x, x - c['naxis1'], 1 - y, y - c['naxis2'])
        if dist < best_dist:
            best_dist = dist
            best = (fid, c['det_id'], x, y, margin)
    return hits, best

# 2. Check all 81 Jan 14-17 2023 shots
exp = pd.read_csv('/workspace/early-snia-ground/results/hsc_exposures.csv')
agm = exp[exp.sn_id == '2023agm'].sort_values('mjd').copy()
agm['date'] = agm['obs_start_utc'].str[:10]
agm['fid00'] = agm['frameid'].str[:10] + '00'

print(f"Fetching/loading {len(agm)} science 00-headers...")
with ThreadPoolExecutor(8) as ex:
    hdrs00 = list(ex.map(lambda row: fetch_hdr(row[0], row[1]), zip(agm['fid00'], agm['date'])))

sci_rows = []
for (_, row), h00 in zip(agm.iterrows(), hdrs00):
    if not h00 or 'CRVAL1' not in h00:
        sci_rows.append({'shot': row['frameid'], 'date': row['date'], 'status': 'no_hdr00'})
        continue
    base = int(row['frameid'][4:10])
    hits, best = predict_ccd(base, h00)
    if hits:
        fid, det, x, y, margin = hits[0]
        sci_rows.append({
            'role': 'science', 'shot': row['frameid'], 'date': row['date'],
            'mjd': row['mjd'], 'phase_fl_d': row['phase_fl_d'], 'phase_disc_d': row['phase_disc_d'],
            'filter': row['filter'], 'exptime_s': row['exptime_s'], 'lim_mag': row['lim_mag'],
            'ccd_fid': fid, 'det_id': det, 'x_pred': round(x, 1), 'y_pred': round(y, 1),
            'edge_margin_px': round(margin, 1), 'status': 'on_ccd'
        })
    else:
        fid, det, x, y, margin = best
        sci_rows.append({
            'role': 'science', 'shot': row['frameid'], 'date': row['date'],
            'mjd': row['mjd'], 'phase_fl_d': row['phase_fl_d'], 'phase_disc_d': row['phase_disc_d'],
            'filter': row['filter'], 'exptime_s': row['exptime_s'], 'lim_mag': row['lim_mag'],
            'ccd_fid': fid, 'det_id': det, 'x_pred': round(x, 1), 'y_pred': round(y, 1),
            'edge_margin_px': round(margin, 1), 'status': 'gap_or_off'
        })

sdf = pd.DataFrame(sci_rows)
print("=== Science shots summary ===")
print(sdf.groupby(['date', 'status', 'exptime_s']).size())

# Verify actual CCD header for all on_ccd science frames
on_sci = sdf[sdf.status == 'on_ccd'].copy()
print(f"Verifying {len(on_sci)} exact CCD headers from SMOKA...")
with ThreadPoolExecutor(8) as ex:
    ver_hdrs = list(ex.map(lambda r: fetch_hdr(r[0], r[1]), zip(on_sci['ccd_fid'], on_sci['date'])))

verified_ok = 0
for idx, h in zip(on_sci.index, ver_hdrs):
    if h and 'CRVAL1' in h:
        w = hdr_to_wcs(h)
        x, y = w.all_world2pix(RA_SN, DEC_SN, 1)
        x, y = float(x), float(y)
        n1, n2 = int(h['NAXIS1']), int(h['NAXIS2'])
        sdf.loc[idx, 'x_ver'] = round(x, 1)
        sdf.loc[idx, 'y_ver'] = round(y, 1)
        sdf.loc[idx, 'ver_ok'] = (1 <= x <= n1 and 1 <= y <= n2)
        if 1 <= x <= n1 and 1 <= y <= n2:
            verified_ok += 1
print(f"Verified on-CCD science frames: {verified_ok}/{len(on_sci)}")
sdf.to_csv('/workspace/early-snia-ground/data/hsc_2023agm/science_ccds.csv', index=False)

# 3. Parse res_agm.html for pre-2023 and post-2023 HSC-r2 template candidates!
from bs4 import BeautifulSoup
soup = BeautifulSoup(open('/workspace/smoka-agm/res_agm.html').read(), 'html.parser')
tmpl_cands = []
for tr in soup.find_all('tr'):
    inp = tr.find('input', {'name': 'frameinfo'})
    if not inp:
        continue
    val = inp.get('value', '')
    parts = val.split()
    if len(parts) != 2:
        continue
    shot_id, date_obs = parts
    if '2023-01-13' <= date_obs <= '2023-01-20':
        continue
    tds = [td.get_text(strip=True) for td in tr.find_all('td')]
    row_txt = ' '.join(tds)
    if 'HSC-r2' not in row_txt:
        continue
    # Find exptime and lim_mag
    # columns from search.py: FRAMEID, DATE_OBS, DATA_TYPE, OBJECT, FILTER, RA2000, DEC2000, UT_START, EXPTIME, EXP_ID, LIM_MAG
    tmpl_cands.append({'shot': shot_id, 'date': date_obs, 'tds': tds})

print(f"Total non-Jan2023 HSC-r2 shots in res_agm.html: {len(tmpl_cands)}")
if tmpl_cands:
    print("Sample td row:", tmpl_cands[0]['tds'][:15])
