#!/usr/bin/env python3
import glob, re, os, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from bs4 import BeautifulSoup
from astropy.wcs import WCS
from astropy.io import fits

RA_SN = 185.183833
DEC_SN = 47.663331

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

# Build 112-CCD focal plane map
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
    R_rel = np.round(CD0_inv @ CDk).astype(int)
    ccds.append({
        'delta_base': delta_base, 'ccd_num': ccd_num,
        'det_id': int(h.get('DET-ID', -1)),
        'crpix1': float(h['CRPIX1']), 'crpix2': float(h['CRPIX2']),
        'naxis1': int(h['NAXIS1']), 'naxis2': int(h['NAXIS2']),
        'R_rel': R_rel,
    })

def predict_ccd(shot_base_int, h00):
    CD_shot0 = np.array([[float(h00['CD1_1']), float(h00['CD1_2'])],
                         [float(h00['CD2_1']), float(h00['CD2_2'])]])
    crval1, crval2 = float(h00['CRVAL1']), float(h00['CRVAL2'])
    hits = []
    for c in ccds:
        CDk = CD_shot0 @ c['R_rel']
        fh = fits.Header()
        fh['NAXIS'] = 2; fh['NAXIS1'] = c['naxis1']; fh['NAXIS2'] = c['naxis2']
        fh['CTYPE1'] = 'RA---TAN'; fh['CTYPE2'] = 'DEC--TAN'
        fh['CRPIX1'] = c['crpix1']; fh['CRPIX2'] = c['crpix2']
        fh['CRVAL1'] = crval1; fh['CRVAL2'] = crval2
        fh['CD1_1'], fh['CD1_2'] = CDk[0, 0], CDk[0, 1]
        fh['CD2_1'], fh['CD2_2'] = CDk[1, 0], CDk[1, 1]
        w = WCS(fh)
        x, y = w.all_world2pix(RA_SN, DEC_SN, 1)
        x, y = float(x), float(y)
        fid = f"HSCA{shot_base_int + c['delta_base']:06d}{c['ccd_num']:02d}"
        margin = min(x, c['naxis1'] - x, y, c['naxis2'] - y)
        if 1 <= x <= c['naxis1'] and 1 <= y <= c['naxis2']:
            hits.append((fid, c['det_id'], x, y, margin))
    return hits

soup = BeautifulSoup(open('/workspace/smoka-agm/res_agm.html').read(), 'html.parser')
rows = []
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
    if len(tds) < 14:
        continue
    data_typ, obj, filt, exptime_s, lim_mag_s = tds[5], tds[6], tds[7], tds[11], tds[13]
    if filt != 'HSC-r2' or data_typ != 'OBJECT':
        continue
    try:
        exptime = float(exptime_s)
    except Exception:
        exptime = 0.0
    try:
        lim_mag = float(lim_mag_s)
    except Exception:
        lim_mag = np.nan
    rows.append({
        'shot': shot_id, 'date': date_obs, 'object': obj, 'filter': filt,
        'exptime_s': exptime, 'lim_mag': lim_mag,
        'fid00': shot_id[:10] + '00',
    })

tdf = pd.DataFrame(rows)
print(f"Non-Jan2023 HSC-r2 OBJECT shots: {len(tdf)}")
print(tdf.groupby(['date', 'exptime_s']).agg(n=('shot','count'), med_lim=('lim_mag','median')).to_string())

# Pick candidate template shots: exptime >= 60 s, preferring pre-2023 (guaranteed SN-free) + 2024
cands = tdf[(tdf.exptime_s >= 60) & (tdf.date < '2023-01-01')].sort_values(['lim_mag', 'exptime_s'], ascending=[False, False]).head(45)
print(f"Checking 00-headers for top {len(cands)} deep pre-2023 HSC-r2 template candidates...")
with ThreadPoolExecutor(8) as ex:
    hdrs00 = list(ex.map(lambda r: fetch_hdr(r[0], r[1]), zip(cands['fid00'], cands['date'])))

good = []
for (_, row), h00 in zip(cands.iterrows(), hdrs00):
    if not h00 or 'CRVAL1' not in h00:
        continue
    base = int(row['shot'][4:10])
    hits = predict_ccd(base, h00)
    if hits:
        fid, det, x, y, margin = hits[0]
        if margin >= 80:  # well away from CCD edge
            good.append({
                'role': 'template', 'shot': row['shot'], 'date': row['date'],
                'object': row['object'], 'filter': row['filter'],
                'exptime_s': row['exptime_s'], 'lim_mag': row['lim_mag'],
                'ccd_fid': fid, 'det_id': det, 'x_pred': round(x, 1), 'y_pred': round(y, 1),
                'edge_margin_px': round(margin, 1),
            })

gdf = pd.DataFrame(good)
print(f"Found {len(gdf)} well-centered pre-2023 HSC-r2 template CCDs (margin >= 80 px).")
if len(gdf) > 0:
    # Take top 25 deepest
    gdf = gdf.sort_values(['lim_mag', 'exptime_s'], ascending=[False, False]).head(25).reset_index(drop=True)
    with ThreadPoolExecutor(8) as ex:
        vh = list(ex.map(lambda r: fetch_hdr(r[0], r[1]), zip(gdf['ccd_fid'], gdf['date'])))
    ok = 0
    for idx, h in enumerate(vh):
        if h and 'CRVAL1' in h:
            w = hdr_to_wcs(h)
            x, y = w.all_world2pix(RA_SN, DEC_SN, 1)
            x, y = float(x), float(y)
            n1, n2 = int(h['NAXIS1']), int(h['NAXIS2'])
            gdf.loc[idx, 'x_ver'] = round(x, 1)
            gdf.loc[idx, 'y_ver'] = round(y, 1)
            gdf.loc[idx, 'ver_ok'] = (1 <= x <= n1 and 1 <= y <= n2)
            gdf.loc[idx, 'mjd'] = float(h.get('MJD', np.nan))
            if 1 <= x <= n1 and 1 <= y <= n2:
                ok += 1
    print(f"Verified on-CCD template frames: {ok}/{len(gdf)}")
    print(gdf[['ccd_fid','date','exptime_s','lim_mag','x_ver','y_ver','edge_margin_px']].head(15).to_string())
    gdf.to_csv('/workspace/early-snia-ground/data/hsc_2023agm/template_ccds.csv', index=False)
