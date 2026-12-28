#!/usr/bin/env python3
"""STEP 2: Submit SMOKA DataRequests for the 16 remaining HSC early Ia candidates.
NEVER prints, logs, or commits credentials from /workspace/.smoka-credentials.
"""
import argparse
import json
import re
import time
from pathlib import Path

import pandas as pd
import requests
from bs4 import BeautifulSoup

ROOT = Path('/workspace/early-snia-ground')
BATCH = ROOT / 'data' / 'hsc_batch'


def load_smoka_id():
    creds = {}
    with open('/workspace/.smoka-credentials') as fh:
        for line in fh:
            line = line.strip()
            if '=' in line:
                k, v = line.split('=', 1)
                creds[k.strip()] = v.strip()
    return creds['SMOKAID']


def stage_target(smoka_id, sn_id, iau_name):
    tdir = BATCH / sn_id
    meta_path = tdir / 'smoka_request.json'
    if meta_path.exists():
        meta = json.loads(meta_path.read_text())
        if meta.get('status') == 'staged' and meta.get('full_request_id'):
            print(f"[{iau_name}] Already staged: {meta['full_request_id']} ({meta['totalnum']} frames, {meta['bytes_str']})", flush=True)
            return meta

    sci = pd.read_csv(tdir / 'science_ccds.csv')
    sci_ok = sci[sci['ver_ok'] == True].copy()
    tmpl = pd.read_csv(tdir / 'template_ccds.csv')
    tmpl_ok = tmpl[(tmpl['ver_ok'] == True) & (tmpl['role'] == 'template_pre')].copy()

    frameinfos = []
    for _, r in sci_ok.iterrows():
        frameinfos.append(f"{r['ccd_fid']} {r['date']}")
    for _, r in tmpl_ok.iterrows():
        frameinfos.append(f"{r['ccd_fid']} {r['date']}")

    # Deduplicate preserving order
    frameinfos = list(dict.fromkeys(frameinfos))
    if not frameinfos:
        meta = {'sn_id': sn_id, 'iau_name': iau_name, 'status': 'no_frames', 'totalnum': 0}
        meta_path.write_text(json.dumps(meta, indent=2))
        return meta

    s = requests.Session()
    s.get('https://smoka.nao.ac.jp/HSCsearch.jsp', timeout=30)

    payload1 = [
        ('search_type', ''),
        ('action', 'Datarequest (for 1-1000)'),
    ] + [('frameinfo', fi) for fi in frameinfos]

    r1 = s.post('https://smoka.nao.ac.jp/datarequest', data=payload1, timeout=120)
    soup1 = BeautifulSoup(r1.text, 'html.parser')
    req_id_inp = soup1.find('input', {'name': 'requestid'})
    totalnum_inp = soup1.find('input', {'name': 'totalnum'})
    if not req_id_inp:
        txt_err = soup1.get_text(" ", strip=True)[:500]
        print(f"[{iau_name}] ERROR Step 1: {txt_err}", flush=True)
        meta = {'sn_id': sn_id, 'iau_name': iau_name, 'status': 'error_step1', 'error': txt_err}
        meta_path.write_text(json.dumps(meta, indent=2))
        return meta

    requestid = req_id_inp['value']
    totalnum = totalnum_inp['value'] if totalnum_inp else str(len(frameinfos))
    txt1 = soup1.get_text(" ", strip=True)
    m_bytes = re.search(r'Bytes of requested frames[^0-9]*([0-9,]+)', txt1)
    bytes_str = m_bytes.group(1) if m_bytes else ''
    bytes_int = int(bytes_str.replace(',', '')) if bytes_str else 0

    payload2 = [
        ('account', smoka_id),
        ('media', 'FTP'),
        ('compress', 'NN'),
        ('purpose', 'research/other'),
        ('totalnum', totalnum),
        ('mcs_flg', 'OFF'),
        ('search_type', ''),
        ('requestid', requestid),
        ('action', 'OK'),
    ] + [('frameinfo', fi) for fi in frameinfos]

    r2 = s.post('https://smoka.nao.ac.jp/datarequest', data=payload2, timeout=120)
    safe_html = r2.text.replace(smoka_id, '[SMOKAID]')
    (tdir / 'smoka_submitted.html').write_text(safe_html)

    soup2 = BeautifulSoup(r2.text, 'html.parser')
    txt2 = soup2.get_text(" ", strip=True)
    m_full = re.search(r'Request ID\s+([A-Za-z0-9_]+)', txt2)
    full_req_id = m_full.group(1) if m_full else ''
    if not full_req_id or 'Thank you for your request' not in txt2:
        print(f"[{iau_name}] WARNING Step 2 unexpected response: {txt2[:400]}", flush=True)
        meta = {
            'sn_id': sn_id, 'iau_name': iau_name, 'status': 'error_step2',
            'requestid': requestid, 'full_request_id': full_req_id,
            'error': txt2[:400].replace(smoka_id, '[SMOKAID]'),
        }
        meta_path.write_text(json.dumps(meta, indent=2))
        return meta

    meta = {
        'sn_id': sn_id,
        'iau_name': iau_name,
        'status': 'staged',
        'requestid': requestid,
        'full_request_id': full_req_id,
        'n_science': int(len(sci_ok)),
        'n_template': int(len(tmpl_ok)),
        'totalnum': int(totalnum),
        'bytes': bytes_int,
        'bytes_str': bytes_str,
        'size_mb': round(bytes_int / 1e6, 1),
        'compress': 'NN',
        'submitted_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'frames': frameinfos,
    }
    meta_path.write_text(json.dumps(meta, indent=2))
    print(f"[{iau_name}] STAGED: {full_req_id} | {len(sci_ok)} sci + {len(tmpl_ok)} tmpl = {totalnum} frames | {meta['size_mb']} MB", flush=True)
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--limit', type=int, default=None)
    args = ap.parse_args()

    smoka_id = load_smoka_id()
    sum_df = pd.read_csv(BATCH / 'step1_ccds_summary.csv')
    if args.limit:
        sum_df = sum_df.head(args.limit)

    results = []
    for i, r in enumerate(sum_df.itertuples(), 1):
        meta = stage_target(smoka_id, r.sn_id, r.iau_name)
        results.append(meta)
        if i < len(sum_df):
            time.sleep(2.5)

    out_df = pd.DataFrame([{k: v for k, v in m.items() if k != 'frames'} for m in results])
    out_df.to_csv(BATCH / 'step2_staging_results.csv', index=False)
    print(f"\nDone: {sum(m.get('status') == 'staged' for m in results)}/{len(results)} staged.", flush=True)


if __name__ == '__main__':
    main()
