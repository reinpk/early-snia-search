#!/usr/bin/env python3
"""Build the seven K2 Type Ia curves used in the B-max charts.

Published curves:
  SN 2018oh  : Dimitriadis et al. 2019, ApJL 870, L1, VizieR J/ApJ/870/L1 table2.
               Apparent Kepler magnitudes. 3-sigma upper limits before the rise.
  SN 2018agk : Wang et al. 2021, ApJ 923, 167, VizieR J/ApJ/923/167 fig2.
               Net counts. Host baseline subtracted. Zero point zp = 25.219.

Newly extracted curves:
  KSN2015a, SN 2017hbf, SN 2018alh, SN 2017flo, SN 2017jc.
  Large-aperture photometry plus a moving-window joint roll model.
  See reduce_five.py.

All curves are binned to 6 hours.
M_V = Kp - DM - A_V(MW), with DM and A_V from kepler_k2_snia_crossmatch.csv.
Kp is treated as approximate V.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path('/workspace/early-snia-ground/kepler_k2')
PUB = ROOT / 'published_lc'
JR = ROOT / 'joint_roll'
KP_ZP = 25.3
WANG_ZP = 25.219

cross = pd.read_csv(ROOT / 'kepler_k2_snia_crossmatch.csv').set_index('sn_id')

def dm_av(sn):
    r = cross.loc[sn]
    return float(r.dist_mod), float(r.av_mw), float(r.z), float(r.dist_mpc)

def mv_of(flux, dm, av, zp=KP_ZP):
    flux = np.asarray(flux, float)
    out = np.full(flux.shape, np.nan)
    ok = flux > 0
    out[ok] = zp - 2.5 * np.log10(flux[ok]) - dm - av
    return out

def robust_sigma(y):
    y = np.asarray(y, float)
    y = y[np.isfinite(y)]
    if len(y) < 3:
        return np.nan
    return 1.4826 * np.median(np.abs(y - np.median(y)))

def bin_median(t, y, width=0.25, min_n=3):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    if len(t) == 0:
        return pd.DataFrame(columns=['mjd', 'flux', 'n'])
    k = np.floor((t - t.min()) / width).astype(int)
    rows = []
    for kk in np.unique(k):
        m = k == kk
        if m.sum() < min_n:
            continue
        rows.append((float(np.mean(t[m])), float(np.median(y[m])), int(m.sum())))
    return pd.DataFrame(rows, columns=['mjd', 'flux', 'n'])

def load_vizier(path):
    d = pd.read_csv(path, sep='\t', comment='#')
    d = d[pd.to_numeric(d.iloc[:, 0], errors='coerce').notna()].copy()
    return d

def published_2018oh():
    dm, av, z, dist = dm_av('2018oh')
    d = load_vizier(PUB / 'dimitriadis2019_sn2018oh_k2.tsv')
    d['MJD'] = pd.to_numeric(d.MJD)
    d['Kpmag'] = pd.to_numeric(d.Kpmag)
    d['lim'] = d.l_Kpmag.fillna('').astype(str).str.contains('<')
    d['flux'] = np.where(~d.lim, 10 ** (-0.4 * (d.Kpmag - KP_ZP)), np.nan)
    # 3-sigma flux limit of each non-detection cadence
    d['flux3'] = np.where(d.lim, 10 ** (-0.4 * (d.Kpmag - KP_ZP)), np.nan)
    t0 = d.MJD.min()
    d['k'] = np.floor((d.MJD - t0) / 0.25).astype(int)
    rows = []
    for kk, g in d.groupby('k'):
        det = g[(~g.lim) & np.isfinite(g.flux)]
        lim = g[g.lim & np.isfinite(g.flux3)]
        rows.append(dict(
            mjd=float(g.MJD.mean()),
            flux=float(det.flux.median()) if len(det) else np.nan,
            n=int(len(g)),
            n_det=int(len(det)),
            n_lim=int(len(lim)),
            flux3=float(lim.flux3.median()) if len(lim) else np.nan,
        ))
    b = pd.DataFrame(rows).sort_values('mjd').reset_index(drop=True)
    # Sustained rise: first bin at or after MJD 58144.55 with at least 6 detections.
    rise = b[(b.mjd >= 58144.55) & (b.n_det >= 6)]
    t_start = float(rise.mjd.iloc[0])
    b['sn_flux'] = b.flux
    # 5-sigma 6-hour limit from the published 3-sigma 30-min limits in the bin.
    # sigma_30 = flux3 / 3; sigma_6h = sigma_30 / sqrt(n); 5 sigma_6h.
    b['lim_flux'] = 5.0 * (b.flux3 / 3.0) / np.sqrt(b.n.clip(lower=1))
    pre = b[b.mjd < t_start]
    # If a pre-rise bin has no limit value, use the median pre-rise limit.
    med_lim = float(np.nanmedian(pre.lim_flux))
    b['lim_flux'] = b.lim_flux.fillna(med_lim)
    sig = med_lim / 5.0
    return b, dict(t_start=t_start, sig6h=sig, dm=dm, av=av, z=z, dist=dist,
                   zp=KP_ZP, host=np.nan, source='Dimitriadis et al. 2019, ApJL 870, L1, VizieR J/ApJ/870/L1 table2')

def published_2018agk():
    dm, av, z, dist = dm_av('2018agk')
    w = load_vizier(PUB / 'wang2021_sn2018agk_k2.tsv')
    for c in ['MJD', 'Net']:
        w[c] = pd.to_numeric(w[c], errors='coerce')
    w['mjd'] = w.MJD + 54832.5  # TIME is BKJD; MJD = BKJD + 54832.5
    pre = w[(w.mjd < 58185.5) & w.Net.notna()]
    base = float(pre.Net.median())
    w['sn'] = w.Net - base
    b = bin_median(w.mjd.values, w.sn.values)
    preb = b[b.mjd < 58185.5]
    sig = robust_sigma(preb.flux.values)
    # rise start: first bin after 58186.0 with flux >= 3 sigma and the next bin also >= 3 sigma
    t_start = np.nan
    for i in range(len(b) - 1):
        if b.mjd.iloc[i] < 58186.0:
            continue
        if b.flux.iloc[i] >= 3 * sig and b.flux.iloc[i + 1] >= 3 * sig:
            t_start = float(b.mjd.iloc[i])
            break
    b['sn_flux'] = b.flux
    b['lim_flux'] = 5.0 * sig
    b['n_det'] = b.n
    return b, dict(t_start=t_start, sig6h=sig, dm=dm, av=av, z=z, dist=dist,
                   zp=WANG_ZP, host=base,
                   source='Wang et al. 2021, ApJ 923, 167, VizieR J/ApJ/923/167 fig2')

PRE_WINDOWS = {
    'KSN2015a': (57139.2, 57166.5),
    '2017hbf': (57989.0, 58010.0),
    '2018alh': (58179.0, 58191.0),
    '2017flo': (57905.0, 57936.0),
    '2017jc': (57738.0, 57748.5),
}
APERTURE = {
    'KSN2015a': '7x7, background subtracted',
    '2017hbf': 'all 49 collected pixels of the 7x7 stamp; no background pixels remain',
    '2018alh': '5x5, background subtracted',
    '2017flo': '5x5, background subtracted',
    '2017jc': '7x7, background subtracted',
}
EPIC = {'KSN2015a': 211394078, '2017hbf': 250001081, '2018alh': 212745249,
        '2017flo': 248797697, '2017jc': 246344673}

def new_curve(sn):
    dm, av, z, dist = dm_av(sn)
    ep = EPIC[sn]
    b = pd.read_csv(JR / f'{sn}_{ep}_joint_6h.csv')
    a, c = PRE_WINDOWS[sn]
    pre = b[(b.mjd >= a) & (b.mjd <= c)]
    coef = np.polyfit(pre.mjd.values, pre.flux.values, 1)
    baseline = np.polyval(coef, b.mjd.values)
    b['baseline'] = baseline
    b['sn_flux'] = b.flux.values - baseline
    resid = pre.flux.values - np.polyval(coef, pre.mjd.values)
    sig = robust_sigma(resid)
    host = float(np.median(pre.flux.values))
    # rise start: first bin after the pre window with sn_flux >= 3 sigma,
    # and at least 3 of the next 4 bins >= 2.5 sigma
    t_start = np.nan
    for i in range(len(b)):
        if b.mjd.iloc[i] < c:
            continue
        nxt = b.iloc[i:i + 5]
        if b.sn_flux.iloc[i] >= 3 * sig and (nxt.sn_flux >= 2.5 * sig).mean() >= 0.6:
            t_start = float(b.mjd.iloc[i])
            break
    b['lim_flux'] = 5.0 * sig
    slope = float(coef[0])
    return b, dict(t_start=t_start, sig6h=sig, dm=dm, av=av, z=z, dist=dist,
                   zp=KP_ZP, host=host, slope=slope, aperture=APERTURE[sn],
                   pre_window=f'{a:.1f}-{c:.1f}')

def k2_peak(b, disc):
    s = b.sn_flux.rolling(9, center=True, min_periods=3).median().values
    tt = b.mjd.values
    w = (tt > disc - 8) & (tt < disc + 22) & np.isfinite(s)
    smax = np.nanmax(np.where(w, s, np.nan))
    imax = int(np.nanargmax(np.where(w, s, np.nan)))
    idx = set(np.where(w & (s >= 0.99 * smax))[0].tolist())
    left = imax
    while left - 1 in idx:
        left -= 1
    right = imax
    while right + 1 in idx:
        right += 1
    block = np.arange(left, right + 1)
    wgt = s[block] - 0.99 * smax + 1e-6
    return float(np.average(tt[block], weights=wgt)), float(tt[left]), float(tt[right])

def classify(b, meta, tb):
    sig = meta['sig6h']
    t_start = meta['t_start']
    z = meta['z']
    dm, av, zp = meta['dm'], meta['av'], meta['zp']
    b = b.copy()
    b['phase'] = (b.mjd - tb) / (1.0 + z)
    b['Mv'] = mv_of(b.sn_flux.values, dm, av, zp)
    b['Mv_err'] = 1.0857 * sig / b.sn_flux.where(b.sn_flux > 0, np.nan)
    b['snr'] = b.sn_flux / sig
    lim_mv = float(mv_of([5.0 * sig if 'lim_flux' not in b else np.nanmedian(b.lim_flux)], dm, av, zp)[0])
    # per-bin limit magnitude
    b['lim_Mv'] = mv_of(b.lim_flux.values, dm, av, zp)
    det = (b.mjd >= t_start - 1e-6) & (b.sn_flux >= 3.0 * sig) & (b.sn_flux > 0)
    # published 2018oh: require detections in the bin
    if 'n_det' in b.columns and b.n_det.notna().any() and meta.get('published_oh'):
        det = det & (b.n_det >= 6)
    ul = b.mjd < t_start - 1e-6
    b['kind'] = np.where(det, 'detection', np.where(ul, 'upper_limit', 'dropout_or_low'))
    b['Mv_plot'] = np.where(b.kind == 'detection', b.Mv,
                            np.where(b.kind == 'upper_limit', b.lim_Mv, np.nan))
    return b, lim_mv

def main():
    curves = {}
    metas = {}
    b, m = published_2018oh()
    m['published_oh'] = True
    curves['SN 2018oh'] = b
    metas['SN 2018oh'] = m
    b, m = published_2018agk()
    curves['SN 2018agk'] = b
    metas['SN 2018agk'] = m
    for sn, name in [('KSN2015a', 'KSN2015a'), ('2017hbf', 'SN 2017hbf'),
                     ('2018alh', 'SN 2018alh'), ('2017flo', 'SN 2017flo'),
                     ('2017jc', 'SN 2017jc')]:
        b, m = new_curve(sn)
        curves[name] = b
        metas[name] = m

    disc = {'SN 2018oh': 58153.49, 'SN 2018agk': 58187.796, 'KSN2015a': 57176.0,
            'SN 2017hbf': 58024.216, 'SN 2018alh': 58197.435, 'SN 2017flo': 57945.269,
            'SN 2017jc': 57761.214}
    tb_pub = {'SN 2018oh': 58162.7, 'SN 2018agk': 58204.178}

    out_pts = []
    summary = []
    for name, b in curves.items():
        meta = metas[name]
        tk2, plo, phi = k2_peak(b, disc[name])
        if name in tb_pub:
            tb = tb_pub[name]
        else:
            tb = tk2
        bb, lim_mv = classify(b, meta, tb)
        bb['sn'] = name
        curves[name] = bb
        d = bb[bb.kind == 'detection']
        first = d.iloc[0]
        near = d[np.abs(d.mjd - tk2) <= 3.0]
        ipk = near.sn_flux.idxmax()
        summary.append(dict(
            sn=name,
            status='published' if name in tb_pub else 'newly extracted',
            distance_mpc=round(meta['dist'], 1),
            z=meta['z'],
            t_Bmax_mjd=round(tb, 3),
            t_K2peak_mjd=round(tk2, 3),
            t_start_mjd=round(meta['t_start'], 3),
            earliest_det_mjd=round(float(first.mjd), 3),
            earliest_det_phase_rest_d=round(float(first.phase), 2),
            earliest_det_Mv=round(float(first.Mv), 2),
            earliest_det_snr=round(float(first.snr), 1),
            peak_6h_mjd=round(float(near.loc[ipk, 'mjd']), 3),
            peak_Mv=round(float(near.loc[ipk, 'Mv']), 2),
            peak_sn_flux=round(float(near.loc[ipk, 'sn_flux']), 2),
            lim5sig_6h_Mv=round(float(lim_mv), 2),
            sig6h=round(float(meta['sig6h']), 3),
            host_baseline_flux=round(float(meta['host']), 2) if np.isfinite(meta['host']) else np.nan,
            zp=meta['zp'],
            source=meta.get('source', 'this work, large aperture + moving-window joint roll model'),
            aperture=meta.get('aperture', ''),
        ))
        out_pts.append(bb)
        print(name, 't_start', round(meta['t_start'], 3), 'sig', round(meta['sig6h'], 2),
              'host', meta['host'], 'peakMv', round(float(near.loc[ipk, 'Mv']), 2),
              'first', round(float(first.phase), 2), round(float(first.Mv), 2),
              'lim', round(float(lim_mv), 2), 'tk2', round(tk2, 3))

    pts = pd.concat(out_pts, ignore_index=True)
    pts.to_csv(JR / 'k2_seven_rises_bmax_points_raw.csv', index=False)
    pd.DataFrame(summary).to_csv(JR / 'k2_seven_rises_bmax_summary_raw.csv', index=False)
    print('wrote raw points and summary')

if __name__ == '__main__':
    main()
