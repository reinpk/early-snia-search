#!/usr/bin/env python3
"""Cleaner K2 reduction for the five newly extracted Type Ia curves.

Steps:
1. Use a large aperture so that K2 roll motion does not move the source out of
   the aperture. KSN2015a, SN 2017jc: 7x7. SN 2018alh, SN 2017flo: 5x5.
   SN 2017hbf: all collected pixels of the 7x7 stamp, because the source is
   close to the stamp edge.
2. Subtract the local background median.
3. Reject cadences with bad quality flags, non-finite pointing, |dx| or |dy| > 5,
   or a pointing jump > 0.25 pixel (thruster firing).
4. Moving-window joint fit across the full campaign:
   flux = a + b dt + c dt^2 + polynomial_2(dx, dy)
   in a window of +/- 1.0 day. Subtract the roll polynomial relative to its
   median in the window. Iterative 4-sigma clipping.
   Because each window is local, the roll model is fit on both sides of a
   mid-campaign roll reversal and is not extrapolated across the reversal.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits

ROOT = Path('/workspace/early-snia-ground/kepler_k2')
OUT = ROOT / 'joint_roll'
BAD = 1 | 2 | 4 | 8 | 32 | 32768

SNE = [
    # sn, epic, disc, aperture half-width or None for all collected
    ('KSN2015a', 211394078, 57176.0, 3),
    ('2017hbf', 250001081, 58024.216, None),
    ('2018alh', 212745249, 58197.435, 2),
    ('2017flo', 248797697, 57945.269, 2),
    ('2017jc', 246344673, 57761.214, 3),
]

def rollbasis(dx, dy, order=2):
    cols = [dx, dy, dx**2, dy**2, dx*dy]
    if order >= 3:
        cols += [dx**3, dy**3, dx**2*dy, dx*dy**2]
    return np.vstack(cols).T

def aperture(fl, coll, ci, ri, n):
    yy, xx = np.mgrid[0:fl.shape[1], 0:fl.shape[2]]
    if n is None:
        am = coll.copy()
        bmask = np.zeros_like(coll)
    else:
        am = coll & (np.abs(xx-ci) <= n) & (np.abs(yy-ri) <= n)
        bmask = coll & (np.hypot(xx-ci, yy-ri) >= n+2)
        if bmask.sum() < 4:
            bmask = coll & (np.hypot(xx-ci, yy-ri) >= n+1)
    s = np.nansum(np.where(np.isfinite(fl[:, am]), fl[:, am], 0.0), axis=1)
    nb = int(bmask.sum())
    if nb >= 3:
        bkg = np.nanmedian(fl[:, bmask], axis=1)
        s = s - bkg * am.sum()
    return s, int(am.sum()), nb

def moving_roll(t, y, dx, dy, half=1.0, order=2, nsig=4.0):
    R = rollbasis(dx, dy, order)
    corr = np.full(len(t), np.nan)
    clipped = np.zeros(len(t), bool)
    for i in range(len(t)):
        w = np.abs(t - t[i]) <= half
        if w.sum() < 15:
            continue
        tt = t[w] - t[i]
        X = np.column_stack([np.ones(w.sum()), tt, tt**2, R[w]])
        yy = y[w]
        g = np.ones(w.sum(), bool)
        coef = None
        for it in range(4):
            if g.sum() < 12:
                break
            coef = np.linalg.lstsq(X[g], yy[g], rcond=None)[0]
            res = yy - X @ coef
            s = 1.4826 * np.median(np.abs(res[g] - np.median(res[g])))
            if not np.isfinite(s) or s == 0:
                break
            g = np.abs(res - np.median(res[g])) < nsig * s
        if coef is None:
            continue
        roll_i = R[i] @ coef[3:]
        roll_ref = np.median(R[w] @ coef[3:])
        corr[i] = y[i] - (roll_i - roll_ref)
        # mark if this cadence itself is an outlier in its own window
        res_i = y[i] - (X @ coef)[np.argmin(np.abs(tt))]
    return corr

def bin6(t, y, width=0.25):
    ok = np.isfinite(t) & np.isfinite(y)
    t, y = t[ok], y[ok]
    k = np.floor((t - t.min()) / width).astype(int)
    rows = []
    for kk in np.unique(k):
        m = k == kk
        if m.sum() < 3:
            continue
        rows.append((np.mean(t[m]), np.median(y[m]), int(m.sum()),
                     1.4826*np.median(np.abs(y[m]-np.median(y[m])))/np.sqrt(m.sum())))
    return pd.DataFrame(rows, columns=['mjd', 'flux', 'n', 'bin_err'])

def main():
    Sx = pd.read_csv(ROOT / 'lc_extract_summary.csv')
    for sn, ep, disc, n in SNE:
        r = Sx[(Sx.sn_id == sn) & (Sx.target_id == ep)].iloc[0]
        with fits.open(ROOT / 'fits_cache' / r.filename) as h:
            fl = np.asarray(h[1].data['FLUX'], float)
            t = np.asarray(h[1].data['TIME'], float)
            p1 = np.asarray(h[1].data['POS_CORR1'], float)
            p2 = np.asarray(h[1].data['POS_CORR2'], float)
            q = np.asarray(h[1].data['QUALITY']).astype(int)
            ap = np.asarray(h[2].data)
        mjd = t + 2454833.0 - 2400000.5
        coll = (ap & 1) != 0
        y, na, nb = aperture(fl, coll, int(r.ci), int(r.ri), n)
        dx = p1 - np.nanmedian(p1)
        dy = p2 - np.nanmedian(p2)
        good = np.isfinite(mjd) & ((q & BAD) == 0) & np.isfinite(dx) & np.isfinite(dy)
        good &= (np.abs(dx) < 5) & (np.abs(dy) < 5) & np.isfinite(y)
        jx = np.abs(np.diff(dx, prepend=dx[0]))
        jy = np.abs(np.diff(dy, prepend=dy[0]))
        thr = (jx > 0.25) | (jy > 0.25)
        use = good & ~thr
        tt, yy, dxx, dyy = mjd[use], y[use], dx[use], dy[use]
        corr = moving_roll(tt, yy, dxx, dyy)
        df = pd.DataFrame(dict(mjd=tt, flux_raw=yy, flux_corr=corr, dx=dxx, dy=dyy))
        df.to_csv(OUT / f'{sn}_{ep}_joint_cadence.csv', index=False)
        b = bin6(tt, corr)
        b.to_csv(OUT / f'{sn}_{ep}_joint_6h.csv', index=False)
        print(sn, 'nap', na, 'nbkg', nb, 'used', int(use.sum()), 'thruster', int((good & thr).sum()), 'bins', len(b))

if __name__ == '__main__':
    main()
