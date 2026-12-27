#!/usr/bin/env python3
"""Estimate supernova redshifts by cross-correlation against SNID templates-2.0.

This is a simplified SNID-style correlation (Blondin & Tonry 2007), not the
SNID executable:
  * templates: SNID templates-2.0 (Blondin et al.), log-wavelength binned,
    continuum removed, stored in data/snid_templates/templates-2.0/*.lnw
  * each input spectrum is rebinned to the same log-wavelength grid,
    continuum-divided by a smooth fit, apodized, and correlated.
  * for every template spectrum the correlation peak height r and the
    Tonry-Davis r-value are computed on a redshift grid.
  * the redshift is the median over the best-matching Type Ia template
    spectra; the scatter among them is reported as the uncertainty.

Used only for the missing-redshift SNe Ia, where no catalog redshift exists.
Output: results/missing_redshift_xcorr.csv
"""
import re
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import median_filter
from astropy.io import fits

ROOT = Path(__file__).resolve().parents[1]
TDIR = ROOT / "data" / "snid_templates" / "templates-2.0"
SPEC = ROOT / "data" / "raw" / "tns_spectra"


def read_lnw(path):
    lines = [l for l in open(path, errors="replace").read().split("\n") if l.strip()]
    h = lines[0].split()
    nspec, nbin = int(h[0]), int(h[1])
    name, subtype = h[5], h[7]
    # ages line: first line after header whose first token is 0 and has nspec+1 tokens
    # The wavelength block starts at the first line whose first value is > 1000.
    # The line immediately before it lists the phases of the nspec spectra.
    idx = None
    for i in range(1, len(lines)):
        t = lines[i].split()
        try:
            v = float(t[0])
        except ValueError:
            continue
        if v > 1000 and len(t) == nspec + 1:
            idx = i - 1
            break
    if idx is None:
        raise ValueError(f"cannot parse {path}")
    ages = np.array([float(x) for x in lines[idx].split()[1:]])
    data = []
    for l in lines[idx + 1: idx + 1 + nbin]:
        data.append([float(x) for x in l.split()])
    data = np.array(data)
    wave = data[:, 0]
    flux = data[:, 1:]
    return {"name": name, "subtype": subtype, "ages": ages, "wave": wave, "flux": flux}


def load_templates(types_prefix=("Ia",)):
    out = []
    for p in sorted(TDIR.glob("*.lnw")):
        t = read_lnw(p)
        if not t["subtype"].startswith(types_prefix):
            continue
        out.append(t)
    return out


def load_spectrum(p):
    p = Path(p)
    if p.suffix == ".fits":
        with fits.open(p) as f:
            h = f[0]
            d = np.array(h.data).squeeze().astype(float)
            crval = h.header.get("CRVAL1")
            cd = h.header.get("CD1_1", h.header.get("CDELT1"))
            if d.ndim == 2:
                d = d[d.shape[0] // 2]
            w = crval + cd * np.arange(len(d))
            return w, d
    ws, fs = [], []
    for line in open(p, errors="replace"):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.replace(",", " ").split()
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            continue
        if len(vals) >= 2:
            ws.append(vals[0]); fs.append(vals[1])
    return np.array(ws), np.array(fs)


def prep_input(w, f, grid):
    ok = np.isfinite(w) & np.isfinite(f)
    w, f = w[ok], f[ok]
    o = np.argsort(w)
    w, f = w[o], f[o]
    # drop duplicated wavelengths
    keep = np.concatenate([[True], np.diff(w) > 0])
    w, f = w[keep], f[keep]
    # mild smoothing for noisy spectra
    dw = np.median(np.diff(w))
    if dw < 4:
        f = median_filter(f, size=max(3, int(round(6 / dw)) | 1))
    fi = np.interp(grid, w, f, left=np.nan, right=np.nan)
    valid = np.isfinite(fi) & (grid >= w.min()) & (grid <= w.max())
    # continuum: polynomial in log wavelength on valid region, iterative clipping
    x = np.log(grid)
    cont = np.full_like(fi, np.nan)
    if valid.sum() > 20:
        m = valid.copy()
        for _ in range(3):
            c = np.polyfit(x[m], fi[m], 5)
            model = np.polyval(c, x)
            res = fi - model
            s = 1.4826 * np.median(np.abs(res[m] - np.median(res[m])))
            m = valid & (np.abs(res) < 3 * s)
        cont = np.polyval(c, x)
    norm = np.where(valid & (cont > 0), fi / cont - 1.0, 0.0)
    norm[~valid] = 0.0
    return norm, valid


def apodize(y, valid, frac=0.1):
    idx = np.where(valid)[0]
    out = y.copy()
    if len(idx) < 10:
        return out
    a, b = idx[0], idx[-1]
    n = b - a + 1
    k = int(frac * n)
    if k > 1:
        ramp = 0.5 * (1 - np.cos(np.pi * np.arange(k) / k))
        out[a:a + k] *= ramp
        out[b - k + 1:b + 1] *= ramp[::-1]
    return out


def correlate(inp, valid, temp, shifts):
    """Return correlation arrays for integer bin shifts (redshift)."""
    n = len(inp)
    a = inp - inp[valid].mean() if valid.any() else inp
    a = np.where(valid, a, 0.0)
    best = []
    t = temp.copy()
    tv = t != 0
    if tv.sum() < 50:
        return None
    t = t - t[tv].mean()
    t = np.where(tv, t, 0.0)
    # FFT correlation
    fa = np.fft.rfft(a, 2 * n)
    ft = np.fft.rfft(t, 2 * n)
    cc = np.fft.irfft(fa * np.conj(ft), 2 * n)
    res = []
    for s in shifts:
        res.append(cc[s % (2 * n)])
    res = np.array(res)
    norm = np.sqrt(np.sum(a ** 2) * np.sum(t ** 2))
    return res / norm if norm > 0 else res


def estimate(path, templates, zmin=-0.005, zmax=0.25, topn=15):
    w, f = load_spectrum(path)
    grid_t = templates[0]["wave"]
    n = len(grid_t)
    dln = np.log(grid_t[1] / grid_t[0])
    inp, valid = prep_input(w, f, grid_t)
    inp = apodize(inp, valid)
    shifts = np.arange(int(np.log(1 + zmin) / dln) - 1, int(np.log(1 + zmax) / dln) + 2)
    zs = np.exp(shifts * dln) - 1
    results = []
    for t in templates:
        for j in range(t["flux"].shape[1]):
            c = correlate(inp, valid, t["flux"][:, j], shifts)
            if c is None:
                continue
            k = int(np.argmax(c))
            if k == 0 or k == len(c) - 1:
                continue
            # parabolic refinement
            y0, y1, y2 = c[k - 1], c[k], c[k + 1]
            denom = (y0 - 2 * y1 + y2)
            dk = 0.5 * (y0 - y2) / denom if denom != 0 else 0.0
            z = np.exp((shifts[k] + dk) * dln) - 1
            # Tonry-Davis r: peak / sqrt(2) / antisymmetric noise
            anti = 0.5 * (c - c[::-1]) if len(c) > 3 else c
            sig = np.sqrt(np.mean(anti ** 2)) if len(anti) else np.nan
            rtd = c[k] / (np.sqrt(2) * sig) if sig and sig > 0 else np.nan
            results.append((c[k], rtd, z, t["name"], t["subtype"], t["ages"][j]))
    results.sort(key=lambda x: -x[0])
    top = results[:topn]
    zt = np.array([r[2] for r in top])
    return {
        "z_median": float(np.median(zt)),
        "z_scatter": float(1.4826 * np.median(np.abs(zt - np.median(zt)))),
        "best_r": float(top[0][0]),
        "best_rtd": float(top[0][1]),
        "best_template": f"{top[0][3]} {top[0][4]} age {top[0][5]:.1f}",
        "top": top,
        "wave_range": (float(np.nanmin(w)), float(np.nanmax(w))),
    }


def main():
    templates = load_templates(("Ia",))
    print("Ia templates:", len(templates), "spectra:", sum(t["flux"].shape[1] for t in templates))
    rows = []
    for p in sorted(SPEC.glob("*")):
        name = re.search(r"tns_(\w+?)_", p.name).group(1)
        e = estimate(p, templates)
        print(f"{name}: z={e['z_median']:.4f} +/- {e['z_scatter']:.4f}  r={e['best_r']:.3f} rTD={e['best_rtd']:.1f}  best {e['best_template']}  range {e['wave_range'][0]:.0f}-{e['wave_range'][1]:.0f}")
        zs = ",".join(f"{t[2]:.4f}" for t in e["top"])
        rows.append({"id": name, "z_xcorr": e["z_median"], "z_xcorr_scatter": e["z_scatter"],
                     "best_r": e["best_r"], "best_rtd": e["best_rtd"], "best_template": e["best_template"],
                     "top_z": zs, "spectrum_file": p.name})
    import pandas as pd
    pd.DataFrame(rows).to_csv(ROOT / "results" / "missing_redshift_xcorr.csv", index=False)


if __name__ == "__main__":
    main()
