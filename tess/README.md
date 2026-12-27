# Early SN Ia observations in TESS FFIs

Search for previously unknown TESS full-frame-image observations of Type Ia supernovae at age < 2 days and fainter than absolute magnitude M_V = -13 (M_V > -13).

The sample covers spectroscopically confirmed nearby SNe Ia from 2018-07-01 to 2026-12-26. The main nearby cut is z <= 0.015 for December 2020 onward, and d <= 40 Mpc / z <= 0.01 for July 2018 through November 2020.

## Environment

```bash
cd /workspace/early-snia-tess
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

The existing environment is `.venv/bin/python`.

## Reproduce

Catalog and cross-match, December 2020 to December 2026:

```bash
.venv/bin/python src/fetch_sources.py
.venv/bin/python src/parse_rochester.py
.venv/bin/python src/build_catalog.py
.venv/bin/python src/crossmatch_tess.py
.venv/bin/python src/tag_literature.py
```

2018-2020 extension and missing redshifts:

```bash
.venv/bin/python src/build_catalog_2018_2020.py
.venv/bin/python src/crossmatch_tess_2018_2020.py
.venv/bin/python src/snid_xcorr_redshift.py
.venv/bin/python src/resolve_missing_redshifts.py
```

Photometry and follow-up checks:

```bash
.venv/bin/python src/download_cutouts.py
.venv/bin/python src/run_photometry.py
.venv/bin/python src/run_photometry_2018_2020.py
.venv/bin/python src/recover_2026ayz_gap.py
.venv/bin/python src/analyze_2023hym.py
```

Cutouts are stored in `data/cutouts/` and are not required to be regenerated if already present. `run_photometry.py` overwrites `results/photometry_summary.csv`.

## Main outputs

- `REPORT.md` — results for 2018-2026
- `data/snia_catalog_2020_2026.csv` — 202 nearby confirmed SNe Ia
- `data/snia_catalog_2018_2020.csv` — 2018-2020 nearby candidates, with revision flags
- `data/tess_matched_snia.csv` — TESS matches for the 2020-2026 sample
- `data/tess_matched_snia_2018_2020.csv` — Sectors 1-31 matches
- `results/photometry_summary.csv` — difference photometry, 2020-2026
- `results/photometry_summary_2018_2020.csv` — 2018-2020 photometry and the off-silicon SN 2018htt row
- `results/photometry_summary_2018_2026.csv` — combined summary
- `results/missing_redshift_resolved.csv` — the 16 missing-redshift SNe Ia
- `results/SN2026ayz_gap_recovery.csv` — gap classification for SN 2026ayz
- `results/SN2023hym_tight_analysis.json` — bootstrap, distance, and literature notes for SN 2023hym
- `plots/` — light curves, stamps, gap analysis, and the SN 2023hym publication figure

## Method notes

Photometry uses 41x41 TESScut FFIs, quality and scattered-light masks, sub-pixel alignment, a pre-explosion reference, column-strap plus 9x9 median background correction, and forced PRF photometry. Magnitudes use m_T = -2.5 log10(flux) + 20.44, A_T = 0.62 A_V, and V - T = 0.

Debug scripts and figures are in `debug/`.
