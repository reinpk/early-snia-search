# Early SN Ia observations in ground-based archives, 2020-2026

Search for previously unknown ground-based observations of Type Ia supernovae at age < 2 days and fainter than absolute V magnitude -13 (M_V > -13).

The search covers three public sub-12-hour archives:
- ZTF high-cadence fields (IRSA IBE difference images and PSF cutouts, distance <= 80 Mpc).
- DECam (NOIRLab Astro Data Archive calibrated single-epoch exposures, distance <= 300 Mpc).
- Subaru HSC (SMOKA public archive, distance <= 600 Mpc).

The target sample covers spectroscopically confirmed Type Ia supernovae from 2020-12-01 to 2026-12-26. It reuses nearby host distances and Galactic dust from `/workspace/early-snia-tess/` when consistent with TNS spectroscopic redshifts.

## Environment

```bash
cd /workspace/early-snia-ground
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

The existing Python environment is `.venv/bin/python`.

## Reproduce

1. Build the 6-year catalog with TNS spectroscopic redshift priority:

```bash
.venv/bin/python scripts/build_catalog.py
```

2. Cross-match against public ZTF, DECam, and Subaru HSC archives:

```bash
.venv/bin/python scripts/crossmatch_ztf.py
.venv/bin/python scripts/download_decam_metadata.py
.venv/bin/python scripts/crossmatch_decam.py
.venv/bin/python scripts/crossmatch_hsc.py
```

3. Refresh tier metadata, select priority sub-12-hour targets, and run the combined 3-archive ranking:

```bash
.venv/bin/python scripts/select_priority_targets.py
.venv/bin/python scripts/refresh_matches_and_select_phase3.py
.venv/bin/python scripts/rank_targets.py
```

4. Run forced PSF difference photometry and rolling stacking (Phase 2 and Phase 3):

```bash
.venv/bin/python scripts/run_ztf_photometry.py
.venv/bin/python scripts/run_decam_photometry.py
.venv/bin/python scripts/run_ztf_photometry.py \
  --targets results/priority_phase3_ztf_decam.csv \
  --out-summary results/ztf_phase3_summary.csv \
  --out-candidates results/ztf_phase3_candidates.csv
.venv/bin/python scripts/run_decam_photometry.py \
  --targets results/priority_phase3_ztf_decam.csv \
  --out-summary results/decam_phase3_summary.csv \
  --out-candidates results/decam_phase3_candidates.csv
```

5. Run host-core PSF-matching tests, empirical control-aperture bootstrap vetting, master compilation, and publication plots:

```bash
.venv/bin/python scripts/psf_match_2021bzs.py
.venv/bin/python scripts/vet_candidates_bootstrap.py
.venv/bin/python scripts/vet_ztf_phase3_and_compile_master.py
.venv/bin/python scripts/generate_publication_plots.py
```

## Main outputs

- `REPORT.md` — full scientific report for 2020-2026.
- `data/snia_catalog_2020_2026.csv` — 9,264 spectroscopically confirmed SNe Ia (d <= 600 Mpc).
- `data/catalog_redshift_discrepancies.csv` — 883 objects where TNS z_SN and Rochester z_host differ by more than 0.005.
- `results/ztf_matches.csv` — ZTF exposure overlap for 324 verified-tier targets (157 with exposures).
- `results/decam_matches.csv` — DECam exposure overlap for 5,123 verified-tier targets (199 with exposures).
- `results/hsc_matches.csv` — Subaru HSC (SMOKA) exposure overlap for all 9,264 targets (4,736 covered any date, 38 in window, 28 sub-12-h, 1 verified-z sub-12-h with both pre-baseline and early coverage: SN 2023agm).
- `results/hsc_exposures.csv` — 230 individual public Subaru HSC exposures in `[t_fl - 5 d, t_fl + 3 d]`.
- `results/priority_targets.csv` — combined 3-archive ranking of 394 matched targets (199 DECam, 157 ZTF, 38 HSC).
- `results/master_photometry_summary.csv` — unified forced PSF photometry summary for 30 verified-z targets (19 ZTF and 11 DECam).
- `results/candidate_bootstrap_vetting.csv` — empirical 117- to 140-aperture spatial and temporal bootstrap p-values for standout detections and hints.
- `results/SN2021bzs_psf_match.csv` — direct, Gaussian seeing-matched, and Alard-Lupton basis kernel subtraction tests on SN 2021bzs.
- `results/lightcurves/` — per-epoch forced photometry and rolling 2 h, 6 h, 12 h, and 24 h stacked light curves.
- `results/plots/` — diagnostic light curves and the master early-depth overview figure.

## Method notes

ZTF photometry uses IRSA IBE difference images and exposure-specific PSF models. DECam photometry resamples calibrated NOIRLab CCD cutouts onto a common 161x161 tangent-plane grid, subtracts external or leave-one-out pre-explosion median templates, and fits a Moffat PSF. All uncertainties are scaled by empirical noise factors measured from control apertures and pre-explosion baselines. Absolute magnitudes use Schlafly & Finkbeiner (2011) Galactic extinction (R_V = 3.1) and flat LCDM distances (H0 = 70, Om0 = 0.3), or NED-D distances for nearby shared TESS hosts.
