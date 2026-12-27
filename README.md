# Archival Search for Ultra-Early Type Ia Supernovae (2018–2026)

Complete space- and ground-based archival search for previously unreported Type Ia supernova observations at **age < 2 days** and **fainter than $M_V = -13$** across four public sub-12-hour archives: **TESS Full-Frame Images** (Sectors 1–111), **ZTF** (IRSA IBE), **DECam** (NOIRLab), and **Subaru HSC** (SMOKA).

- **Full PDF Report:** [`Early_SNIa_Sub12h_Search_2026.pdf`](./Early_SNIa_Sub12h_Search_2026.pdf)
- **TESS Detailed Report:** [`tess/REPORT.md`](./tess/REPORT.md)
- **Ground Detailed Report:** [`ground/REPORT.md`](./ground/REPORT.md)

## Headline Results

| Archive | Window | Distance Tier | Catalog Targets | Matched Targets | Photometry Completed | New Unreported `< 2 d, M_V > -13` Detections | Standout Findings |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| **TESS FFIs** (Sectors 1–111) | 2018–2026 | $z \le 0.015$ ($\lesssim 65$ Mpc) | 233 | 23 (27 pairs) | 15 early-window pairs | **0** | Pipeline check `SN 2023bee` recovered; `SN 2023hym` (Type Iax) borderline at 4.6$\sigma$ ($M_V = -13.18$ / $-12.83$); `SN 2026ayz` has a 7.28 d hard FFI timestamp gap. |
| **ZTF** (IRSA IBE) | 2020–2026 | $d \le 80$ Mpc | 342 | 157 (126 sub-12h) | 19 verified-$z$ | **2** | **`SN 2021qvv`** (Ia-91bg, 6.83$\sigma$, $M_V = -11.89$, age 0.05 d, 2.02 d pre-ATLAS); **`SN 2026afco`** (normal Ia, 3.34$\sigma$, $M_V = -12.81$, age 1.81 d, 2.28 d pre-GOTO); `SN 2022hrs` pipeline check (0.14–0.25 d); dusty `SN 2021jag`. |
| **DECam** (NOIRLab) | 2020–2026 | $d \le 300$ Mpc | 5,259 | 199 (133 sub-12h) | 11 verified-$z$ | **0** (+2 hints) | **`SN 2025mbz`** (age 0.86 d, 9.20$\sigma$, $M_V = -13.90$, 3.86 d pre-GOTO + 2.94$\sigma$ `g+i` hint 24 h earlier at $M_V = -12.30$); **`SN 2022dmf`** (5.95 d pre-ATLAS, $M_V = -15.84$, limit $M_V > -10.79$); **`SN 2021aabw`** (3.2 d pre-ATLAS + 2.53$\sigma$ hint). |
| **Subaru HSC** (SMOKA) | 2020–2026 | $d \le 600$ Mpc | 9,264 | 38 (28 sub-12h) | Metadata complete | *Account needed* | **`SN 2023agm`** (rank #2 overall, 282.7 Mpc): 81 `HSC-r2` frames across Jan 14–17, 2023 (stacked $M \approx -11.71$) overlapping expected first light; raw FITS require a registered SMOKA account. |

### Key New Unreported Detections & Empirical Bootstrap Vetting

| Supernova | Archive | Type | Dist (Mpc) | Epoch (MJD) & Band | Age (d) | $M_V$ | Empirical SNR | $p_{\rm sf}$ | $p_{\rm pre}$ | Novelty |
| --- | --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- |
| **SN 2021qvv** | ZTF | Ia-91bg | 15.3 | 59386.23 `zi` | 0.05 | -11.89 | 6.83$\sigma$ | 0.0142 | 0.0036 | Unreported (2.02 d pre-ATLAS) |
| **SN 2021qvv** | ZTF | Ia-91bg | 15.3 | 59387.28 `zg` | 1.10 | -12.88 | 4.72$\sigma$ (6.53$\sigma$ 2h stack) | <0.0071 | 0.0039 | Unreported (1.0 d pre-ATLAS) |
| **SN 2026afco** | ZTF | Ia | 60.2 | 61321.43 `zi` | 1.81 | -12.81 | 3.34$\sigma$ | 0.0142 | 0.00089 | Unreported (2.28 d pre-GOTO; peak $g-r=+0.06$) |
| **SN 2025mbz** | DECam | Ia | 154.1 | 60817.21 `g+i` | -0.14 | -12.30 | 2.94$\sigma$ (hint) | 0.0169 | 0.0026 | Unreported sub-threshold hint (4.86 d pre-GOTO) |
| **SN 2025mbz** | DECam | Ia | 154.1 | 60818.21 `g` / `i` | 0.86 | -13.90 / -13.10 | 9.20$\sigma$ / 5.21$\sigma$ | <0.0085 | <0.0085 | Unreported (3.86 d pre-GOTO) |
| **SN 2022dmf** | DECam | Ia | 131.4 | 59631.35 `g` / `i` | 1.06 | -15.84 / -14.51 | 18.9$\sigma$ / 19.7$\sigma$ | — | — | Unreported (5.95 d pre-ATLAS; 24 h earlier $M_V > -10.79$) |
| **SN 2021aabw** | DECam | Ia | 140.4 | 59481.35 `i` | 3.30 | -12.45 | 2.53$\sigma$ (hint) | <0.0085 | 0.0254 | Unreported hint (5.2 d pre-ATLAS; strong det 2 d later) |
| **SN 2021jag** | ZTF | Ia | 36.1 | 59313.22 `zr` | — | -12.34 (obs) | 5.67$\sigma$ | — | — | Unreported (2.02 d pre-ALeRCE; dusty $A_{V,\rm host} \sim 3$ mag) |

## Repository Structure

```text
early-snia-search/
├── Early_SNIa_Sub12h_Search_2026.pdf   # Complete combined report with diagnostic figures
├── README.md                           # This file
├── tess/                               # Space-based TESS FFI search (2018–2026, Sectors 1–111)
│   ├── REPORT.md
│   ├── README.md
│   ├── requirements.txt
│   ├── src/                            # Catalog, TESS cross-match, difference photometry, gap & 2023hym scripts
│   ├── results/                        # Summary CSVs, SN 2023hym tight analysis JSON, missing-z resolution
│   └── plots/                          # Light curves, stamps, SN 2023hym publication & SN 2026ayz gap figures
└── ground/                             # Ground-based ZTF, DECam, Subaru HSC search (2020–2026)
    ├── REPORT.md
    ├── README.md
    ├── requirements.txt
    ├── scripts/                        # Catalog builder, 3-archive cross-match, PSF diff photometry, bootstrap vetting
    └── results/
        ├── master_photometry_summary.csv
        ├── candidate_bootstrap_vetting.csv
        ├── priority_targets.csv
        ├── hsc_matches.csv
        ├── SN2021bzs_psf_match.csv
        └── plots/                      # 9 publication-ready diagnostic figures
```

## Reproducing the Analyses

### 1. TESS Full-Frame Image Pipeline (`tess/`)

```bash
cd tess
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python src/build_catalog.py
python src/crossmatch_tess.py
python src/download_cutouts.py
python src/run_photometry.py
python src/analyze_2023hym.py
python src/recover_2026ayz_gap.py
python src/resolve_missing_redshifts.py
```

### 2. Ground-Based Pipeline (`ground/`)

```bash
cd ground
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python scripts/build_catalog.py
python scripts/crossmatch_ztf.py
python scripts/download_decam_metadata.py
python scripts/crossmatch_decam.py
python scripts/crossmatch_hsc.py
python scripts/rank_targets.py
python scripts/run_ztf_photometry.py
python scripts/run_decam_photometry.py
python scripts/vet_candidates_bootstrap.py
python scripts/vet_ztf_phase3_and_compile_master.py
python scripts/generate_publication_plots.py
```

## Data Sources & Archive Caveats

- **Supernova catalogs:** Transient Name Server (TNS) public objects table (snapshot 2026-12-26 UTC), Rochester Astronomy yearly lists (2018–2026), ZTF Bright Transient Survey (BTS), and NED. TNS spectroscopic $z_{\rm SN}$ takes strict priority over Rochester host $z_{\rm host}$ (883 discrepancies flagged).
- **TESS:** MAST TESScut 41×41 pixel FFI cutouts (Sectors 1–111).
- **ZTF:** IRSA Image Backbone Engine (IBE) public science cutouts.
- **DECam:** NOIRLab Astro Data Archive public `instcal` exposures.
- **Subaru HSC:** SMOKA `HSCsearch` metadata (public/anonymous). Raw HSC FITS downloads require a registered SMOKA account; requesting the January 2023 `NGC4258`/`NGC4220` frames for **SN 2023agm** is the highest-priority follow-up.
- **Host-core subtraction:** Targets sitting directly on bright host nuclei (such as `SN 2021bzs`) require deep external templates and full-frame `HOTPANTS`/`ZOGY` PSF-matched subtraction.
