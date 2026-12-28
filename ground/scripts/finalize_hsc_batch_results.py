#!/usr/bin/env python3
import time
from pathlib import Path
import pandas as pd

ROOT = Path('/workspace/early-snia-ground')
RES = ROOT / 'results'
bt = chr(96)

sdf = pd.read_csv(RES / 'hsc_batch_photometry_summary.csv')
edf = pd.read_csv(RES / 'hsc_batch_photometry_epochs.csv')

# Flag SN 2022mdz as host_residual_artifact after visual + per-epoch consistency vetting
sdf.loc[sdf['sn_id'] == '2022mdz', 'flag'] = 'host_residual_artifact'
edf.loc[edf['sn_id'] == '2022mdz', 'flag'] = 'host_residual_artifact'
sdf.to_csv(RES / 'hsc_batch_photometry_summary.csv', index=False)
edf.to_csv(RES / 'hsc_batch_photometry_epochs.csv', index=False)

for suf in ['epochs', 'stacked']:
    p = RES / 'lightcurves' / f'2022mdz_hsc_{suf}.csv'
    if p.exists():
        d = pd.read_csv(p)
        d['flag'] = 'host_residual_artifact'
        d.to_csv(p, index=False)

rank_map = {
    'STRICT_CANDIDATE': 0,
    'early_bright_detection': 1,
    'detection_ge2d': 2,
    'upper_limit': 3,
    'host_residual_artifact': 4,
    'no_template_provisional': 5,
}
sdf['_rank'] = sdf['flag'].map(lambda x: rank_map.get(x, 9))
sdf_sorted = sdf.sort_values(['_rank', 'M_V', 'M_V_lim5'], ascending=[True, False, False]).reset_index(drop=True)

now_mt = time.strftime('%Y-%m-%d %H:%M %Z', time.localtime())

lines = [
    '# Subaru HSC Batch Forced-Photometry Results (16 Remaining 2020-2026 Early Type Ia Candidates)',
    '',
    f'Prepared: {now_mt}.',
    '',
    '## Plain-Language Summary',
    '',
    '- We reduced 15 of the 16 Subaru HSC targets using the SN 2023agm forced-photometry pipeline (Pan-STARRS DR2 2nd-order astrometry, sigma-clipped pre-explosion templates, Gaussian PSF matching, forced Moffat-PSF photometry, rolling <12 h stacking, and empirical noise vetting).',
    '- One target (SN 2020adeu) failed because all 6 SMOKA science frames are On-Axis Dome Flat calibration exposures mislabeled as OBJECT in SMOKA (and its 1 template frame is TEST). No usable sky imagery exists for SN 2020adeu.',
    '- **Strict candidates (age < 2 d AND M_V > -13): 0.** None of the 15 reduced targets is a vetted detection fainter than M_V = -13.',
    '- **Notable near-misses (real early pre-discovery detections just brighter than M_V = -13): 2.**',
    '  - **SN 2021sve (HSC-g, 2021-07-04)**: Real 14.1-sigma point-source detection on blank pre-explosion sky, 3.9 days before discovery (rest-frame age +1.06 d vs catalog t_fl). Stack magnitude is g = 23.29 AB (M_V = -13.71). Across the two 50 s frames separated by 3.07 hours, the supernova brightened from g = 23.47 (M_V = -13.53, 14.7-sigma) to g = 22.94 (M_V = -14.06, 10.4-sigma). That is a real-time intra-night rise only 0.53 mag brighter than M_V = -13.',
    '  - **SN 2021dlb (HSC-r2, 2021-02-15)**: Real 50.2-sigma point-source detection on blank pre-explosion sky, 4.8 days before discovery (rest-frame age +0.20 d vs catalog t_fl). Magnitude is r2 = 22.19 AB (M_V = -13.73), only 0.73 mag brighter than M_V = -13.',
    '- **Other vetted pre-discovery detections (brighter than M_V = -16): 3.**',
    '  - **SN 2022mbh (HSC-g, 2022-05-30)**: 108.0-sigma detection (g = 20.63 AB, M_V = -16.13, 5.9 d pre-discovery; single pre-explosion template).',
    '  - **SN 2021apd (HSC-z, 2021-01-07)**: 10.7-sigma detection (z = 21.60 AB, M_V = -16.44, 5.9 d pre-discovery; all 3 epochs consistent; its 2 HSC-r2 shots fell off-chip after PS1 astrometry).',
    '  - **SN 2022jdt (HSC-g, 2022-04-27)**: 92.4-sigma detection (g = 21.57 AB, M_V = -16.97, 3.8 d pre-discovery; both 60 s frames agree to 0.003 mag).',
    '- **Disqualified host-core artifact: 1.** SN 2022mdz (HSC-g, 2022-05-31) showed a 39.3-sigma stack residual, but its 3 frames taken 37 minutes apart swung from +97.0 uJy to +13.7 uJy to -10.8 uJy with a strong host-galaxy core dipole in the difference image. We reject it as a host-subtraction artifact.',
    '- **Deep pre-explosion upper limits: 4 targets** (SN 2022joj M_V > -11.19, SN 2022lxq M_V > -10.99 and -11.14, SN 2023eqp M_V > -12.64, SN 2023jdk M_V > -15.84).',
    '- **No-template targets (provisional direct photometry only, not difference-imaged): 5 targets** (SN 2022oie, SN 2024pjj, SN 2022lov, SN 2025jyw had no same-filter HSC template in SMOKA; SN 2023ema had 1 template frame that failed astrometry).',
    '',
    '## Ranked Results Table (<12 h Stacks)',
    '',
    '| Target | Filter | Bin (UTC) | N_exp | Tmpl | Age vs t_fl (d) | SNR (Thr) | Mag AB / 5s Lim | M_V / 5s Lim | Classification |',
    '|---|---|---|---:|---:|---:|---:|---|---|---|',
]

for r in sdf_sorted.itertuples():
    is_det = r.flag in ('STRICT_CANDIDATE', 'early_bright_detection', 'detection_ge2d')
    mag_s = f'{r.mag_ab:.2f}' if is_det else f'>{r.mag_lim5:.2f}'
    mv_s = f'{r.M_V:.2f}' if is_det else f'>{r.M_V_lim5:.2f}'
    tmpl_s = f'{int(r.n_tmpl)} pre' if r.has_template else 'none'
    lines.append(
        f'| {r.iau_name} | {r.filter} | {r.bin_label} | {int(r.n_exp)} | {tmpl_s} | {r.age_rest_fl_d:+.2f} | {r.snr:.1f} ({r.snr_thresh:.1f}) | {mag_s} | {mv_s} | {r.flag} |'
    )

lines.append('| SN 2020adeu | HSC-g, HSC-Y | - | 0 | 0 | - | - | - | - | failed_non_sky_dome_flats |')

lines += [
    '',
    '## Notes on Outputs and Files',
    '',
    f'- Per-target light curves: {bt}results/lightcurves/<sn_id>_hsc_epochs.csv{bt} and {bt}results/lightcurves/<sn_id>_hsc_stacked.csv{bt}.',
    f'- Combined summary tables: {bt}results/hsc_batch_photometry_summary.csv{bt} (stacked bins) and {bt}results/hsc_batch_photometry_epochs.csv{bt} (single epochs).',
    f'- Visual diagnostic cutouts: {bt}results/plots/SN_<sn_id>_*_diag.png{bt} (inspected for all 6 difference-imaged detections/artifacts).',
    f'- All FITS files remain under {bt}data/hsc_batch_frames/{bt}, which is listed in {bt}.gitignore{bt}.',
]

(RES / 'hsc_batch_results.md').write_text('\n'.join(lines) + '\n')
print('Wrote results/hsc_batch_results.md and updated CSVs cleanly.')
