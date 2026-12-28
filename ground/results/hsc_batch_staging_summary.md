# Subaru HSC Batch Staging Summary (16 Remaining 2020-2026 Early Type Ia Candidates)

Prepared: 2026-12-27 20:29 MST.

## Summary

- We processed all 16 remaining HSC early-coverage Type Ia candidates from `results/hsc_matches.csv` (excluding SN 2023agm).
- We verified 45 on-CCD science frames and 46 on-CCD pre-explosion template frames (91 single-CCD FITS frames total).
- All 16 targets are now staged on SMOKA under the approved `reinpk` account. Estimated total size is 1656.4 MB (1.66 GB, at 18.20 MB per uncompressed HSC CCD frame).
- The box download viability test failed. The box egress proxy still blocks the SMOKA plain-FTP data channel on `aone.dc.nao.ac.jp`.
- All 16 staged requests are ready for download routing through Peter's Mac. Then we can run the SN 2023agm forced-photometry pipeline on the box.

## Box Download Viability Test

We tested download directly from the box against the live SN 2023agm staged directory (`P04reinpk1228100419NN`):
- `curl --ftp-pasv`: control channel connected on port 21, EPSV connected on port 50023, RETR timed out with 0 bytes received.
- `curl --disable-epsv --ftp-pasv`: PASV timed out with 0 bytes received.
- `wget --passive-ftp`: control channel logged in and read file size (2266 bytes), PASV data connection to 133.40.1.93:50012 timed out.
- `curl --ssl-reqd` (FTPS): failed (curl 64, Requested SSL level failed; server does not support TLS).
- `lftp`: not installed on the box.
- HTTP/HTTPS endpoints: `https://aone.dc.nao.ac.jp/SDA11/...` returns 401 Unauthorized (does not accept smokaftp or SMOKAID Basic Auth). `https://smoka.nao.ac.jp/{ftp,pub,download,data}/...` return 404. The SMOKA DataRequest form offers only FTP media.

## Template Availability Notes

- 11 targets have full pre-explosion same-filter HSC templates.
- 1 target (SN 2020adeu) has a pre-explosion template in HSC-Y (1 frame) but no HSC template in HSC-g.
- 4 targets have no usable same-filter HSC template in SMOKA: SN 2022oie (HSC-z), SN 2024pjj (HSC-z), SN 2022lov (HSC-g), and SN 2025jyw (EB-gri). Their science frames are still staged.
- Two targets had 1 science shot fall in an HSC CCD gap: SN 2021apd (5 of 6 on-CCD) and SN 2024pjj (2 of 3 on-CCD).

## Staged Targets Table

| Tier | Target | Dist (Mpc) | Sci Filters | Sci / Tmpl | Template Status | SMOKA Request ID | Expected FTP Path | Est. Size (MB) | Status |
|---|---|---:|---|---:|---|---|---|---:|---|
| strong | SN 2020adeu | 118.0 | HSC-Y,HSC-g | 6 / 1 | partial_missing_HSC-g | `P04reinpk1228122430NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122430NN/` | 127.4 | staged_awaiting_mac_download |
| strong | SN 2021apd | 460.3 | HSC-r2,HSC-z | 5 / 11 | full_pre_explosion | `P04reinpk1228122443NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122443NN/` | 291.3 | staged_awaiting_mac_download |
| strong | SN 2022joj | 131.4 | HSC-g | 5 / 10 | full_pre_explosion | `P04reinpk1228122447NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122447NN/` | 273.1 | staged_awaiting_mac_download |
| strong | SN 2022mdz | 314.7 | HSC-g | 4 / 3 | full_pre_explosion | `P04reinpk1228122451NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122451NN/` | 127.4 | staged_awaiting_mac_download |
| strong | SN 2022oie | 150.8 | HSC-z | 3 / 0 | no_hsc_template | `P04reinpk1228122455NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122455NN/` | 54.6 | staged_awaiting_mac_download |
| strong | SN 2023ema | 236.0 | HSC-g | 3 / 1 | full_pre_explosion | `P04reinpk1228122459NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122459NN/` | 72.8 | staged_awaiting_mac_download |
| strong | SN 2024pjj | 460.3 | HSC-z | 2 / 0 | no_hsc_template | `P04reinpk1228122503NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122503NN/` | 36.4 | staged_awaiting_mac_download |
| medium | SN 2021sve | 242.2 | HSC-g | 2 / 2 | full_pre_explosion | `P04reinpk1228122507NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122507NN/` | 72.8 | staged_awaiting_mac_download |
| medium | SN 2022jdt | 499.2 | HSC-g | 3 / 2 | full_pre_explosion | `P04reinpk1228122511NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122511NN/` | 91.0 | staged_awaiting_mac_download |
| medium | SN 2022lov | 411.5 | HSC-g | 2 / 0 | no_hsc_template | `P04reinpk1228122515NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122515NN/` | 36.4 | staged_awaiting_mac_download |
| medium | SN 2023eqp | 145.8 | HSC-g | 2 / 3 | full_pre_explosion | `P04reinpk1228122520NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122520NN/` | 91.0 | staged_awaiting_mac_download |
| medium | SN 2025jyw | 199.3 | EB-gri | 2 / 0 | no_hsc_template | `P04reinpk1228122523NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122523NN/` | 36.4 | staged_awaiting_mac_download |
| single | SN 2021dlb | 146.8 | HSC-r2 | 1 / 3 | full_pre_explosion | `P04reinpk1228122527NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122527NN/` | 72.8 | staged_awaiting_mac_download |
| single | SN 2022lxq | 73.8 | HSC-g | 2 / 3 | full_pre_explosion | `P04reinpk1228122531NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122531NN/` | 91.0 | staged_awaiting_mac_download |
| single | SN 2022mbh | 222.3 | HSC-g | 2 / 1 | full_pre_explosion | `P04reinpk1228122536NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122536NN/` | 54.6 | staged_awaiting_mac_download |
| single | SN 2023jdk | 581.9 | HSC-z | 1 / 6 | full_pre_explosion | `P04reinpk1228122540NN` | `ftp://aone.dc.nao.ac.jp/SDA11/P04reinpk1228122540NN/` | 127.4 | staged_awaiting_mac_download |

**Total**: 45 science + 46 template = 91 frames, **1656.4 MB (1.66 GB)**.

Note: SMOKA assigns each staged request to /SDA11/<RequestID>/ (or an adjacent /SDAxx/ volume) and sends a confirmation email to the registered account address once staging completes.
A helper download script for Mac is ready at `scripts/mac_download_hsc_batch.sh`.
