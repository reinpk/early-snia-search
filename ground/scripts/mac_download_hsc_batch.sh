#!/bin/bash
# Download all 16 staged SMOKA HSC batch requests on Peter's Mac.
# Usage: SMOKA_FTP_USER=... SMOKA_FTP_PASS=... bash mac_download_hsc_batch.sh
set -u

if [ -z "${SMOKA_FTP_USER:-}" ] || [ -z "${SMOKA_FTP_PASS:-}" ]; then
  echo "Set SMOKA_FTP_USER and SMOKA_FTP_PASS environment variables first." >&2
  exit 1
fi

HOST="aone.dc.nao.ac.jp"
OUT="${HOME}/smoka_hsc_batch"
mkdir -p "$OUT"

TARGETS=(
  "2020adeu:P04reinpk1228122430NN"
  "2021apd:P04reinpk1228122443NN"
  "2022joj:P04reinpk1228122447NN"
  "2022mdz:P04reinpk1228122451NN"
  "2022oie:P04reinpk1228122455NN"
  "2023ema:P04reinpk1228122459NN"
  "2024pjj:P04reinpk1228122503NN"
  "2021sve:P04reinpk1228122507NN"
  "2022jdt:P04reinpk1228122511NN"
  "2022lov:P04reinpk1228122515NN"
  "2023eqp:P04reinpk1228122520NN"
  "2025jyw:P04reinpk1228122523NN"
  "2021dlb:P04reinpk1228122527NN"
  "2022lxq:P04reinpk1228122531NN"
  "2022mbh:P04reinpk1228122536NN"
  "2023jdk:P04reinpk1228122540NN"
)

VOLS=(SDA11 SDA10 SDA12 SDA13 SDA14 SDA09 SDA08)

for entry in "${TARGETS[@]}"; do
  SN_ID="${entry%%:*}"
  REQ_ID="${entry##*:}"
  TDIR="$OUT/$SN_ID"
  mkdir -p "$TDIR"
  FOUND_BASE=""
  for vol in "${VOLS[@]}"; do
    BASE="ftp://${SMOKA_FTP_USER}:${SMOKA_FTP_PASS}@${HOST}/${vol}/${REQ_ID}/"
    if curl -s --connect-timeout 25 --list-only "$BASE" > /tmp/smoka_list_"$SN_ID".txt && [ -s /tmp/smoka_list_"$SN_ID".txt ]; then
      FOUND_BASE="$BASE"
      echo "[$SN_ID] Found at /${vol}/${REQ_ID}/ ($(wc -l < /tmp/smoka_list_"$SN_ID".txt | tr -d " ") entries)"
      break
    fi
  done
  if [ -z "$FOUND_BASE" ]; then
    echo "[$SN_ID] NOT READY YET: $REQ_ID"
    continue
  fi
  (
    cd "$TDIR"
    while read -r f; do
      [ -z "$f" ] && continue
      [ -f "$f" ] && [ -s "$f" ] && continue
      curl -s --retry 3 --connect-timeout 40 -o "$f" "${FOUND_BASE}${f}"
    done < /tmp/smoka_list_"$SN_ID".txt
    echo "[$SN_ID] Done: $(ls -1 *.fits 2>/dev/null | wc -l | tr -d " ") FITS, size $(du -sh . | cut -f1)"
  )
done

cd "$HOME"
tar -cf smoka_hsc_batch.tar smoka_hsc_batch
echo "TARBALL: $HOME/smoka_hsc_batch.tar ($(du -h smoka_hsc_batch.tar | cut -f1))"
