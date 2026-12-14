#!/usr/bin/env bash
# Copy data/processed/ (trên Drive) về ổ local của Colab rồi giải nén.
#   bash scripts/copy_data.sh [SRC=data/processed] [DST=/content/data]
set -euo pipefail
cd "$(dirname "$0")/.."
SRC="${1:-data/processed}"
DST="${2:-/content/data}"

if [ -d "$DST" ] && [ -n "$(ls -A "$DST" 2>/dev/null)" ]; then
  echo "[copy_data] $DST đã có data ($(du -sh "$DST" | cut -f1)), bỏ qua."
  exit 0
fi
if [ ! -d "$SRC" ]; then
  echo "[copy_data] Không thấy $SRC. Chạy scripts/prepare_data.py trước." >&2
  exit 1
fi

mkdir -p "$DST"
START=$(date +%s)
echo "[copy_data] $SRC ($(du -sh "$SRC" | cut -f1)) -> $DST"
cp -r "$SRC"/. "$DST"/

shopt -s nullglob
cd "$DST"
for f in *.tar *.tar.gz *.tgz; do echo "[copy_data] giải nén $f"; tar -xf "$f" && rm "$f"; done
for f in *.zip; do echo "[copy_data] giải nén $f"; unzip -q "$f" && rm "$f"; done

END=$(date +%s)
echo "[copy_data] xong trong $((END - START))s, dung lượng $(du -sh "$DST" | cut -f1)"
