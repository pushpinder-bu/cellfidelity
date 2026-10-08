#!/usr/bin/env bash
# Fetch UCE's model files, verifying each one.
#
#   bash scripts/fetch_uce_model_files.sh /restricted/.../tools/UCE/model_files
#
# Why this exists
# ---------------
# UCE's own downloader requests https://figshare.com/ndownloader/files/<id>,
# never checks the HTTP status, and writes whatever comes back to disk. On the
# BU SCC and on a laptop that produced 0-byte files for every one of them. The
# files are public and fine; the URL form is wrong. figshare's download host is
# ndownloader.figshare.com, and that is what this uses.
#
# The silent part is worse than the failure: figshare_download SKIPS any file
# that already exists, so once a 0-byte file is on disk every later run reuses
# it and fails somewhere else entirely. Hence the size check below -- it refuses
# rather than leaving a plausible-looking wreck.
#
# Sizes are from the figshare API for article 24320806 (status: public).
# NOTE species_offsets.pkl really is 139 bytes. Do not "clean up small files"
# in this directory with a blanket find -size -1k -delete.

set -euo pipefail
DEST="${1:-model_files}"
mkdir -p "$DEST"

# id  expected_bytes  filename
FILES="
42706558 4097781    species_chrom.csv
42706555 139        species_offsets.pkl
42706585 2979205876 all_tokens.torch
42706576 3403514339 4layer_model.torch
42715213 2735410523 protein_embeddings.tar.gz
"
# The 33-layer model is 5.7 GB and only needed with --nlayers 33:
#   43423236 5686283829 33l_8ep_1024t_1280.torch

fail=0
while read -r id want name; do
  [ -z "${id:-}" ] && continue
  out="$DEST/$name"
  if [ -f "$out" ]; then
    have=$(stat -c%s "$out" 2>/dev/null || stat -f%z "$out")
    if [ "$have" = "$want" ]; then
      echo "ok (cached)  $name  ($have bytes)"
      continue
    fi
    echo "re-fetching  $name: have $have bytes, want $want"
    rm -f "$out"
  fi
  echo "downloading  $name  ($want bytes)"
  # -f: fail loudly on an HTTP error instead of saving the error page, which is
  # the exact behaviour UCE's downloader is missing. -L: follow redirects.
  curl -fL --retry 3 --retry-delay 5 -o "$out" \
       "https://ndownloader.figshare.com/files/$id"
  have=$(stat -c%s "$out" 2>/dev/null || stat -f%z "$out")
  if [ "$have" != "$want" ]; then
    echo "  FAILED: got $have bytes, expected $want" >&2
    rm -f "$out"
    fail=1
  else
    echo "  ok  ($have bytes)"
  fi
done <<< "$FILES"

[ "$fail" -eq 0 ] || { echo "one or more downloads failed; nothing partial left behind" >&2; exit 1; }

if [ -f "$DEST/protein_embeddings.tar.gz" ] && [ ! -d "$DEST/protein_embeddings" ]; then
  echo "extracting protein_embeddings.tar.gz"
  tar -xzf "$DEST/protein_embeddings.tar.gz" -C "$DEST"
fi

echo
echo "done. Contents of $DEST:"
ls -lh "$DEST"
