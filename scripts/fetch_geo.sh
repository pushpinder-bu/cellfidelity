#!/bin/bash
# Fetch any GEO series and report what is in it. Nothing more, on purpose.
#
#   bash scripts/fetch_geo.sh GSE221342 [destination]      # default data/GSE221342
#
# Generalised from fetch_gse272862.sh (8 Dec 2026), which worked. It downloads
# the series matrix and the supplementary files, prints the sample table,
# identifies every file by its first bytes, and stops. Whatever prepares the
# data for scoring is written after reading that listing, not before -- the
# file layout of a GEO deposit cannot be known in advance from here, because
# GEO's own pages are not reachable from the Cowork session.

set -euo pipefail

GSE=${1:?usage: fetch_geo.sh GSEnnnnnn [destination]}
DEST=${2:-data/$GSE}
BASE=https://ftp.ncbi.nlm.nih.gov/geo/series/${GSE:0:$((${#GSE} - 3))}nnn/$GSE
mkdir -p "$DEST"

get() {  # get URL OUT -- refuse an HTML page served with status 200
  local url="$1" out="$2"
  [ -s "$out" ] && { echo "  have   $(basename "$out")"; return 0; }
  echo "  fetch  $(basename "$out")"
  wget -q --show-progress -O "$out.part" "$url" || { rm -f "$out.part"; return 1; }
  if head -c 200 "$out.part" | grep -qi '<html\|<!doctype'; then
    echo "         the server answered with a web page, not the file" >&2
    rm -f "$out.part"; return 1
  fi
  mv "$out.part" "$out"
}

kind() {  # identify a file by magic bytes, not by its name
  local m; m=$(head -c 8 "$1" | od -An -tx1 | tr -d ' \n')
  case "$m" in
    89484446*)                       echo "HDF5 (10x .h5, .h5ad or .loom)";;
    1f8b*)                           case "$(gzip -dc "$1" 2>/dev/null | head -c 5 | od -An -tx1 | tr -d ' \n')" in
                                       580a000000) echo "gzip > R serialization (RDS)";;
                                       2525*)      echo "gzip > MatrixMarket (.mtx)";;
                                       *)          echo "gzip > text/other";;
                                     esac;;
    580a000000*)                     echo "R serialization, uncompressed (RDS)";;
    425a68*)                         echo "bzip2";;
    fd377a585a00*)                   echo "xz (often an RDS)";;
    *)                               echo "unrecognised ($m)";;
  esac
}

echo "== 1. sample table (series matrix)"
# A SuperSeries names its matrix GSEnnnnnn-GPLnnnnn_series_matrix.txt.gz, one
# per platform, so the name has to be read from the directory listing.
IDX=$(wget -q -O - "$BASE/matrix/" || true)
MATS=$(printf '%s' "$IDX" | grep -o "${GSE}[^\"<>]*series_matrix\.txt\.gz" | sort -u || true)
if [ -z "$MATS" ]; then
  echo "  could not list $BASE/matrix/ -- open the GEO page and read the samples by hand"
else
  for m in $MATS; do
    get "$BASE/matrix/$m" "$DEST/$m" || continue
    echo "  --- $m"
    gzip -dc "$DEST/$m" | awk -F'\t' '
      /^!Series_title|^!Series_overall_design|^!Series_type|^!Series_relation/ {print "  " $0}
      /^!Sample_title|^!Sample_geo_accession|^!Sample_characteristics_ch1|^!Sample_library_strategy|^!Sample_supplementary_file/ {print "  " $0}' \
      | cut -c1-600
  done
fi

echo
echo "== 2. supplementary files"
if get "$BASE/suppl/filelist.txt" "$DEST/filelist.txt"; then
  sed 's/^/  /' "$DEST/filelist.txt"
else
  echo "  no filelist.txt (the series may hold only processed files, or be a SuperSeries"
  echo "  whose files live under its SubSeries -- see !Series_relation above)"
fi

SUPPL=$(wget -q -O - "$BASE/suppl/" | grep -o "${GSE}_[^\"<>]*" | sort -u || true)
for f in $SUPPL; do
  get "$BASE/suppl/$f" "$DEST/$f" || echo "         FAILED: $f" >&2
done
if [ -s "$DEST/${GSE}_RAW.tar" ]; then
  mkdir -p "$DEST/raw"
  tar -xf "$DEST/${GSE}_RAW.tar" -C "$DEST/raw"
fi

echo
echo "== 3. what each file actually is"
find "$DEST" -type f ! -name '*.part' ! -name '*_RAW.tar' ! -name 'filelist.txt' | sort | while read -r f; do
  printf '  %-9s %-34s %s\n' "$(du -h "$f" | cut -f1)" "$(kind "$f")" "${f#"$DEST"/}"
done

cat <<MSG

Send this output back. What happens next depends on the file types listed
above; nothing has been written to read them yet.
MSG
