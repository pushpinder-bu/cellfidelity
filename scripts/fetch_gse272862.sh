#!/bin/bash
# Fetch GSE272862 and report what is in it. Nothing more, on purpose.
#
#   bash scripts/fetch_gse272862.sh [destination]      # default data/GSE272862
#
# What this series is for. The claim "a fidelity score is not comparable across
# datasets unless they were scored together" rests on ONE pair of datasets
# (GSE193716 and GSE160801: 5.2% vs 67-78% apart, 47.2% vs 70.5-79.8% together).
# One pair is an anecdote. A third dataset gives three pairs, and says whether
# the effect is general or a property of that pair.
#
# What is NOT known when this script was written. data/README.md lists the
# series as "SFTPC C121Y + corrected pair, SPC8 line". Nobody has opened it:
# GEO's pages could not be read from the session that wrote this. So this
# script does not guess file names, formats, or which sample is which. It
# downloads, identifies each file by its first bytes, prints the sample table,
# and stops. `prepare` and `export` get written after reading that output.
#
# Stop and reconsider if the listing shows any of:
#   - bulk RNA-seq, not single-cell           (cannot be scored per cell at all)
#   - only a processed Seurat/h5ad object with normalised values and no counts
#                                             (depth-matching needs raw counts)
#   - one sample, or no gene-corrected arm    (still usable for the three-way
#                                              comparison, not as an isogenic pair)

set -euo pipefail

GSE=GSE272862
DEST=${1:-data/$GSE}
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
# A SuperSeries names its matrix GSE272862-GPLnnnnn_series_matrix.txt.gz, one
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

Send this output back before going further. What happens next depends on it:

  per-sample 10x .h5      copy scripts/prepare_gse193716.py's arms.tsv pattern
  Seurat RDS              python scripts/extract_seurat_metadata.py FILE cells.csv.gz
                          to read the metadata without R, then scripts/seurat_export.R
  mtx + barcodes + genes  a short reader, same export layout

Then the comparison this is for, once data/gse272862_export exists:

  alone      qsub -v H5AD=...,ENG=data/gse272862_export,TAG=gse272862_alone,... \\
                  scripts/run_composition.qsub
  together   python scripts/merge_exports.py \\
                  --exports data/gse193716_export data/sftpc_export data/gse272862_export \\
                  --names GSE193716 GSE160801 GSE272862 \\
                  --labels arm genotype+timepoint <its column> \\
                  --outdir data/merged_iat2_3
             then run_composition.qsub on data/merged_iat2_3

Adding a dataset shrinks the shared gene set, so the two existing datasets will
not reproduce their merged_fix_a numbers inside the three-way run. That is the
effect being measured, not a fault. Report all three scales side by side.
MSG
