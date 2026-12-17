#!/bin/bash
#$ -cwd
#$ -V
#$ -P crem-bioinfo
#$ -N fetch_tsukui
#$ -l h_rt=06:00:00
#$ -j y
#$ -o logs/
#
# Pull the Tsukui et al. 2020 human data from GEO for the iLM reviewer
# question (compare co-cultured iLM with in vivo IPF lung mesenchyme).
#
#   GSE132771  the study's own human scRNA-seq: 6 donors (3 IPF, 3 normal),
#              9 mesenchymal subtypes. TsukuiHuman.h5ad holds corrected values,
#              not counts, so depth cannot be equalised from it.
#   GSE147066  mesenchymal subset of a 61-lung cohort (29 normal, 32 IPF).
#              Many more donors -- a real leave-one-donor-out null -- IF it
#              carries raw counts and subtype labels. Unknown until we look.
#
# Look before you pull (trap 18):
#   MODE=list bash scripts/fetch_tsukui_geo.sh    # file names + sizes, seconds
#   MODE=get  qsub scripts/fetch_tsukui_geo.sh    # download, as a job
#   MODE=get  GSE=GSE147066 qsub ...              # one series only
#
# Everything lands under data/reference_data/tsukui/, never $HOME.
set -euo pipefail
cd "${SGE_O_WORKDIR:-$(pwd)}"
OUT=data/reference_data/tsukui
mkdir -p "$OUT" logs
MODE=${MODE:-list}
SERIES=${GSE:-"GSE132771 GSE147066"}

base () {  # GSE132771 -> .../GSE132nnn/GSE132771/suppl
  local g=$1; echo "https://ftp.ncbi.nlm.nih.gov/geo/series/${g:0:6}nnn/$g/suppl"
}

for g in $SERIES; do
  echo "================================================ $g"
  u=$(base "$g")
  if [ "$MODE" = list ]; then
    if curl -fsSL "$u/filelist.txt" -o "$OUT/${g}_filelist.txt"; then
      column -t -s $'\t' "$OUT/${g}_filelist.txt" | head -60
    else
      echo "no filelist.txt -- raw directory listing instead:"
      curl -fsSL "$u/" | grep -oE 'href="[^"]+"' | sed 's/href=//; s/"//g' | grep -v '^\.\.\?/' || true
    fi
  else
    mkdir -p "$OUT/$g"
    # NOT wget -r: NCBI's robots.txt is "Disallow: /", and recursive wget
    # obeys it -- the first version fetched the index and robots.txt and
    # stopped, reporting success. Read the names off the listing and fetch
    # each file explicitly instead. Names with a slash or colon are the
    # parent link and page chrome, not data.
    files=$(curl -fsSL "$u/" | grep -oE 'href="[^"/?:]+"' | sed 's/href=//; s/"//g' | sort -u)
    if [ -z "$files" ]; then
      echo "ERROR: no files listed at $u/"; exit 1
    fi
    echo "files listed: $files"
    for f in $files; do
      wget -c -nv -P "$OUT/$g" "$u/$f"
    done
    echo "--- landed:"; ls -la "$OUT/$g"
    n=$(find "$OUT/$g" -maxdepth 1 -type f ! -name robots.txt ! -name 'index.html*' | wc -l)
    [ "$n" -gt 0 ] || { echo "ERROR: nothing but index/robots landed in $OUT/$g"; exit 1; }
    for t in "$OUT/$g"/*_RAW.tar; do
      [ -f "$t" ] || continue
      echo "--- unpacking $t"; tar -xf "$t" -C "$OUT/$g"
    done
  fi
done
echo; echo "done $(date)"
