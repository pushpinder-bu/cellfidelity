#!/bin/bash
# Fetch GSE193716 -- fresh primary AEC2, their cultured progeny, and iAEC2, in
# one batch. See data/README.md for why this series matters and what it cannot
# support.
#
#   # 1. write data/GSE193716/arms.tsv first (see scripts/prepare_gse193716.py)
#   # 2. then:
#   bash scripts/fetch_gse193716.sh [destination]
#
# Default destination data/GSE193716/. Nothing under data/ is committed.
#
# Why not `wget -r` on the series suppl/ directory: it has to parse NCBI's
# directory index, the accept-list then filters that index out, and the whole
# thing exits having downloaded nothing while reporting success. Per-sample
# files have deterministic URLs and arms.tsv already names them, so ask for
# exactly those.

set -euo pipefail

DEST=${1:-data/GSE193716}
BASE=https://ftp.ncbi.nlm.nih.gov/geo
ARMS=${ARMS:-$DEST/arms.tsv}

mkdir -p "$DEST"

# Is it really an HDF5 file? NCBI can answer 200 with an HTML error page, and a
# 4 KB "file not found" page named *.h5 will sail through every later check and
# fail deep inside scanpy. The UCE downloader taught this lesson once already
# (DESIGN.md); check the magic bytes.
is_hdf5() {
  [ -s "$1" ] && [ "$(head -c 4 "$1" | od -An -tx1 | tr -d ' \n')" = "89484446" ]
}

fetch_one() {
  local fname="$1" out="$DEST/$1"
  if is_hdf5 "$out"; then
    echo "  have   $fname ($(du -h "$out" | cut -f1))"
    return 0
  fi
  local gsm="${fname%%_*}"                       # GSM5819129
  local grp="${gsm:0:$((${#gsm} - 3))}nnn"       # GSM5819nnn
  local url="$BASE/samples/$grp/$gsm/suppl/$fname"
  echo "  fetch  $fname"
  if ! wget -q --show-progress -O "$out.part" "$url"; then
    rm -f "$out.part"; echo "         FAILED: $url" >&2; return 1
  fi
  mv "$out.part" "$out"
  if ! is_hdf5 "$out"; then
    echo "         NOT HDF5 -- the server answered with something else:" >&2
    head -c 200 "$out" >&2; echo >&2
    rm -f "$out"; return 1
  fi
}

if [ -f "$ARMS" ]; then
  echo "reading file names from $ARMS"
  # Skip a header row and comments; take the first tab-separated field.
  mapfile -t FILES < <(awk -F'\t' 'NR==1 && tolower($2)=="arm" {next}
                                   /^[[:space:]]*(#|$)/ {next}
                                   {print $1}' "$ARMS")
  if [ "${#FILES[@]}" -eq 0 ]; then
    echo "no file names in $ARMS" >&2; exit 1
  fi
  echo "${#FILES[@]} file(s) to fetch into $DEST"
  rc=0
  for f in "${FILES[@]}"; do fetch_one "$f" || rc=1; done
  [ "$rc" -eq 0 ] || { echo; echo "Some files did not arrive. If the per-sample"
                       echo "URLs have moved, fall back to the series archive:"
                       echo "  ARMS= bash scripts/fetch_gse193716.sh $DEST"; exit 1; }
else
  # No arms.tsv yet: pull the whole series archive, which also reveals the file
  # names needed to write it.
  echo "no $ARMS -- fetching the series archive instead"
  TAR="$DEST/GSE193716_RAW.tar"
  [ -s "$TAR" ] || wget -q --show-progress -O "$TAR" \
      "$BASE/series/GSE193nnn/GSE193716/suppl/GSE193716_RAW.tar"
  tar -xvf "$TAR" -C "$DEST"
fi

echo
echo "in $DEST:"
ls -la "$DEST"/*.h5 2>/dev/null || { echo "  no .h5 files" >&2; exit 1; }

if [ ! -f "$ARMS" ]; then
  cat <<'EOF'

Next: write arms.tsv. One line per file, tab separated:

    file<TAB>arm<TAB>sample<TAB>donor

arm is one of: primary_fresh | primary_cultured | iAEC2
donor is PL1 / PL2 for the primary arms and the line name for iAEC2 -- it is
what makes the cost of culture a within-donor paired contrast. See the module
docstring in scripts/prepare_gse193716.py.

The paper's design (verify against the GSM titles, do not assume):
  2x primary pre-culture   HTII-280+ FACS, donors PL1 and PL2
  2x primary cultured P0   same two donors, 21d MRC5 + CK+DCI, EPCAM+
  3x iAEC2                 SPC2-ST-B2 d7: 3D feeder-free / 3D insert / +MRC5
EOF
else
  echo
  echo "Next:"
  echo "  python scripts/prepare_gse193716.py --dir $DEST --arms $ARMS \\"
  echo "      --outdir data/gse193716_export"
  echo
  echo "Read the arm-mapping check it prints BEFORE submitting anything."
fi
