#!/bin/bash
# Fetch GSE193716 -- fresh primary AEC2, their cultured progeny, and iAEC2, in
# one batch. See data/README.md for why this series matters and what it cannot
# support.
#
#   bash scripts/fetch_gse193716.sh [destination]
#
# Default destination data/GSE193716/. Nothing under data/ is committed.

set -euo pipefail

DEST=${1:-data/GSE193716}
BASE=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193716/suppl

mkdir -p "$DEST"
cd "$DEST"

echo "listing $BASE ..."
# -nd: no directory hierarchy. -A: only the per-sample matrices and the series
# matrix; the fastqs are 150 files and tens of gigabytes and are not wanted.
wget -q -r -nd -np -l1 -A '*.h5,*.txt.gz,*.tsv.gz,*_series_matrix.txt.gz' \
     -e robots=off "$BASE/" || true

if ! ls *.h5 >/dev/null 2>&1; then
  echo
  echo "No .h5 files arrived. Either the suppl/ layout changed or the network" >&2
  echo "refused. Open https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193716" >&2
  echo "and download the per-sample .h5 files by hand into $PWD." >&2
  exit 1
fi

echo
echo "downloaded:"
ls -la *.h5

echo
echo "Next: write the arm mapping. One line per file, tab separated:"
echo
echo "    file<TAB>arm<TAB>sample<TAB>donor"
echo
echo "with arm one of: primary_fresh | primary_cultured | iAEC2"
echo "The paper's design (verify against the GSM titles, do not assume):"
echo "  2x primary pre-culture      HTII-280+ FACS, donors PL1 and PL2"
echo "  2x primary cultured P0      same two donors, 21d MRC5 + CK+DCI, EPCAM+"
echo "  3x iAEC2                    SPC2-ST-B2 d7: 3D feeder-free / 3D insert /"
echo "                              3D insert + MRC5 (EPCAM+)"
echo
echo "Save it as $PWD/arms.tsv, then:"
echo "    python scripts/prepare_gse193716.py --dir $PWD --arms $PWD/arms.tsv \\"
echo "        --outdir data/gse193716_export"
