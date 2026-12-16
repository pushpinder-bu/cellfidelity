#!/bin/bash
# Fetch the He et al. 2022 human fetal lung cell atlas (Rawlins lab).
#
#   bash scripts/fetch_fetal_lung_atlas.sh [dest]
#
# This is the reference for scoring iLM (iPSC-derived lung mesenchyme), which
# the HLCA cannot serve: the HLCA is adult, and day-17/26 iLM are fetal-like,
# so an adult reference asks a different question and would score them low for
# the wrong reason.
#
# He P, Lim K, Sun D, et al. "A human fetal lung cell atlas uncovers
# proximal-distal gradients of differentiation and key regulators of
# epithelial fates." Cell 185(25):4841-4860.e25 (2022).
# doi:10.1016/j.cell.2022.11.005
#
# URLs are taken verbatim from https://fetal-lung.cellgeni.sanger.ac.uk/scRNA.html
# (read 15 Dec 2026). Nothing here is constructed by pattern.
#
# Two files, because they do different jobs:
#   2022FetalLungIntCounts.h5ad.gz  the page labels this "Download raw integers".
#       The pipeline needs RAW COUNTS -- depth matching thins counts and is
#       meaningless on normalised data (DESIGN.md trap 10).
#   C0filtered.h5ad                 the page labels this "Fibroblast and smooth
#       muscle" -- the mesenchymal compartment, and the annotation we score
#       iLM against.
#
# Run this on SCC, not in a Cowork session: cellgeni.cog.sanger.ac.uk is not
# on the session's network allow-list, and these files are large.
#
# ALWAYS run scripts/check_reference_h5ad.py on whatever lands here before
# scoring against it. The download page does not state which object carries
# which obs columns, and a reference with no donor column cannot supply a
# held-out null -- which is the whole point of the score.
set -euo pipefail

DEST=${1:-reference_data/fetal_lung_he2022}
mkdir -p "$DEST"
cd "$DEST"

BASE=https://cellgeni.cog.sanger.ac.uk/fetal-lung

for f in 2022FetalLungIntCounts.h5ad.gz C0filtered.h5ad Assembled10DomainsFiltered.h5ad; do
  if [ -s "$f" ]; then
    echo "already have $f"
  else
    echo "fetching $f ..."
    curl -fL --retry 3 -o "$f.part" "$BASE/$f"
    mv "$f.part" "$f"
  fi
done

# Decompress the raw-counts object. h5py cannot read a .gz -- it reports only
# "file signature not found", which names neither the cause nor the fix -- so
# the gz is unpacked here rather than left as a trap for the next step.
if [ -s 2022FetalLungIntCounts.h5ad.gz ] && [ ! -s 2022FetalLungIntCounts.h5ad ]; then
  echo "decompressing 2022FetalLungIntCounts.h5ad.gz ..."
  gunzip -c 2022FetalLungIntCounts.h5ad.gz > 2022FetalLungIntCounts.h5ad.part
  mv 2022FetalLungIntCounts.h5ad.part 2022FetalLungIntCounts.h5ad
fi

echo
echo "downloaded into $(pwd):"
ls -lh
echo
echo "NEXT, and do not skip it:"
echo "  python scripts/check_reference_h5ad.py --h5ad $(pwd)/C0filtered.h5ad"
echo "  python scripts/check_reference_h5ad.py --h5ad $(pwd)/2022FetalLungIntCounts.h5ad"
