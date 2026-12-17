#!/usr/bin/env bash
# Submit the iCD4 run against ref_blood_v2 with no reliance on environment
# inheritance.
#
# Three attempts loaded ref_blood_coarse.h5ad instead of ref_blood_v2.h5ad
# while TAG and OUTDIR propagated fine. The qsub carries `#$ -V`, so an
# H5AD exported in the submitting shell reaches the job and wins. Passing the
# variables with `qsub -v` names them explicitly and removes the question.
set -euo pipefail
cd "$(dirname "$0")/.."

REF=data/ref_blood_v2.h5ad
TAG=${TAG:-icd4_v2ref2}
OUT=results/private/fidelity_$TAG

[ -f "$REF" ] || { echo "MISSING: $REF -- the v2 build never landed here"; exit 1; }
echo "reference : $REF  ($(du -h "$REF" | cut -f1))"
echo "tag       : $TAG"
echo "outdir    : $OUT"
[ -e "$OUT" ] && { echo "REFUSING: $OUT already exists -- pick another TAG"; exit 1; }

# Anything inherited would override what we mean to pass.
unset H5AD EXPORTS LINEAGE TYPE_COL STUDY_COL DOWNSAMPLE OUTDIR || true

qsub -v "H5AD=$REF,EXPORTS=data/exports,LINEAGE=CD4_pooled,TYPE_COL=cell_type_grouped,STUDY_COL=study,TAG=$TAG,OUTDIR=$OUT" \
     scripts/run_fidelity_icd4.qsub

echo
echo "when it starts, the first thing to check:"
echo "  grep -A3 'resolved parameters' logs/fidelity_icd4.o\$(ls -t logs/fidelity_icd4.o* | head -1 | sed 's/.*o//')"
echo "  -> H5AD must read $REF, and the check below it must say 9 studies"
