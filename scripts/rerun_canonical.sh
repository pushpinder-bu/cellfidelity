#!/bin/bash
# Re-run the canonical merged scoring twice, to make its numbers bit-reproducible.
#
#   H5AD=/restricted/projectnb/crem-bioinfo/reference_data/HLCA/hlca_core_healthy_584944.h5ad \
#   bash scripts/rerun_canonical.sh
#
# Why twice. `results/merged_fix_a` predates commit 9490687, where the PCA
# inside the embedding was given a fixed random_state. Until then no run of
# this pipeline was bit-reproducible, and the canonical table is one of those
# runs. One fresh run would replace an unreproducible number with a number
# nobody has reproduced. Two runs, compared exactly, is the claim.
#
# Why DOWNSAMPLE is a number and not `auto`. `auto` resolves to the lowest
# population median, which is 4,140 for this export -- but only as long as the
# export holds the same populations. Typing the number keeps this script
# pointed at the published scale even after a dataset is added to the merge.
#
# Submit from the repo root with NO conda env active: `qsub -V` copies the
# submitting shell, and an already-activated env shadows the one the job loads.
# Variables go on the qsub line for the same reason.
#
# Afterwards:
#   python scripts/check_reproducible.py results/merged_seed_a results/merged_seed_b \
#       --against results/merged_fix_a
#   python analysis/19_report_card.py results/merged_seed_a ...   # re-grade
#
# The parameters below are INFERRED from merged_fix_a's report header and
# population names; no job log is in the repository. The log itself should
# still be on SCC -- the wrapper has echoed its resolved parameters since
# 447b305 (14 Oct) and merged_fix_a ran on 15 Oct. Check before submitting:
#
#   grep -l "TAG  *merged_fix_a" logs/*.log | xargs grep -A18 "resolved parameters"
#
# and if it disagrees with the -v line below, the log is right.

set -euo pipefail

H5AD=${H5AD:?set H5AD to the HLCA core .h5ad}
ENG=${ENG:-data/merged_iat2}
[ -d "$ENG" ] || { echo "no export at $ENG -- run scripts/merge_exports.py first" >&2; exit 1; }
[ -z "${CONDA_DEFAULT_ENV:-}" ] || { echo "a conda env is active ($CONDA_DEFAULT_ENV); deactivate it first" >&2; exit 1; }
mkdir -p logs

for run in a b; do
  TAG=merged_seed_$run
  qsub -N "canon_$run" \
    -v H5AD="$H5AD",ENG="$ENG",TAG="$TAG",OUTDIR="results/$TAG",GENOTYPE_COL=population,TIMEPOINT_COL=,CORRECTED_LABEL=,DOWNSAMPLE=4140 \
    scripts/run_composition.qsub
done

cat <<MSG

Two jobs submitted. Before trusting either, read the second line of
results/merged_seed_a/composition_merged_seed_a.md. It must say

    Reference: 21,594 primary cells, 22 cell types, 11 studies; target AT2;
    17,597 shared genes; embedder hvgpca; depth 4140

If any of those differ, the run is not the canonical one with a seed: something
in the export or the reference changed, and the comparison below means nothing.
MSG
