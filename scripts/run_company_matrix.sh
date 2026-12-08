#!/bin/bash
# How far does a population's fidelity score move with the company it is scored
# in? Three iPSC-AT2 datasets from one lab, scored in every combination.
#
#   H5AD=<hlca core .h5ad> bash scripts/run_company_matrix.sh stage1
#   ... wait for the two jobs ...
#   H5AD=<hlca core .h5ad> bash scripts/run_company_matrix.sh stage2
#
# Why this replaces "add a third dataset"
# ---------------------------------------
# The result as currently quoted is: scored separately, GSE193716 iAEC2 and
# GSE160801 iAT2 sat at 5.2% and 67-78% above the control floor; scored
# together, 47.2% and 70.5-79.8%. The "together" side is merged_fix_a. The
# "separately" side was measured before 1e3e5f4, and DESIGN.md says of exactly
# those numbers that they "must not be quoted ... measured on the broken
# machinery, and part of it was this" (trap 12). So the comparison has one
# post-fix arm and one pre-fix arm, and nobody has measured the separate scores
# on the fixed pipeline. Adding a dataset to that would be building on it.
#
# So: every context, one pipeline version, one seed, ONE depth.
#
#     A  B  C          each dataset alone
#     AB AC BC         each pair            (AB is merged_fix_a's design)
#     ABC              all three
#
#     A = GSE193716   B = GSE160801   C = GSE272862
#
# Every population then has a score in four contexts. How much it moves across
# them, against a seeded replicate that does not move at all, is the result.
#
# Why two stages
# --------------
# Depth has to be the same in all seven or depth is confounded with company.
# Thinning cannot go up, so the common depth is set by the run with the fewest
# shared genes, which is ABC. Stage 1 scores ABC with DOWNSAMPLE=auto purely to
# read that depth off the pipeline's own report -- not to compute it a second
# way here and get it subtly different. Stage 2 rounds it DOWN to the hundred
# (so no population sits at or below the target) and scores all seven at that.
#
# Submit from the repo root with no conda env active (see run_composition.qsub).

set -euo pipefail

STAGE=${1:?usage: run_company_matrix.sh stage1|stage2}
H5AD=${H5AD:?set H5AD to the HLCA core .h5ad}
EXP_A=${EXP_A:-data/gse193716_export}
EXP_B=${EXP_B:-data/sftpc_export}
EXP_C=${EXP_C:-data/gse272862_export}
OUT=data/company
RES=results/company
PROBE=$RES/probe/composition_company_probe.md

[ -z "${CONDA_DEFAULT_ENV:-}" ] || { echo "a conda env is active ($CONDA_DEFAULT_ENV); deactivate it first" >&2; exit 1; }
[ -s "$H5AD" ] || { echo "no file at H5AD=$H5AD" >&2; exit 1; }
for e in "$EXP_A" "$EXP_B" "$EXP_C"; do
  for f in counts.mtx features.tsv barcodes.tsv metadata.csv; do
    [ -s "$e/$f" ] || { echo "$e/$f is missing. Set EXP_A / EXP_B / EXP_C if the exports live elsewhere." >&2; exit 1; }
  done
done
mkdir -p logs "$RES"

submit() {  # submit CTX TAG OUTDIR DOWNSAMPLE [extra qsub args]
  local ctx=$1 tag=$2 outdir=$3 depth=$4; shift 4
  qsub -N "co_$tag" "$@" \
    -v H5AD="$H5AD",ENG="$OUT/$ctx",TAG="$tag",OUTDIR="$outdir",GENOTYPE_COL=population,TIMEPOINT_COL=,CORRECTED_LABEL=,DOWNSAMPLE="$depth" \
    scripts/run_composition.qsub
}

case "$STAGE" in
stage1)
  qsub -v EXP_A="$EXP_A",EXP_B="$EXP_B",EXP_C="$EXP_C",OUT="$OUT" scripts/merge_company.qsub
  submit ABC company_probe "$RES/probe" auto -hold_jid co_merge
  cat <<MSG

Submitted: the merge (co_merge) and the depth probe, held until the merge ends.
When both are done, check two things before stage 2:

  grep "^===" logs/co_merge_*.log          # seven lines: A B C AB AC BC ABC
  sed -n 5p $PROBE                                        # the Reference: line

The probe's line gives the common depth. Then:

  H5AD=$H5AD bash scripts/run_company_matrix.sh stage2
MSG
  ;;
stage2)
  [ -s "$PROBE" ] || { echo "no $PROBE -- stage 1 has not finished" >&2; exit 1; }
  raw=$(grep -o 'depth `[0-9]*`' "$PROBE" | head -1 | tr -dc '0-9')
  [ -n "$raw" ] || { echo "could not read the depth from $PROBE" >&2; exit 1; }
  DEPTH=${DEPTH:-$(( raw / 100 * 100 ))}
  [ "$DEPTH" -ge 1000 ] || { echo "common depth $DEPTH is below 1,000 UMI; that is too thin to score. Stop and look at which population set it." >&2; exit 1; }
  for ctx in A B C AB AC BC ABC; do
    [ -s "$OUT/$ctx/counts.mtx" ] || { echo "$OUT/$ctx is not built -- check logs/co_merge_*.log" >&2; exit 1; }
  done
  echo "probe resolved $raw UMI/cell; scoring all seven contexts at $DEPTH"
  echo "$DEPTH" > "$RES/DEPTH"
  for ctx in A B C AB AC BC ABC; do
    submit "$ctx" "company_$ctx" "$RES/$ctx" "$DEPTH"
  done
  cat <<MSG

Seven jobs submitted. In each log, the block after "downsampling to a common"
must NOT say "(already at or below target)" against any population. If one
does, that population was not thinned to $DEPTH and its context is not
comparable with the others: re-run stage 2 with DEPTH=<something lower>.

When they finish, the whole of $RES is what to send back -- it is public data
and small once the per-cell tables are gzipped.
MSG
  ;;
*) echo "usage: run_company_matrix.sh stage1|stage2" >&2; exit 1;;
esac
