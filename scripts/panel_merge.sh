#!/bin/bash
# Merge every export named in a panel manifest, by one of two gene rules.
#
#   PANEL=results/private/iat2_panel/score_manifest.tsv H5AD=<reference.h5ad> \
#     bash scripts/panel_merge.sh check              # names only; safe on a login node
#     bash scripts/panel_merge.sh ann       <outdir> # annotation-aware gene space
#     bash scripts/panel_merge.sh intersect <outdir> # genes every object happens to carry
#
# PANEL has four whitespace-separated columns, one export per line:
#   <name>  <export folder>  <population column(s), joined with +>  <annotation>
# where <annotation> is the id<TAB>symbol gene list the export was counted
# against, or the word `own` when the export's features.tsv is that whole list.
# The manifest names in-house projects, so it lives under results/private.
set -euo pipefail
mode=${1:?check, ann or intersect}
out=${2:-}
PANEL=${PANEL:?set PANEL to the panel manifest}

names=(); exps=(); labs=(); anns=()
while read -r n e l a _; do
  [ -z "${n:-}" ] && continue
  case "$n" in \#*) continue ;; esac
  if [ -z "${a:-}" ]; then echo "!! $PANEL: line for '$n' needs four columns" >&2; exit 1; fi
  if [ ! -s "$e/features.tsv" ]; then echo "!! $n: no export at $e" >&2; exit 1; fi
  if [ "$a" != own ] && [ ! -s "$a" ]; then echo "!! $n: annotation $a not found" >&2; exit 1; fi
  names+=("$n"); exps+=("$e"); labs+=("$l"); anns+=("$a")
done < "$PANEL"
echo "panel: ${#names[@]} exports from $PANEL"

case "$mode" in
  check)
    python scripts/merge_exports.py --genes-only --outdir /dev/null \
      --exports "${exps[@]}" --names "${names[@]}" --labels "${labs[@]}" \
      --annotations "${anns[@]}" ${H5AD:+--reference-h5ad "$H5AD"} ;;
  ann)
    : "${out:?give the output folder}" "${H5AD:?set H5AD so genes are named as the reference names them}"
    python scripts/merge_exports.py --outdir "$out" \
      --exports "${exps[@]}" --names "${names[@]}" --labels "${labs[@]}" \
      --annotations "${anns[@]}" --reference-h5ad "$H5AD" ;;
  intersect)
    : "${out:?give the output folder}"
    python scripts/merge_exports.py --outdir "$out" \
      --exports "${exps[@]}" --names "${names[@]}" --labels "${labs[@]}" ;;
  *) echo "unknown mode '$mode'" >&2; exit 1 ;;
esac
