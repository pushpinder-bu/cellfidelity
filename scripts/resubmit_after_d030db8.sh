#!/usr/bin/env bash
# Re-submit the four fidelity runs after d030db8 (the median/strict-majority
# consensus fix), which changed the gate coordinate.
#
# Every qsub takes its paths as required variables, so this recovers them from
# the previous runs' logs rather than asking you to remember them. It prints
# what it found and the exact command it would run, and submits nothing until
# you pass SUBMIT=1.
#
# Results go to a *_fixed OUTDIR so the pre-fix runs survive for comparison --
# the whole point is to check the controls did not move.
#
#   ./scripts/resubmit_after_d030db8.sh            # show the plan
#   SUBMIT=1 ./scripts/resubmit_after_d030db8.sh   # actually qsub
set -uo pipefail
cd "$(dirname "$0")/.."

# Pull "  VAR   value" out of a qsub's resolved-parameters block, newest log wins.
recover () {               # recover VAR 'log-glob'
  local var="$1" glob="$2" hit=""
  for f in $(ls -t $glob 2>/dev/null); do
    hit=$(grep -hE "^[[:space:]]*${var}[[:space:]]+[^[:space:]]" "$f" 2>/dev/null \
          | tail -1 | awk '{print $2}')
    [ -n "$hit" ] && [ "$hit" != "<unset," ] && { printf '%s' "$hit"; return 0; }
  done
  return 1
}

plan () {                  # plan NAME QSUB OUTDIR 'VAR=val' ...
  local name="$1" qsub="$2" outdir="$3"; shift 3
  local missing=0 env=()
  for kv in "$@"; do
    [ "${kv#*=}" = "" ] && { echo "  !! ${kv%%=*} not found in logs"; missing=1; }
    env+=("$kv")
  done
  echo "--- $name"
  for kv in "${env[@]}"; do printf '    %s\n' "$kv"; done
  printf '    OUTDIR=%s\n' "$outdir"
  if [ "$missing" = 1 ]; then
    echo "    SKIPPED -- fill the missing value in by hand:"
    echo "    ${env[*]} OUTDIR=$outdir qsub $qsub"
    return
  fi
  if [ "${SUBMIT:-0}" = 1 ]; then
    env "${env[@]}" "OUTDIR=$outdir" qsub "$qsub"
  else
    echo "    would run:  ${env[*]} OUTDIR=$outdir qsub $qsub"
  fi
}

echo "commit: $(git rev-parse --short HEAD)"
echo "mode  : $([ "${SUBMIT:-0}" = 1 ] && echo SUBMIT || echo 'dry run (SUBMIT=1 to send)')"
echo

plan iAT1 scripts/run_fidelity_iat1.qsub results/private/fidelity_iat1_fixed \
  "H5AD=$(recover H5AD 'logs/*iat1*')" \
  "EXPORTS=$(recover EXPORTS 'logs/*iat1*')" \
  "TAG=iat1"

plan iLM scripts/run_fidelity_ilm.qsub results/private/fidelity_ilm_fixed \
  "H5AD=$(recover H5AD 'logs/*ilm*')" \
  "EXPORTS=$(recover EXPORTS 'logs/*ilm*')" \
  "TAG=ilm"

plan iAT2 scripts/run_composition.qsub results/private/fidelity_iat2_fixed \
  "H5AD=$(recover H5AD 'logs/*iat2* logs/*composition*')" \
  "ENG=$(recover ENG 'logs/*iat2* logs/*composition*')" \
  "LINEAGE=AT2" "TAG=iat2"

plan iCD4 scripts/run_fidelity_icd4.qsub results/private/fidelity_icd4_pooled_fixed \
  "H5AD=data/ref_blood_v2.h5ad" \
  "EXPORTS=$(recover EXPORTS 'logs/*icd4*')" \
  "LINEAGE=CD4_pooled" "TYPE_COL=cell_type_grouped" "TAG=icd4_pooled"

echo
echo "after they land:"
echo "  grep -c 'already at or below' logs/*.log      # must be 0"
echo "  controls should hold at ~94.6 / 97.4 / 98.8"
