#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
init 'Usage: run.sh [--check] CONFIG [all|region|brsk2]' "$@"
case "$MODE" in all|region|brsk2) ;; *) fail "Unknown mode: $MODE";; esac
here="$REPO/scripts/06_coloc"; out="$WORK/06"
pso="$WORK/01/FinnGen_R12.tsv.gz"; ipf="$WORK/01/GBMI.tsv.gz"
file "$pso"; file "$ipf"; tool "$RS"
if [[ "$MODE" != brsk2 ]]; then
  anchors="$REPO/config/five_q33_sentinels.tsv"; file "$anchors"
  chr5=$(path DISCOVERY_COLOC_BFILE); bed_prefix "$chr5"
fi
if [[ "$MODE" != region ]]; then
  tool "$PY"; tissues=$(input BR_SK2_TISSUES); eqtl=$(path GTEX_EQTL_DIR)
  while IFS=$'\t' read -r trait tissue; do
    [[ "$trait" == trait ]] && continue
    [[ "$trait" =~ ^(IPF|PSORIASIS)$ && "$tissue" =~ ^[A-Za-z0-9_-]+$ ]] || fail "Invalid trait or tissue in $tissues"
    file "$eqtl/$tissue.BRSK2.tsv"
  done < "$tissues"
fi
check_only
mkdir -p "$out"
if [[ "$MODE" != brsk2 ]]; then
  "$RS" --vanilla "$here/discovery_coloc.R" "$pso" "$ipf" "$chr5" "$anchors" "$out"
fi
if [[ "$MODE" != region ]]; then
  "$PY" "$here/match_brsk2.py" --psoriasis "$pso" --ipf "$ipf" --out "$out/brsk2" --eqtl-dir "$eqtl" --tissues "$tissues"
  "$RS" --vanilla "$here/brsk2_priors.R" "$out/brsk2" "$tissues"
fi
