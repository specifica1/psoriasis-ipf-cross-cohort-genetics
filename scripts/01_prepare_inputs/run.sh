#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
init 'Usage: run.sh [--check] CONFIG [all|discovery|external]' "$@"
case "$MODE" in all|discovery|external) ;; *) fail "Unknown mode: $MODE";; esac
tool "$RS"
cohorts=(); inputs=()
if [[ "$MODE" != external ]]; then
  fg=FINNGEN_GWAS; gb=GBMI_GWAS
  if [[ -n "${FINNGEN_DISCOVERY_OVERRIDE:-}" ]]; then fg=FINNGEN_DISCOVERY_OVERRIDE; fi
  if [[ -n "${GBMI_DISCOVERY_OVERRIDE:-}" ]]; then gb=GBMI_DISCOVERY_OVERRIDE; fi
  cohorts+=(FinnGen_R12 GBMI)
  discovery_pso=$(input "$fg"); discovery_ipf=$(input "$gb")
  inputs+=("$discovery_pso" "$discovery_ipf")
fi
if [[ "$MODE" != discovery ]]; then
  cohorts+=(Stuart Chin)
  external_pso=$(input STUART_GWAS); external_ipf=$(input CHIN_GWAS)
  inputs+=("$external_pso" "$external_ipf")
fi
for item in "${inputs[@]}"; do file "$item"; done
check_only
mkdir -p "$WORK/01"
for i in "${!cohorts[@]}"; do
  "$RS" --vanilla "$REPO/scripts/01_prepare_inputs/normalize.R" "${cohorts[i]}" "${inputs[i]}" "$WORK/01" "$REPO/config/datasets.tsv"
done
