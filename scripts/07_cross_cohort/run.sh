#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
source "$REPO/scripts/02_mixer_ldsc/ldsc.sh"
init 'Usage: run.sh [--check] CONFIG [all|ldsc|lava|coloc]' "$@"
case "$MODE" in all|ldsc|lava|coloc) ;; *) fail "Unknown mode: $MODE";; esac
here="$REPO/scripts/07_cross_cohort"; config="$REPO/config"; out="$WORK/07"
loci="$config/four_lava_loci.tsv"; file "$loci"
tool "$RS"
if [[ "$MODE" != lava ]]; then
  ref=$(path LAVA_BFILE); bed_prefix "$ref"
  tool "$PY"; tool gzip
  chain=$(input REFERENCE_CHAIN)
fi
if [[ "$MODE" == all || "$MODE" == ldsc ]]; then
  ldsc_preflight
  stuart=$(input STUART_GWAS); chin=$(input CHIN_GWAS)
  discovery_pso=${DISCOVERY_PSO_SUMSTATS:-"$WORK/02/ldsc/FinnGen_R12.sumstats.gz"}
  discovery_ipf=${DISCOVERY_IPF_SUMSTATS:-"$WORK/02/ldsc/GBMI.sumstats.gz"}
  discovery_pso=$(absolute "$discovery_pso"); discovery_ipf=$(absolute "$discovery_ipf")
  file "$discovery_pso"; file "$discovery_ipf"
fi
if [[ "$MODE" == lava ]]; then
  file "$out/ldsc_replication.log"; file "$out/lava_input_info.tsv"
  bed_prefix "$out/lava_1000G_EUR_four_loci"
fi
if [[ "$MODE" == all || "$MODE" == coloc ]]; then
  anchors="$config/five_q33_sentinels.tsv"; file "$anchors"
  cohorts=()
  for cohort in FinnGen_R12 GBMI Stuart Chin; do
    f="$WORK/01/$cohort.tsv.gz"; file "$f"; cohorts+=("$f")
  done
fi
check_only
mkdir -p "$out"
if [[ "$MODE" != lava ]]; then
  "$PY" "$here/subset_reference.py" "$ref" "$out" "$loci"
fi
if [[ "$MODE" == all || "$MODE" == ldsc ]]; then
  "$RS" --vanilla "$here/prepare_gwas.R" "$LD_PREFIX" "$HM3" "$chain" "$config" "$out" "$stuart" "$chin"
  while IFS=$'\t' read -r trait cases controls total neff; do
    if [[ "$trait" != phenotype ]]; then
      munge "$out/$trait.ldsc_input.tsv.gz" "$out/$trait" --N "$neff"
    fi
  done < "$out/sample_sizes.tsv"
  ldsc_rg "$discovery_pso" "$discovery_ipf" "$out/ldsc_discovery"
  ldsc_rg "$discovery_pso" "$out/IPF.sumstats.gz" "$out/ldsc_A"
  ldsc_rg "$out/PSO.sumstats.gz" "$discovery_ipf" "$out/ldsc_B"
  ldsc_rg "$out/PSO.sumstats.gz" "$out/IPF.sumstats.gz" "$out/ldsc_replication"
  "$PY" "$here/ldsc_summary.py" "$out"
fi
if [[ "$MODE" == all || "$MODE" == lava ]]; then
  "$RS" --vanilla "$here/local_lava.R" "$out" "$loci"
fi
if [[ "$MODE" == all || "$MODE" == coloc ]]; then
  "$RS" --vanilla "$here/regional_coloc.R" "$out" "$out/five_q33_reference.tsv" "$chain" "$anchors" "${cohorts[@]}"
fi
