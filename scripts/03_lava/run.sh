#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
init 'Usage: run.sh [--check] CONFIG [all]' "$@"
[[ "$MODE" == all ]] || fail "Unknown mode: $MODE"
tool "$RS"; tool "${PLINK:-plink}"; tool awk
ref=$(path LAVA_BFILE); bed_prefix "$ref"
pso="$WORK/01/FinnGen_R12.tsv.gz"; ipf="$WORK/01/GBMI.tsv.gz"
rg=${DISCOVERY_RG_LOG:-"$WORK/02/ldsc/discovery_rg.log"}; rg=$(absolute "$rg")
file "$pso"; file "$ipf"; file "$rg"
loci="$REPO/config/lava_136_loci.tsv"; file "$loci"
gtf=""
if [[ -n "${GENCODE_V19_GTF:-}" ]]; then gtf=$(input GENCODE_V19_GTF); fi
check_only
out="$WORK/03"; mkdir -p "$out"
awk 'BEGIN{OFS="\t"} NR>1 {print $2,$3,$4,"L"$1}' "$loci" > "$out/ranges.tsv"
"${PLINK:-plink}" --bfile "$ref" --extract range "$out/ranges.tsv" --make-bed --threads "$THREADS" --out "$out/reference"
"$RS" --vanilla "$REPO/scripts/03_lava/discovery.R" "$out" "$rg" "$pso" "$ipf" "$loci" "$REPO/config/datasets.tsv" "$THREADS"
if [[ -n "$gtf" ]]; then
  "$RS" --vanilla "$REPO/scripts/03_lava/annotate_loci.R" "$gtf" "$out/Table1_LAVA_selected_loci.tsv" "$out"
fi
