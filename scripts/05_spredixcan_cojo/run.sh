#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
init 'Usage: run.sh [--check] CONFIG [all|twas|cojo]' "$@"
case "$MODE" in all|twas|cojo) ;; *) fail "Unknown mode: $MODE";; esac
here="$REPO/scripts/05_spredixcan_cojo"
out="$WORK/05"; data="$out/cojo_input"
meta=$(path METAXCAN_DIR); file "$meta/SPrediXcan.py"
model_dir=$(path GTEX_MODELS); directory "$model_dir"
metapy=${METAXCAN_PYTHON:-python3}; tool "$metapy"; tool gzip
gb="$WORK/01/GBMI.no_mhc.tsv.gz"; file "$gb"
if [[ "$MODE" != cojo ]]; then
  tissues=$(input GTEX_TISSUES)
  pso="$WORK/01/FinnGen_R12.no_mhc.tsv.gz"; file "$pso"; tool "$RS"
  while IFS= read -r tissue; do
    [[ "$tissue" =~ ^[A-Za-z0-9_-]+$ ]] || fail "Invalid GTEx tissue identifier"
    file "$model_dir/en_$tissue.db"; file "$model_dir/en_$tissue.txt.gz"
  done < <(tail -n +2 "$tissues")
fi
if [[ "$MODE" != twas ]]; then
  tool "$RS"; tool "$PY"; tool "${GCTA:-gcta64}"; tool "${PLINK:-plink}"
  bsk=$(input BR_SK2_TISSUES); eqtl=$(path GTEX_EQTL_DIR)
  ref=$(path COJO_CHR11_BFILE); bed_prefix "$ref"
  chain=$(input REFERENCE_CHAIN); raw=$(input GBMI_GWAS)
  while IFS=$'\t' read -r trait tissue; do
    if [[ "$trait" == IPF ]]; then
      [[ "$tissue" =~ ^[A-Za-z0-9_-]+$ ]] || fail "Invalid GTEx tissue identifier"
      file "$model_dir/en_$tissue.db"; file "$model_dir/en_$tissue.txt.gz"; file "$eqtl/$tissue.BRSK2.tsv"
    fi
  done < "$bsk"
fi
check_only
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
spx() {
  local gwas=$1 db=$2 cov=$3 result=$4
  "$metapy" "$meta/SPrediXcan.py" --gwas_file "$gwas" --model_db_path "$db" --covariance "$cov" \
    --snp_column SNP --effect_allele_column A1 --non_effect_allele_column A2 --zscore_column Z \
    --keep_non_rsid --additional_output --throw --overwrite --output_file "$result" > "$result.log" 2>&1
}
if [[ "$MODE" != cojo ]]; then
  mkdir -p "$out/twas"
  for name in PSORIASIS IPF; do
    gwas="$gb"; if [[ "$name" == PSORIASIS ]]; then gwas="$pso"; fi
    local_stats="$out/twas/$name.tsv"
    gzip -cd "$gwas" > "$local_stats"
    outdir="$out/twas/$name"; mkdir -p "$outdir"
    while IFS= read -r tissue; do
      spx "$local_stats" "$model_dir/en_$tissue.db" "$model_dir/en_$tissue.txt.gz" "$outdir/$tissue.csv"
    done < <(tail -n +2 "$tissues")
    "$RS" --vanilla "$here/twas_summary.R" "$outdir" "$tissues" "$out/twas/$name"
  done
fi
if [[ "$MODE" != twas ]]; then
  mkdir -p "$data" "$out/conditioned"
  "$RS" --vanilla "$here/prepare_cojo.R" "$raw" "$ref" "$chain" "$data" "$out"
  "${PLINK:-plink}" --bfile "$ref" --chr 11 --from-bp 500000 --to-bp 2500000 \
    --make-bed --keep-allele-order --threads "$THREADS" --out "$data/ref11p15"
  cojo() {
    "${GCTA:-gcta64}" --bfile "$data/ref11p15" --cojo-collinear 0.9 --diff-freq 0.2 --thread-num "$THREADS" "$@"
  }
  cojo --cojo-file "$data/IPF_11p15p5.ma" --cojo-slct --cojo-p 5e-8 --out "$out/cojo_selected"
  cojo --cojo-file "$data/IPF_11p15p5_n_eff.ma" --cojo-slct --cojo-p 5e-8 --out "$out/cojo_selected_n_eff"
  "$PY" "$here/prepare_brsk2_models.py" "$bsk" "$eqtl" "$model_dir" "$out" "$data" "$gb"
  for name in MUC5B original_lead selected selected_n_eff; do
    maf="$data/IPF_11p15p5.ma"; leads="$data/$name.snps"
    if [[ "$name" == selected_n_eff ]]; then maf="$data/IPF_11p15p5_n_eff.ma"; leads="$data/selected.snps"; fi
    cojo --cojo-file "$maf" --cojo-cond "$leads" --out "$out/cojo_${name}_cond"
  done
  "${PLINK:-plink}" --bfile "$data/ref11p15" --extract "$data/ld_variants.snps" --ld-snp-list "$data/ld_leads.snps" \
    --r2 dprime --ld-window 99999 --ld-window-kb 2000 --ld-window-r2 0 --threads "$THREADS" --out "$out/lead_vs_brsk2"
  "$PY" "$here/prepare_brsk2_spredixcan.py" "$model_dir" "$data" "$out"
  while IFS= read -r tissue; do
    for mode in original MUC5B_cond MUC5B_marginal_matched original_lead_cond original_lead_marginal_matched \
                selected_cond selected_marginal_matched selected_n_eff_cond selected_n_eff_marginal_matched; do
      spx "$data/${mode}_z.tsv" "$data/$tissue.db" "$data/$tissue.cov" "$out/conditioned/${tissue}__${mode}.csv"
    done
  done < "$data/tissue_names.txt"
  "$RS" --vanilla "$here/conditional_summary.R" "$out/conditioned" "$out/S7_BRSK2_conditional.tsv"
fi
