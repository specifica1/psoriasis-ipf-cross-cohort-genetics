# Used by discovery and cross-cohort workflows.
ldsc_preflight() {
  LD_PY=${LDSC_PYTHON:-python2}
  LD_CODE=$(path LDSC_DIR)
  HM3=$(input HAPMAP3)
  LD_PREFIX=$(path LDSC_LD_PREFIX)
  [[ "$LD_PREFIX" == */ || "$LD_PREFIX" == *. ]] || fail "LDSC_LD_PREFIX must end in / or ."
  tool "$LD_PY"; file "$LD_CODE/munge_sumstats.py"; file "$LD_CODE/ldsc.py"
  for chr in {1..22}; do
    file "$LD_PREFIX$chr.l2.ldscore.gz"
    file "$LD_PREFIX$chr.l2.M_5_50"
  done
}
munge() {
  local data=$1 out=$2
  shift 2
  "$LD_PY" "$LD_CODE/munge_sumstats.py" --sumstats "$data" --snp SNP --a1 A1 --a2 A2 \
    --p PVAL --signed-sumstats BETA,0 --merge-alleles "$HM3" --chunksize 500000 --out "$out" "$@"
  file "$out.sumstats.gz"
}
ldsc() {
  "$LD_PY" "$LD_CODE/ldsc.py" --ref-ld-chr "$LD_PREFIX" --w-ld-chr "$LD_PREFIX" "$@"
}

ldsc_rg() {
  local first=$1 second=$2 out=$3
  # Python 2 LDSC renders trait paths through an ASCII log writer.
  # Relative aliases also keep comma-separated arguments unambiguous.
  (
    local scratch
    scratch=$(mktemp -d)
    trap 'rm -f -- "$scratch/trait1.sumstats.gz" "$scratch/trait2.sumstats.gz"; rmdir -- "$scratch"' EXIT
    ln -s -- "$first" "$scratch/trait1.sumstats.gz"
    ln -s -- "$second" "$scratch/trait2.sumstats.gz"
    cd "$scratch"
    ldsc --rg trait1.sumstats.gz,trait2.sumstats.gz --out "$out"
  )
  file "$out.log"
  if ! grep -q '^Summary of Genetic Correlation Results' "$out.log" ||
     grep -q '^Traceback' "$out.log"; then
    fail "LDSC did not finish the genetic correlation report: $out.log"
  fi
}
