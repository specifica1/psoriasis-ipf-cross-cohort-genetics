#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
source "$REPO/scripts/02_mixer_ldsc/ldsc.sh"
init 'Usage: run.sh [--check] CONFIG [all|ldsc|mixer]' "$@"
case "$MODE" in all|ldsc|mixer) ;; *) fail "Unknown mode: $MODE";; esac
fg="$WORK/01/FinnGen_R12.no_mhc.tsv.gz"; gb="$WORK/01/GBMI.no_mhc.tsv.gz"
out="$WORK/02"
tool "$PY"
if [[ "$MODE" != mixer ]]; then
  file "$fg"; file "$gb"
  ldsc_preflight
fi
if [[ "$MODE" != ldsc ]]; then
  mixer_pso=${MIXER_PSO_INPUT:-"$fg"}
  mixer_ipf=${MIXER_IPF_INPUT:-"$gb"}
  mixer_pso=$(absolute "$mixer_pso"); mixer_ipf=$(absolute "$mixer_ipf")
  file "$mixer_pso"; file "$mixer_ipf"
  mxpy=${MIXER_PYTHON:-python3}
  mxdir=$(path MIXER_DIR); mxlib=$(input MIXER_LIB)
  tool "$mxpy"; tool gzip
  file "$mxdir/precimed/mixer.py"; file "$mxdir/precimed/mixer_figures.py"
  bim=$(path MIXER_BIM_PATTERN); ld=$(path MIXER_LD_PATTERN); extracts=$(path MIXER_EXTRACT_PATTERN)
  [[ "$bim" == *@* && "$ld" == *@* && "$extracts" == *'{rep}'* ]] || fail 'Configure @ chromosome and {rep} replicate placeholders'
  for chr in {1..22}; do file "${bim//@/$chr}"; file "${ld//@/$chr}"; done
  read -r -a reps <<< "$(value MIXER_REPLICATES)"
  for rep in "${reps[@]}"; do
    [[ "$rep" =~ ^[1-9][0-9]*$ ]] || fail "Invalid MiXeR replicate: $rep"
    file "${extracts//\{rep\}/$rep}"
  done
fi
check_only
if [[ "$MODE" != mixer ]]; then
  mkdir -p "$out/ldsc"
  munge "$fg" "$out/ldsc/FinnGen_R12" --N-col N --ignore FRQ,NCASE,NCONTROL
  # Historical GBMI LDSC derives per-variant N from cases and controls.
  munge "$gb" "$out/ldsc/GBMI" --N-col N --N-cas-col NCASE --N-con-col NCONTROL --ignore FRQ
  for gwas in FinnGen_R12 GBMI; do
    ldsc --h2 "$out/ldsc/$gwas.sumstats.gz" --out "$out/ldsc/$gwas.h2"
  done
  ldsc_rg "$out/ldsc/FinnGen_R12.sumstats.gz" "$out/ldsc/GBMI.sumstats.gz" "$out/ldsc/discovery_rg"
  "$PY" "$REPO/scripts/02_mixer_ldsc/ldsc_diagnostics.py" "$out/ldsc" "$out/S2_ldsc_diagnostics.tsv"
fi
if [[ "$MODE" != ldsc ]]; then
  mkdir -p "$out/mixer"
  if [[ "$mixer_pso" == *.gz ]]; then
    gzip -dc "$mixer_pso" > "$out/mixer/PSORIASIS.z"
    mixer_pso="$out/mixer/PSORIASIS.z"
  fi
  if [[ "$mixer_ipf" == *.gz ]]; then
    gzip -dc "$mixer_ipf" > "$out/mixer/IPF.z"
    mixer_ipf="$out/mixer/IPF.z"
  fi
  for rep in "${reps[@]}"; do
    extract="${extracts//\{rep\}/$rep}"
    options=(--bim-file "$bim" --ld-file "$ld" --lib "$mxlib" --extract "$extract" --threads "$THREADS" --seed 123)
    for trait in PSORIASIS IPF; do
      prefix="$out/mixer/${trait}_$rep"
      input_file="$mixer_pso"; if [[ "$trait" == IPF ]]; then input_file="$mixer_ipf"; fi
      "$mxpy" "$mxdir/precimed/mixer.py" fit1 "${options[@]}" --trait1-file "$input_file" \
        --fit-sequence diffevo-fast neldermead --kmax 20000 --power-curve --qq-plots --out "$prefix.fit1"
      "$mxpy" "$mxdir/precimed/mixer.py" test1 "${options[@]}" --trait1-file "$input_file" \
        --fit-sequence load inflation --kmax 100 --power-curve --qq-plots \
        --load-params-file "$prefix.fit1.json" --out "$prefix.test1"
    done
    pair=(--trait1-file "$mixer_pso" --trait2-file "$mixer_ipf")
    prefix="$out/mixer/PSORIASIS_vs_IPF_$rep"
    "$mxpy" "$mxdir/precimed/mixer.py" fit2 "${options[@]}" "${pair[@]}" \
      --fit-sequence diffevo-fast neldermead-fast brute1 brent1 --kmax 20000 \
      --trait1-params-file "$out/mixer/PSORIASIS_$rep.fit1.json" --trait2-params-file "$out/mixer/IPF_$rep.fit1.json" --out "$prefix.fit2"
    "$mxpy" "$mxdir/precimed/mixer.py" test2 "${options[@]}" "${pair[@]}" \
      --fit-sequence load inflation --kmax 100 --power-curve --qq-plots \
      --load-params-file "$prefix.fit2.json" --out "$prefix.test2"
  done
  rep_csv=$(IFS=,; printf '%s' "${reps[*]}")
  # MiXeR combine accepts an @ pattern and a comma-separated set of repeats.
  combine() {
    "$mxpy" "$mxdir/precimed/mixer_figures.py" combine --json "$out/mixer/$1_@.$2.json" \
      --rep2use "$rep_csv" --out "$out/mixer/$1.$3"
  }
  for trait in PSORIASIS IPF; do
    combine "$trait" fit1 fit
    combine "$trait" test1 test
  done
  combine PSORIASIS_vs_IPF fit2 fit
  combine PSORIASIS_vs_IPF test2 test
  "$PY" "$REPO/scripts/02_mixer_ldsc/summarize.py" "$out/mixer" "$out/S1_mixer_metrics.tsv"
fi
