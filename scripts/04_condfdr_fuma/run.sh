#!/usr/bin/env bash
source "$(dirname "${BASH_SOURCE[0]}")/../common.sh"
init 'Usage: run.sh [--check] CONFIG [prepare|fit|export-fuma|import-fuma|all]' "$@"
case "$MODE" in all|prepare|fit|export-fuma|import-fuma) ;; *) fail "Unknown mode: $MODE";; esac
here="$REPO/scripts/04_condfdr_fuma"; out="$WORK/04"
if [[ "$MODE" != import-fuma ]]; then ref=$(input PLEIOFDR_REF_INFO); fi
labels=(condfdr_PSO_IPF condfdr_IPF_PSO conjfdr_PSO_IPF)
if [[ "$MODE" == all || "$MODE" == prepare ]]; then
  # Apply the study's exclusion windows once inside pleioFDR.
  fg="$WORK/01/FinnGen_R12.tsv.gz"; gb="$WORK/01/GBMI.tsv.gz"
  file "$fg"; file "$gb"; tool "$PY"
fi
if [[ "$MODE" == all || "$MODE" == fit ]]; then
  engine=$(path PLEIOFDR_DIR); file "$engine/runme.m"
  refmat=$(input PLEIOFDR_REF_MAT)
  matlab=${MATLAB:-matlab}; tool "$matlab"
  if [[ "$MODE" == fit ]]; then file "$out/traits/PSORIASIS.mat"; file "$out/traits/IPF.mat"; fi
fi
if [[ "$MODE" == all || "$MODE" == export-fuma ]]; then tool "$PY"; fi
if [[ "$MODE" == export-fuma ]]; then
  for label in "${labels[@]}"; do file "$out/$label/result.mat"; done
fi
if [[ "$MODE" == import-fuma ]]; then
  tool "$RS"; tool gzip; exports=$(path FUMA_EXPORTS)
  for label in "${labels[@]}"; do
    file "$exports/$label/GenomicRiskLoci.txt"; file "$exports/$label/leadSNPs.txt"; file "$exports/$label/snps.txt"
    file "$exports/$label/params.config"
  done
  fg=$(input FINNGEN_GWAS); gb=$(input GBMI_GWAS); chain=$(input REFERENCE_CHAIN)
fi
check_only
mkdir -p "$out"
if [[ "$MODE" == all || "$MODE" == prepare ]]; then
  mkdir -p "$out/traits"
  "$PY" "$here/pleio_inputs.py" prepare "$ref" "$out/traits" "$fg" "$gb"
fi
if [[ "$MODE" == all || "$MODE" == fit ]]; then
  for label in "${labels[@]}"; do
    stat=${label%%_*}; trait=PSORIASIS; other=IPF; threshold=0.01
    if [[ "$label" == condfdr_IPF_PSO ]]; then trait=IPF; other=PSORIASIS; fi
    if [[ "$stat" == conjfdr ]]; then threshold=0.05; fi
    job="$out/$label"; mkdir -p "$job"
    cat > "$job/config.txt" <<EOF
reffile=$refmat
traitfolder=$out/traits
traitfile1=$trait.mat
traitname1=$trait
traitfiles={'$other.mat'}
traitnames={'$other'}
outputdir=$job
stattype=$stat
fdrthresh=$threshold
randprune=true
randprune_n=400
reset_pruneidx=true
randprune_repeats=default
pthresh=1
perform_gc=true
use_standard_gc=false
randprune_gc=true
exclude_chr_pos=[6 25119106 33854733; 8 7200000 12500000]
exclude_from_discovery=true
mafthresh=0.005
exclude_ambiguous_snps=true
onscreen=false
dummy_zscore=false
manh_plot=false
exit_matlab_upon_completion=false
EOF
    # Supply reference columns before runme so the upstream driver and MATLAB
    # use the standard single-argument table conversion interface.
    PLEIO_DIR="$engine" PLEIO_CONFIG="$job/config.txt" PLEIO_REF_INFO="$ref" "$matlab" -batch \
      "cd(getenv('PLEIO_DIR')); T=readtable(getenv('PLEIO_REF_INFO'),'Delimiter',char(9),'FileType','text'); snpidlist=cellstr(string(T.SNP)); A1vec=cellstr(string(T.A1)); A2vec=cellstr(string(T.A2)); clear T; config=getenv('PLEIO_CONFIG'); runme" \
      > "$job/matlab.log" 2>&1
  done
fi
if [[ "$MODE" == all || "$MODE" == export-fuma ]]; then
  mkdir -p "$out/fuma"
  for label in "${labels[@]}"; do
    threshold=0.01; if [[ "$label" == conjfdr_* ]]; then threshold=0.05; fi
    "$PY" "$here/pleio_inputs.py" export "$ref" "$out/$label" "$out/fuma/$label" "$threshold" "$REPO/config/datasets.tsv"
  done
  printf 'FUMA inputs are in %s. Submit through SNP2GENE and run import-fuma after obtaining the three exports.\n' "$out/fuma"
fi
if [[ "$MODE" == import-fuma ]]; then
  "$RS" --vanilla "$here/import_fuma.R" "$exports" "$fg" "$gb" "$out" "$chain"
fi
