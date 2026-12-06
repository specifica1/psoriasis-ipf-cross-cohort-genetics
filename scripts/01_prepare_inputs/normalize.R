suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
cohort <- args[1L]
meta <- fread(args[4L])[dataset == cohort]
stopifnot(nrow(meta) == 1L)
x <- fread(args[2L], na.strings = c("NA", "", ".", "NaN"))
original_n <- nrow(x)
lookup <- tolower(names(x))
column <- function(keys, required = TRUE) {
  hits <- match(tolower(keys), lookup)
  hits <- hits[!is.na(hits)]
  if (length(hits)) return(x[[hits[1L]]])
  if (required) stop("Missing column. Expected one of: ", paste(keys, collapse = ", "))
  rep(NA, nrow(x))
}
ncase <- as.numeric(column(c("NCASE", "N_case"), FALSE))
ncontrol <- as.numeric(column(c("NCONTROL", "N_ctrl"), FALSE))
ncase[!is.finite(ncase)] <- meta$cases
ncontrol[!is.finite(ncontrol)] <- meta$controls
n <- as.numeric(column(c("N", "sample_size", "n_total"), FALSE))
n[!is.finite(n)] <- (ncase + ncontrol)[!is.finite(n)]
a <- data.table(
  SNP = as.character(column(c("SNP", "rs_id", "rsid", "rsids", "variant_id"), FALSE)),
  CHR = as.integer(sub("^chr", "", as.character(column(c("CHR", "#chrom", "chromosome"))), ignore.case = TRUE)),
  BP = as.integer(column(c("BP", "pos", "base_pair_location", "position"))),
  A1 = toupper(as.character(column(c("A1", "effect_allele", "alt")))),
  A2 = toupper(as.character(column(c("A2", "other_allele", "ref")))),
  N = n, NCASE = ncase, NCONTROL = ncontrol,
  BETA = as.numeric(column(c("BETA", "effect"))),
  SE = as.numeric(column(c("SE", "sebeta", "standard_error"))),
  PVAL = as.numeric(column(c("PVAL", "p_value", "P"))),
  FRQ = as.numeric(column(c("FRQ", "eaf", "effect_allele_frequency", "af_alt"), FALSE))
)
rm(x)
# Keep records without rsID for coordinate-based regional recovery.
a <- a[between(CHR, 1L, 22L) & BP > 0 & is.finite(BETA) &
       is.finite(SE) & SE > 0 & is.finite(PVAL) & between(PVAL, 0, 1) &
       !is.na(A1) & !is.na(A2) & A1 != A2 & (is.na(FRQ) | between(FRQ, 0.01, 0.99))]
a[, Z := BETA / SE]
stopifnot(nrow(a) > 0L)
prefix <- file.path(args[3L], cohort)
fwrite(a, paste0(prefix, ".tsv.gz"), sep = "\t", na = "NA")
outside <- a[!(CHR == 6L & between(BP, 25000000L, 35000000L))]
fwrite(outside, paste0(prefix, ".no_mhc.tsv.gz"), sep = "\t", na = "NA")
fwrite(data.table(cohort, input_build = meta$input_build, cases = meta$cases, controls = meta$controls,
                 input_rows = original_n, qc_rows = nrow(a), no_mhc_rows = nrow(outside),
                 missing_frequency = sum(is.na(a$FRQ)), missing_identifier = sum(is.na(a$SNP) | a$SNP == "")),
       paste0(prefix, ".qc.tsv"), sep = "\t")
