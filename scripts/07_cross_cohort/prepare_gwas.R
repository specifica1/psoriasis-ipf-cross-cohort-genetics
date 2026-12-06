suppressPackageStartupMessages(library(data.table))
setDTthreads(6)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 7L)
ld_dir <- args[1]
hm3_file <- args[2]
chain <- args[3]
code_dir <- args[4]
data_out <- results_out <- args[5]
files <- c(PSO=args[6], IPF=args[7])
save_table <- function(x, file, where = results_out, na = "NA") {
  fwrite(x, file.path(where, file), sep = "\t", na = na)
}
bases <- c("A", "C", "G", "T")
comp <- c(A = "T", C = "G", G = "C", T = "A")
loci <- fread(file.path(code_dir, "four_lava_loci.tsv"))
coloc_start <- 154300000L
coloc_stop <- 155500000L
study_sizes <- data.table(phenotype=c("PSO","IPF"), cases=c(15967L,5159L), controls=c(28194L,27459L))
study_sizes[, ':='(N=cases+controls, N_eff=4/(1/cases + 1/controls))]
fwrite(study_sizes, file.path(results_out, "sample_sizes.tsv"), sep = "\t", quote = FALSE)

count_by_locus <- function(x) {
  vapply(seq_len(nrow(loci)), function(i) {
    sum(x$CHR == loci$CHR[i] & between(x$BP, loci$START[i], loci$STOP[i]), na.rm = TRUE)
  }, integer(1))
}

lift_to_grch37 <- function(x) {
  chain_file <- tempfile(fileext = ".chain")
  on.exit(unlink(chain_file))
  stopifnot(system2("gzip", c("-cd",shQuote(chain)), stdout=chain_file) == 0L)
  chain <- rtracklayer::import.chain(chain_file)
  intervals <- GenomicRanges::GRanges(paste0("chr",x$CHR), IRanges::IRanges(start=x$BP,width=1L), strand="+")
  lifted <- rtracklayer::liftOver(intervals,chain)
  unique_match <- lengths(lifted) == 1L
  mapped <- unlist(lifted[unique_match], use.names=FALSE)
  mapped_chr <- match(as.character(GenomeInfoDb::seqnames(mapped)), paste0("chr", 1:22))
  autosomal <- !is.na(mapped_chr)
  x <- x[unique_match][autosomal]
  mapped <- mapped[autosomal]
  reverse <- as.character(BiocGenerics::strand(mapped)) == "-"
  x[, ':='(CHR = mapped_chr[autosomal], BP = BiocGenerics::start(mapped))]
  x[reverse, ':='(EA = chartr("ACGT","TGCA",EA), OA = chartr("ACGT","TGCA",OA))]
  x
}

read_source <- function(file, is_psoriasis) {
  columns <- c("chromosome", "base_pair_location", "effect_allele",
               "other_allele", "beta", "standard_error", "p_value",
               if (!is_psoriasis) "effect_allele_frequency")
  x <- fread(file, select=columns)
  setnames(x, columns[1:7], c("CHR", "BP", "EA", "OA", "BETA", "SE", "P"))
  x[, ':='(CHR=as.integer(CHR), P=as.numeric(P), EA=toupper(EA), OA=toupper(OA))]
  n_raw <- nrow(x)
  x <- x[between(CHR, 1L, 22L) & BP > 0L & EA %in% bases & OA %in% bases & EA != OA &
         is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P) & between(P, 0, 1)]
  n_valid <- nrow(x)
  if (!is_psoriasis) x <- lift_to_grch37(x)
  n_mapped <- nrow(x)
  coverage_snv <- count_by_locus(x)
  x <- x[!duplicated(x, by = c("CHR", "BP")) & !duplicated(x, by = c("CHR", "BP"), fromLast = TRUE)]
  n_unique <- nrow(x)
  x <- x[!((EA == "A" & OA == "T") | (EA == "T" & OA == "A") |
           (EA == "C" & OA == "G") | (EA == "G" & OA == "C"))]
  n_nonpal <- nrow(x)
  if (is_psoriasis) {
    x[, EAF := NA_real_]
  } else {
    setnames(x, "effect_allele_frequency", "EAF")
    x <- x[is.finite(EAF) & between(EAF, 0.01, 0.99)]
  }
  x[, Z := fifelse(P > 0, sign(BETA) * qnorm(log(P) - log(2), lower.tail = FALSE, log.p = TRUE),
                   BETA / SE)]
  attr(x, "qc") <- data.table(stage = c("raw", "valid_autosomal_snv", "autosomal_snv_mapped_GRCh37", "unique_position",
                                     "non_palindromic", "study_qc"),
                             n = c(n_raw, n_valid, n_mapped, n_unique, n_nonpal, nrow(x)))
  attr(x, "coverage_snv") <- coverage_snv
  setkey(x, CHR, BP)
  x
}

align_to <- function(x, anchor, allow_complement) {
  y <- merge(anchor, x, by = c("CHR", "BP"), sort = FALSE)
  match_same <- y$EA == y$A1 & y$OA == y$A2
  match_swap <- y$EA == y$A2 & y$OA == y$A1
  same <- match_same
  swap <- match_swap
  if (allow_complement) {
    same <- same | (comp[y$EA] == y$A1 & comp[y$OA] == y$A2)
    swap <- swap | (comp[y$EA] == y$A2 & comp[y$OA] == y$A1)
  }
  y[, orientation := fifelse(match_same, "same", fifelse(match_swap, "swap",
                     fifelse(same, "strand", fifelse(swap, "strand_swap", NA_character_))))]
  y[swap, ':='(BETA = -BETA, Z = -Z, EAF = 1 - EAF)]
  y[!is.na(orientation)]
}

scores <- rbindlist(lapply(1:22, function(chr) {
  fread(cmd = paste("gzip -cd", shQuote(paste0(ld_dir, chr, ".l2.ldscore.gz"))),
        select = c("CHR", "SNP", "BP", "MAF"))
}))
hm3_alleles <- fread(hm3_file)
stopifnot(!anyDuplicated(hm3_alleles$SNP))
hm3 <- merge(scores, hm3_alleles, by = "SNP", sort = FALSE)[
  !(CHR == 6L & between(BP, 25000000L, 35000000L)) & MAF >= 0.01 &
    A1 %in% bases & A2 %in% bases]
hm3 <- hm3[!duplicated(hm3, by = c("CHR","BP")) &
             !duplicated(hm3, by = c("CHR","BP"), fromLast = TRUE)]
stopifnot(!anyDuplicated(hm3$SNP))
lava_ref <- fread(file.path(data_out,"lava_1000G_EUR_four_loci.tsv"))
coloc_ref <- fread(file.path(data_out,"five_q33_reference.tsv"))
coverage <- list()
qc <- list()
for (trait in names(files)) {
  x <- read_source(files[[trait]], trait == "PSO")
  study <- study_sizes[phenotype == trait]
  qc[[trait]] <- attr(x, "qc")
  global <- align_to(x, hm3, TRUE)
  local <- align_to(x, lava_ref, TRUE)
  regional <- x[CHR == 5L & between(BP, coloc_start, coloc_stop)]
  regional_common <- align_to(regional, coloc_ref, TRUE)
  stopifnot(nrow(global) > 200000, !anyDuplicated(global$SNP), !anyDuplicated(local$SNP))
  save_table(global[, .(SNP, A1, A2, BETA, PVAL = pmax(P, 1e-300))],
             paste0(trait, ".ldsc_input.tsv.gz"), data_out)
  save_table(local[, .(SNP, A1, A2, N = study$N, Z)], paste0(trait, ".lava.tsv"), data_out)
  coverage[[trait]] <- data.table(
    trait = trait, loci[, .(LOC, CHR, START, STOP)], source_biallelic_snv = attr(x, "coverage_snv"),
    post_gwas_qc = count_by_locus(x), panel_aligned = count_by_locus(local))
  qc[[trait]] <- rbind(qc[[trait]], data.table(
    stage = c("LDSC_HM3_aligned_before_munge", "four_LAVA_loci_aligned_to_reference", "coloc_window_study_qc", "coloc_window_EUR_MAF_aligned"),
    n = c(nrow(global), nrow(local), nrow(regional), nrow(regional_common))))
  rm(x, global, local, regional, regional_common)
  invisible(gc())
}
save_table(rbindlist(qc, idcol = "trait"), "gwas_variant_qc.tsv")
save_table(rbindlist(coverage), "lava_coverage.tsv")
save_table(study_sizes[, .(phenotype, cases, controls, filename=file.path(data_out, paste0(phenotype,".lava.tsv")))],
           "lava_input_info.tsv", data_out)
