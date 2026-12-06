suppressPackageStartupMessages({ library(data.table); library(LAVA) })
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 7L)
out <- args[1]; rg_log <- args[2]; files <- args[3:4]; loci_file <- args[5]
meta <- fread(args[6]); cores <- as.integer(args[7])
phenos <- c("PSORIASIS", "IPF")
reference <- file.path(out, "reference")
bim <- fread(paste0(reference, ".bim"), select=2L)[[1]]
stopifnot(!anyDuplicated(bim))
gwas <- character(2L)
for (i in seq_along(files)) {
  x <- fread(files[i], select=c("SNP", "A1", "A2", "N", "Z"))
  x <- unique(x[SNP %chin% bim], by="SNP")
  stopifnot(nrow(x) > 0L)
  gwas[i] <- file.path(out, paste0(phenos[i], ".tsv"))
  fwrite(x, gwas[i], sep="\t")
}
info <- file.path(out, "lava_info.tsv")
cohorts <- meta[match(c("FinnGen_R12", "GBMI"), dataset)]
fwrite(data.table(phenotype=phenos, cases=cohorts$cases, controls=cohorts$controls,
                  filename=gwas), info, sep="\t")
lines <- grep("^Intercept:", readLines(rg_log), value=TRUE)
intercepts <- as.numeric(sub("^Intercept: ([^ ]+).*", "\\1", lines))
stopifnot(length(intercepts) == 3L, all(is.finite(intercepts)))
sigma <- matrix(intercepts[c(1, 3, 3, 2)], 2L, dimnames=list(phenos, phenos))
stopifnot(min(eigen(sigma, symmetric=TRUE, only.values=TRUE)$values) > 0)
corrected <- cov2cor(sigma)
legacy <- matrix(c(1, .222, .222, 1), 2L, dimnames=list(phenos, phenos))
overlap <- file.path(out, "corrected_sampling_correlation.tsv")
write.table(corrected, overlap, sep="\t", quote=FALSE)
write.table(legacy, file.path(out, "archived_sampling_correlation.tsv"), sep="\t", quote=FALSE)
input <- process.input(info, overlap, reference, phenos=phenos)
loci <- read.loci(loci_file)
stopifnot(nrow(loci) == 136L)
use_legacy <- function(locus) {
  temp <- list2env(as.list(locus))
  s <- sqrt(diag(locus$sigma))
  temp$sigma <- outer(s,s)*legacy[phenos,phenos]
  temp$omega <- (crossprod(temp$delta)/temp$K - temp$sigma)*temp$nref.scale
  temp$omega.cor <- cov2cor(temp$omega)
  temp
}
evaluate <- function(i) {
  item <- loci[i,]
  loc <- process.locus(item, input)
  if (is.null(loc) || length(loc$phenos) != 2L)
    return(cbind(as.data.table(item), data.table(status="unavailable")))
  u <- as.data.table(run.univ(loc))
  pick <- function(fit) as.data.table(fit)[, .(rho,rho.lower,rho.upper,p)]
  set.seed(20261129L + item$LOC)
  b <- pick(run.bivar(loc, phenos=phenos))
  legacy_b <- pick(run.bivar(use_legacy(loc), phenos=phenos))
  setnames(legacy_b, names(legacy_b), paste0("legacy_", names(legacy_b)))
  cbind(data.table(item,n_snps=loc$n.snps,n_pcs=loc$K,
                   PSO_h2=u[phen=="PSORIASIS",h2.obs],PSO_p=u[phen=="PSORIASIS",p],
                   IPF_h2=u[phen=="IPF",h2.obs],IPF_p=u[phen=="IPF",p],
                   status="computed"), b, legacy_b)
}
setDTthreads(1L)
workers <- if (.Platform$OS.type == "windows") 1L else cores
models <- parallel::mclapply(seq_len(nrow(loci)), evaluate, mc.cores=workers, mc.preschedule=FALSE)
stopifnot(!any(vapply(models, inherits, logical(1), "try-error")))
table <- rbindlist(models, fill=TRUE)
table[, in_MHC:=CHR == 6L & START <= 35000000 & STOP >= 25000000]
table[, P_bonf_136:=pmin(p*136, 1)]
table[, P_bonf_126:=ifelse(in_MHC, NA_real_, pmin(p*126, 1))]
fwrite(table, file.path(out,"LAVA_136_corrected_all.tsv"), sep="\t", na="NA")
selected <- fread(file.path(dirname(loci_file),"four_lava_loci.tsv"))$LOC
fwrite(table[match(selected,LOC)],file.path(out,"Table1_LAVA_selected_loci.tsv"),sep="\t",na="NA")
