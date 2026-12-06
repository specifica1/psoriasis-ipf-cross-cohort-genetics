suppressPackageStartupMessages({
  library(data.table)
  library(LAVA)
})
setDTthreads(4)
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
data_dir <- results_dir <- args[1]
loci_file <- args[2]
result <- function(file) file.path(results_dir, file)
cat("LAVA", as.character(packageVersion("LAVA")),
    R.version.string, "\n")
rg_log <- readLines(result("ldsc_replication.log"))
extract_pair <- function(section, label) {
  values <- grep(paste0("^", label, ": "), section, value = TRUE)
  stopifnot(length(values) == 1L)
  as.numeric(strsplit(gsub("[()]", "", sub(".*: ", "", values)), " +")[[1]])
}
sections <- match(c("Heritability of phenotype 1", "Heritability of phenotype 2/2",
                    "Genetic Covariance", "Genetic Correlation",
                    "Summary of Genetic Correlation Results"), rg_log)
stopifnot(!anyNA(sections))
pso_log <- rg_log[(sections[1]+1):(sections[2]-1)]
ipf_log <- rg_log[(sections[2]+1):(sections[3]-1)]
cov_log <- rg_log[(sections[3]+1):(sections[4]-1)]
corr_log <- rg_log[(sections[4]+1):(sections[5]-1)]
pso_h2 <- extract_pair(pso_log, "Total Observed scale h2")
ipf_h2 <- extract_pair(ipf_log, "Total Observed scale h2")
int_pso <- extract_pair(pso_log,"Intercept")
int_ipf <- extract_pair(ipf_log,"Intercept")
int_cross <- extract_pair(cov_log,"Intercept")
covariance <- extract_pair(cov_log, "Total Observed scale gencov")
rgest <- extract_pair(corr_log, "Genetic Correlation")
n_common_line <- tail(grep("SNPs with valid alleles", rg_log, value=TRUE),1)
n_common <- as.integer(sub(" SNPs with valid alleles.*","",n_common_line))
stopifnot(length(n_common) == 1L, is.finite(n_common), is.finite(rgest[1]),
          all(is.finite(c(int_pso[1],int_ipf[1],int_cross[1]))))
phenotypes <- c("PSO", "IPF")
overlap <- matrix(c(int_pso[1],int_cross[1],int_cross[1],int_ipf[1]), 2,
                  dimnames=list(phenotypes,phenotypes))
stopifnot(min(eigen(overlap, symmetric=TRUE, only.values=TRUE)$values) > 0)
sampling <- cov2cor(overlap)
fwrite(data.table(n_snps=n_common, rg=rgest[1], SE=rgest[2],
                  CI_lower=rgest[1] - qnorm(0.975)*rgest[2],
                  CI_upper=rgest[1] + qnorm(0.975)*rgest[2],
                  z=extract_pair(corr_log,"Z-score"), P=extract_pair(corr_log,"P"),
                  h2_PSO=pso_h2[1], h2_PSO_SE=pso_h2[2],
                  h2_IPF=ipf_h2[1], h2_IPF_SE=ipf_h2[2],
                  mean_chi_square_PSO=extract_pair(pso_log,"Mean Chi\\^2"),
                  mean_chi_square_IPF=extract_pair(ipf_log,"Mean Chi\\^2"),
                  covariance=covariance[1], covariance_SE=covariance[2],
                  PSO_intercept=int_pso[1], PSO_intercept_SE=int_pso[2],
                  IPF_intercept=int_ipf[1], IPF_intercept_SE=int_ipf[2],
                  cross_trait_intercept=int_cross[1], cross_trait_intercept_SE=int_cross[2],
                  cross_trait_intercept_P=2*pnorm(-abs(int_cross[1]/int_cross[2])),
                  sampling_correlation=sampling[1,2]), result("ldsc_rg.tsv"), sep="\t")
write.table(sampling, result("lava_sampling_correlation.tsv"), sep="\t", quote=FALSE)
input <- process.input(file.path(data_dir, "lava_input_info.tsv"), result("lava_sampling_correlation.tsv"),
                       file.path(data_dir,"lava_1000G_EUR_four_loci"), phenos=phenotypes)
loci <- read.loci(loci_file)
stopifnot(nrow(loci) == 4L)
univ_discovery_alpha <- 0.05/2495
univ_nominal_alpha <- 0.05
bivar_alpha <- 0.05/nrow(loci)
set.seed(20261129)
local_rows <- vector("list",nrow(loci))
diagnostic_rows <- vector("list",nrow(loci))
for (i in seq_len(nrow(loci))) {
  item <- loci[i,]
  cat("LAVA locus",item$LOC,"\n")
  panel <- input$reference$snp.info
  panel <- panel[panel$CHR==item$CHR & panel$POS>=item$START & panel$POS<=item$STOP,]
  shared <- sum(panel$SNP %in% input$analysis.snps)
  locus <- if (shared >= 2L) process.locus(item, input, drop.failed=FALSE) else NULL
  out <- as.data.table(item)
  diagnostic <- data.table(LOC=item$LOC, CHR=item$CHR, START=item$START, STOP=item$STOP,
                           fit_status="Unavailable: LD or local variance", rho=NA_real_,
                           CI_lower=NA_real_, CI_upper=NA_real_, P=NA_real_)
  out[, ':='(N_snps=shared, PCs=NA_integer_, PSO_mean_N=NA_real_, IPF_mean_N=NA_real_,
             PSO_h2_obs=NA_real_, IPF_h2_obs=NA_real_, PSO_univ_P=NA_real_, IPF_univ_P=NA_real_,
             both_pass_discovery_univ=NA, both_pass_nominal_univ=NA,
             local_rg=NA_real_, CI_lower=NA_real_, CI_upper=NA_real_, bivar_P=NA_real_,
             Bonferroni_P=NA_real_, direction_matches_discovery=NA,
             status=if (shared < 2L) "insufficient_shared_SNPs" else "LD_model_unavailable")]
  if (!is.null(locus)) {
    uv <- run.univ(locus)
    stopifnot(identical(as.character(uv$phen),phenotypes))
    pass_discovery <- all(is.finite(uv$p) & uv$p < univ_discovery_alpha)
    pass_nominal <- all(is.finite(uv$p) & uv$p < univ_nominal_alpha)
    out[, ':='(N_snps=locus$n.snps, PCs=locus$K, PSO_mean_N=locus$N[["PSO"]],
               IPF_mean_N=locus$N[["IPF"]], PSO_h2_obs=uv$h2.obs[1], IPF_h2_obs=uv$h2.obs[2],
               PSO_univ_P=uv$p[1], IPF_univ_P=uv$p[2], both_pass_discovery_univ=pass_discovery,
               both_pass_nominal_univ=pass_nominal, status="insufficient_local_h2")]
    if (!any(locus$failed)) {
      bivar <- run.bivar(locus, phenos=phenotypes)
      diagnostic[, ':='(fit_status=if (!is.finite(bivar$rho)) "Filtered by LAVA (unstable)"
                                   else if (pass_nominal) "Both traits pass nominal local h2"
                                   else "Exploratory only: local heritability criteria not met",
                         rho=bivar$rho, CI_lower=bivar$rho.lower, CI_upper=bivar$rho.upper, P=bivar$p)]
    }
    if (pass_nominal && !any(locus$failed)) {
      out[, ':='(local_rg=bivar$rho, CI_lower=bivar$rho.lower, CI_upper=bivar$rho.upper,
                 bivar_P=bivar$p, Bonferroni_P=pmin(bivar$p*nrow(loci), 1),
                 direction_matches_discovery=sign(bivar$rho) == sign(discovery_rg),
                 status=if (!is.finite(bivar$p)) "unstable_bivariate_estimate"
                        else if (!pass_discovery) "estimated_with_nominal_univariate_support"
                        else if (bivar$p < bivar_alpha && sign(bivar$rho) == sign(discovery_rg))
                          "same_direction_and_Bonferroni_significant"
                        else "estimated_with_discovery_univariate_support")]
    }
  }
  local_rows[[i]] <- out
  diagnostic_rows[[i]] <- diagnostic
}
local <- rbindlist(local_rows)
fwrite(local, result("lava_four_loci.tsv"), sep="\t", na="NA")
fwrite(rbindlist(diagnostic_rows), result("lava_bivar_diagnostics.tsv"), sep="\t", na="NA")

