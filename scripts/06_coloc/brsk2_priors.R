suppressPackageStartupMessages({ library(data.table); library(coloc) })
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
t <- fread(args[2])
grid <- c(1e-6,5e-6,1e-5,5e-5,1e-4)
results <- lapply(seq_len(nrow(t)), function(i) {
  item <- t[i]
  label <- paste(item$trait,item$tissue,sep="__")
  x <- fread(file.path(args[1],"details",paste0(label,"__BRSK2_coloc_detail.tsv")))
  snps <- make.unique(x$snp)
  gw <- list(snp=snps,beta=x$beta,varbeta=x$se^2,type="cc")
  eq <- list(snp=snps,beta=x$eqtl_beta,varbeta=x$eqtl_se^2,type="quant",sdY=1)
  rbindlist(lapply(grid,function(p12) {
    values <- coloc.abf(gw,eq,p1=1e-4,p2=1e-4,p12=p12)$summary
    stopifnot(values[["nsnps"]]==length(snps),abs(sum(values[-1])-1)<1e-8)
    cbind(item,data.table(p12=p12),as.data.table(as.list(values)))
  }))
})
fwrite(rbindlist(results),file.path(args[1],"BRSK2_coloc_abf_priors.tsv"),sep="\t")
