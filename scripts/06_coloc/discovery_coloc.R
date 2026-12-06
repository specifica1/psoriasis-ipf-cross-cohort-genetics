suppressPackageStartupMessages({ library(data.table); library(BEDMatrix); library(coloc) })
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
ref <- fread(paste0(args[3],".bim"),col.names=c("CHR","SNP","CM","BP","A1","A2"))
ref[, col:=.I]
ref <- unique(ref[order(SNP,BP)],by="SNP")
ref <- ref[CHR==5L & between(BP,154600000L,155200000L)]
align <- function(path) {
  x <- fread(path,select=c("SNP","A1","A2","BETA","SE","PVAL","FRQ"))
  setnames(x,c("A1","A2"),c("EA","OA"))
  x <- unique(x[SNP %chin% ref$SNP & PVAL>0 & is.finite(FRQ) & FRQ>0 & FRQ<1][order(SNP,PVAL)],by="SNP")
  z <- merge(ref,x,by="SNP")
  z <- z[EA==A1 & OA==A2 | EA==A2 & OA==A1]
  z[EA==A2, ':='(BETA=-BETA,FRQ=1-FRQ)]
  z
}
pso <- align(args[1]); ipf <- align(args[2])
anchors <- fread(args[4])
direction <- rbindlist(lapply(list(FinnGen_R12=pso,GBMI=ipf),function(z) {
  y <- merge(anchors[,.(SNP,BP,EA=A1,OA=A2)],z[,.(SNP,BP,A1,A2,BETA,SE,PVAL,FRQ)],
             by=c("SNP","BP"),all.x=TRUE)
  y[, status:=fcase(is.na(A1),"not_observed",EA==A1 & OA==A2 | EA==A2 & OA==A1,"aligned",default="allele_mismatch")]
  y[status=="aligned" & EA==A2, ':='(BETA=-BETA,FRQ=1-FRQ)]
  y[status!="aligned", ':='(BETA=NA_real_,SE=NA_real_,PVAL=NA_real_,FRQ=NA_real_)]
  y[,.(SNP,BP,EA,OA,BETA,SE,PVAL,FRQ,status)]
}),idcol="GWAS")
fwrite(direction,file.path(args[5],"discovery_sentinels.tsv"),sep="\t")
snps <- sort(intersect(ipf$SNP,pso$SNP))
idx <- ref$col[match(snps,ref$SNP)]
stopifnot(length(snps)>=50L)
bed <- BEDMatrix(args[3])
genotypes <- as.matrix(bed[,idx,drop=FALSE])
is_variable <- apply(genotypes,2,function(x) length(unique(x[!is.na(x)]))>1L)
snps <- snps[is_variable]
stopifnot(length(snps)>=50L)
as_coloc <- function(z) {
  z <- z[match(snps,SNP)]
  list(snp=z$SNP, beta=z$BETA, varbeta=z$SE^2, type="cc")
}
grid <- c(1e-6,5e-6,1e-5,5e-5,1e-4)
priors <- lapply(grid,function(p12) coloc.abf(as_coloc(ipf),as_coloc(pso),p1=1e-4,p2=1e-4,p12=p12))
post <- rbindlist(lapply(seq_along(priors),function(i) {
  s <- priors[[i]]$summary
  stopifnot(s[["nsnps"]]==length(snps),abs(sum(s[-1])-1)<1e-8)
  cbind(data.table(dataset1="GBMI",dataset2="FinnGen_R12",p12=grid[i]),as.data.table(as.list(s)))
}))
fwrite(post,file.path(args[5],"discovery_coloc_priors.tsv"),sep="\t")
variants <- as.data.table(priors[[3L]]$results)
setorder(variants,-SNP.PP.H4)
fwrite(variants,file.path(args[5],"discovery_coloc_variants.tsv"),sep="\t")
