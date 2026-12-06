suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})
setDTthreads(2L)
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 8L)
out <- args[1]; panel <- args[2]; chain_path <- args[3]; anchors <- args[4]
low <- 154600000L
high <- 155200000L
ref <- fread(panel)[CHR==5L & between(BP,low,high)]
stopifnot(!anyDuplicated(ref$BP), all(ref$MAF_REF>=0.01))
anchor <- fread(anchors)
complement <- c(A="T", C="G", G="C", T="A")

slice_chr5 <- function(file, start, stop) {
  x <- fread(file, select=c("SNP","CHR","BP","A1","A2","BETA","SE","PVAL","FRQ"))
  x[CHR == 5L & between(BP,start,stop)]
}

qc <- function(x, has_eaf) {
  x[, ':='(EA=toupper(EA), OA=toupper(OA), P=as.numeric(P))]
  x <- x[EA %in% names(complement) & OA %in% names(complement) &
           EA!=OA & unname(complement[EA])!=OA & is.finite(BETA) &
           is.finite(SE) & SE>0 & is.finite(P) & between(P,0,1)]
  if (has_eaf) x <- x[is.finite(EAF) & between(EAF,0.01,0.99)]
  x
}

align_to_ref <- function(x, by) {
  y <- merge(ref,x,by=by,sort=FALSE)
  same <- y$EA==y$A1 & y$OA==y$A2
  swap <- y$EA==y$A2 & y$OA==y$A1
  strand <- complement[y$EA]==y$A1 & complement[y$OA]==y$A2
  strand_swap <- complement[y$EA]==y$A2 & complement[y$OA]==y$A1
  y[, orientation:=fifelse(same,"same",fifelse(swap,"swap",fifelse(strand,"strand",
                                                fifelse(strand_swap,"strand_swap",NA_character_))))]
  y[(swap|strand_swap), ':='(BETA=-BETA,EAF=1-EAF)]
  y <- y[!is.na(orientation)]
  y <- y[!duplicated(y,by="BP") & !duplicated(y,by="BP",fromLast=TRUE)]
  y[, .(CHR,BP,SNP,A1,A2,MAF_REF,BETA,SE,P,EAF,orientation)]
}

reproject_discovery <- function(file) {
  x <- slice_chr5(file,154600000L,156200000L)
  x <- x[, .(SNP,EA=A1,OA=A2,BETA,SE,P=PVAL,EAF=FRQ)]
  align_to_ref(qc(x,TRUE),"SNP")
}

read_external <- function(file, is_chin) {
  x <- if (is_chin) slice_chr5(file,154600000L,156200000L) else slice_chr5(file,low,high)
  x <- x[, .(CHR,BP,EA=A1,OA=A2,BETA,SE,P=PVAL,EAF=if (is_chin) FRQ else NA_real_)]
  x <- qc(x,is_chin)
  if (is_chin) {
    chain_file <- tempfile(fileext=".chain")
    on.exit(unlink(chain_file))
    stopifnot(system2("gzip",c("-cd",shQuote(chain_path)),stdout=chain_file)==0L)
    chain <- rtracklayer::import.chain(chain_file)
    loci <- GenomicRanges::GRanges("chr5",IRanges::IRanges(x$BP,width=1L),strand="+")
    lifted <- rtracklayer::liftOver(loci,chain)
    one <- lengths(lifted)==1L
    x <- x[one]
    mapped <- unlist(lifted[one],use.names=FALSE)
    chr5 <- as.character(GenomeInfoDb::seqnames(mapped))=="chr5"
    x <- x[chr5]
    mapped <- mapped[chr5]
    x[, BP:=BiocGenerics::start(mapped)]
    reverse <- as.character(BiocGenerics::strand(mapped))=="-"
    x[reverse, ':='(EA=chartr("ACGT","TGCA",EA),OA=chartr("ACGT","TGCA",OA))]
  }
  x <- x[!duplicated(x,by="BP") & !duplicated(x,by="BP",fromLast=TRUE)]
  align_to_ref(x,c("CHR","BP"))
}

profiles <- list(
  FinnGen_R12=reproject_discovery(args[5]),
  GBMI=reproject_discovery(args[6]),
  Stuart=read_external(args[7],FALSE),
  Chin=read_external(args[8],TRUE)
)
stopifnot(all(lengths(lapply(profiles,function(x) x$BP))>100L))
for (name in names(profiles)) {
  x <- profiles[[name]]
  x[, VARIANT:=paste(CHR,BP,paste0(pmin(A1,A2),pmax(A1,A2)),sep=":")]
  profiles[[name]] <- x
}
fwrite(rbindlist(profiles,idcol="GWAS"),file.path(out,"regional_input.tsv"),sep="\t",na="NA")

pairs <- data.table(pair=c("discovery","A","B","replication"),
                    psoriasis=c("FinnGen_R12","FinnGen_R12","Stuart","Stuart"),
                    IPF=c("GBMI","Chin","GBMI","Chin"))
common <- Reduce(intersect,lapply(profiles,function(x)x$VARIANT))
make_input <- function(x, variants) {
  y <- x[match(variants,VARIANT)]
  list(beta=y$BETA,varbeta=y$SE^2,snp=y$VARIANT,position=y$BP,type="cc")
}
fits <- lapply(seq_len(nrow(pairs)),function(i) {
  meta <- pairs[i]
  pso <- profiles[[meta$psoriasis]]
  ipf <- profiles[[meta$IPF]]
  pairwise <- intersect(pso$VARIANT,ipf$VARIANT)
  regions <- list(pairwise=pairwise,common_4_GWAS=common)
  rbindlist(lapply(names(regions),function(key) {
    snps <- regions[[key]]
    stopifnot(length(snps)>100L)
    p1 <- make_input(pso,snps)
    p2 <- make_input(ipf,snps)
    rbindlist(lapply(c(1e-6,5e-6,1e-5,5e-5,1e-4), function(p12) {
    fit <- coloc.abf(p1,p2,p1=1e-4,p2=1e-4,p12=p12)
    s <- fit$summary
    stopifnot(s[["nsnps"]]==length(snps),abs(sum(s[-1])-1)<1e-8)
    cbind(meta,data.table(snp_set=key,CHR=5L,START=low,STOP=high,p12=p12,
                n_PSO=nrow(pso),n_IPF=nrow(ipf),
                min_P_PSO=min(pso[VARIANT %in% snps]$P),
                min_P_IPF=min(ipf[VARIANT %in% snps]$P)),
          as.data.table(as.list(s)))
    }))
  }))
})
post <- rbindlist(fits)
fwrite(post, file.path(out,"coloc_prior_sensitivity.tsv"),sep="\t",na="NA")
fwrite(post[p12 == 1e-5], file.path(out,"coloc_2x2.tsv"),sep="\t",na="NA")
fwrite(data.table(shared_four_GWAS=length(common)), file.path(out,"coloc_coverage.tsv"),sep="\t")

lead <- rbindlist(lapply(names(profiles),function(name) {
  x <- profiles[[name]][SNP %chin% anchor$SNP]
  y <- merge(anchor[,.(SNP,EA=A1,OA=A2,BP)],x,by=c("SNP","BP"),all.x=TRUE)
  y[, status:=fcase(is.na(A1), "not_observed",
        EA==A1 & OA==A2 | EA==A2 & OA==A1, "aligned", default="allele_mismatch")]
  y[status=="aligned" & EA==A2, ':='(BETA=-BETA,EAF=1-EAF)]
  y[status!="aligned", ':='(BETA=NA_real_,SE=NA_real_,P=NA_real_,EAF=NA_real_)]
  y[,.(GWAS=name,SNP,BP,EA,OA,BETA,SE,P,EAF,status)]
}))
fwrite(lead,file.path(out,"sentinels.tsv"),sep="\t",na="NA")

directions <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  pair <- pairs[i]
  a <- lead[GWAS==pair$psoriasis,.(SNP,BP,EA,OA,PSO_BETA=BETA,PSO_SE=SE,PSO_P=P,PSO_status=status)]
  b <- lead[GWAS==pair$IPF,.(SNP,BP,EA,OA,IPF_BETA=BETA,IPF_SE=SE,IPF_P=P,IPF_status=status)]
  fin <- lead[GWAS=="FinnGen_R12",.(SNP,ref_PSO=BETA)]
  gbmi <- lead[GWAS=="GBMI",.(SNP,ref_IPF=BETA)]
  joined <- Reduce(function(x,y) merge(x,y,by="SNP",sort=FALSE),list(merge(a,b,by=c("SNP","BP","EA","OA")),fin,gbmi))
  joined[, ':='(PSO_matches_discovery=sign(PSO_BETA)==sign(ref_PSO),
                IPF_matches_discovery=sign(IPF_BETA)==sign(ref_IPF),
                same_direction=sign(PSO_BETA)==sign(IPF_BETA))]
  cbind(pair[rep(1L,nrow(joined))],joined)
}))
fwrite(directions,file.path(out,"sentinel_pair_directions.tsv"),sep="\t",na="NA")
