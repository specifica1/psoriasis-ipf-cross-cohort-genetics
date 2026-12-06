suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
exports <- args[1]; out <- args[4]
chainfile <- tempfile()
stopifnot(system2("gzip",c("-cd",shQuote(args[5])),stdout=chainfile)==0L)
chain <- rtracklayer::import.chain(chainfile)
unlink(chainfile)
labels <- c("condfdr_PSO_IPF","condfdr_IPF_PSO","conjfdr_PSO_IPF")
marginal <- function(source, loci, is_pso) {
  cols <- if (is_pso) c("#chrom","pos","rsids","pval") else
    c("chromosome","base_pair_location","rs_id","p_value")
  x <- fread(source, select=cols)
  setnames(x,cols,c("chr","bp","raw_id","P"))
  x[, chr:=as.integer(sub("^chr","",chr))]
  # Include every genome-wide significant autosomal record plus raw rows naming a FUMA lead.
  pattern <- paste0("(^|;)(",paste(loci$rsID,collapse="|"),")(;|$)")
  stopifnot(all(grepl("^rs[0-9]+$",loci$rsID)))
  x <- x[chr %in% 1:22 & is.finite(P) & between(P,0,1) &
         (P < 5e-8 | grepl(pattern,raw_id))]
  gr <- GenomicRanges::GRanges(paste0("chr",x$chr),IRanges::IRanges(x$bp,width=1L))
  lifted <- rtracklayer::liftOver(gr,chain)
  one <- lengths(lifted)==1L
  mapped <- unlist(lifted[one],use.names=FALSE)
  y <- x[one]
  y[, ':='(chr=as.integer(sub("^chr","",as.character(GenomeInfoDb::seqnames(mapped)))),
            bp=BiocGenerics::start(mapped))]
  for (i in seq_len(nrow(loci))) {
    row <- loci[i]
    local <- y[chr==row$chr]
    lead <- local[bp==row$pos & grepl(paste0("(^|;)",row$rsID,"(;|$)"),raw_id)]
    interval <- local[P < 5e-8 & between(bp,row$start,row$end)]
    set(loci,i,"raw_lead_P",if (nrow(lead)==1L) lead$P else NA_real_)
    set(loci,i,"lead_match_count",nrow(lead))
    set(loci,i,"raw_GWS_count",nrow(interval))
    set(loci,i,"strongest_GWS_P",if (nrow(interval)) min(interval$P) else NA_real_)
  }
  loci
}
summary <- rbindlist(lapply(labels,function(label) {
  job <- file.path(exports,label)
  loci <- fread(file.path(job,"GenomicRiskLoci.txt"))
  stopifnot(all(c("GenomicLocus","chr","pos","start","end","rsID") %in% names(loci)))
  for (f in c("leadSNPs","snps"))
    fwrite(fread(file.path(job,paste0(f,".txt"))),file.path(out,paste0(label,"_FUMA_",f,".tsv")),sep="\t")
  is_cond <- startsWith(label,"condfdr")
  if (is_cond) {
    is_pso <- label=="condfdr_PSO_IPF"
    loci <- marginal(if (is_pso) args[2] else args[3],loci,is_pso)
  }
  fwrite(loci,file.path(out,paste0(label,"_FUMA_loci.tsv")),sep="\t")
  if (!is_cond) return(NULL)
  data.table(pair=label,loci=nrow(loci),intervals_without_GWS=sum(loci$raw_GWS_count==0L),
             lead_not_GWS=sum(loci$raw_lead_P>=5e-8,na.rm=TRUE),
             unresolved_lead=sum(loci$lead_match_count!=1L))
}))
fwrite(summary,file.path(out,"Table2_condFDR_summary.tsv"),sep="\t")
