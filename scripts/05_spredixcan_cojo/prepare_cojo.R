suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 5L)
raw <- args[1]; bfile <- args[2]; chain_path <- args[3]; data <- args[4]; out <- args[5]
extract <- "NR==1 || ($1 == 11 && $2 >= 400000 && $2 <= 2600000)"
reader <- if (grepl("[.]gz$",raw)) paste("gzip -cd --",shQuote(raw)) else paste("cat --",shQuote(raw))
wanted <- c("chromosome","base_pair_location","rs_id","effect_allele","other_allele",
            "effect_allele_frequency","beta","standard_error","p_value","N_case","N_ctrl")
gwas <- fread(cmd=paste(reader,"| awk -F '\\t'",shQuote(extract)),select=wanted)
bim <- fread(paste0(bfile,".bim"),col.names=c("CHR","SNP","CM","BP37","REF1","REF2"))
bim <- bim[between(BP37,500000,2500000)]
bim <- bim[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
chain_tmp <- tempfile()
stopifnot(system2("gzip",c("-cd",shQuote(chain_path)),stdout=chain_tmp)==0)
chain <- rtracklayer::import.chain(chain_tmp)
unlink(chain_tmp)
coord <- GenomicRanges::GRanges("chr11",IRanges::IRanges(gwas$base_pair_location,width=1L),strand="+")
lo <- rtracklayer::liftOver(coord,chain)
one <- lengths(lo)==1L
mapped <- unlist(lo[one],use.names=FALSE)
res <- data.table(BP37=NA_integer_, mapped_chr=NA_character_, mapped_strand=NA_character_)
gwas[, ':='(BP37=NA_integer_,mapped_chr=NA_character_,mapped_strand=NA_character_)]
gwas[one, ':='(BP37=BiocGenerics::start(mapped),mapped_chr=as.character(GenomeInfoDb::seqnames(mapped)),
                 mapped_strand=as.character(BiocGenerics::strand(mapped)))]
gwas <- gwas[mapped_chr=="chr11" & between(BP37,500000L,2500000L)]
k <- which((is.na(gwas$rs_id)|gwas$rs_id=="") & gwas$base_pair_location==1219991L &
             gwas$BP37==1241221L & gwas$effect_allele=="T" & gwas$other_allele=="G")
stopifnot(length(k)<=1L, identical(as.integer(bim[SNP=="rs35705950",BP37]),1241221L))
if (!length(k)) stopifnot(nrow(gwas[rs_id=="rs35705950" & BP37==1241221L])==1L)
gwas[, identifier_source:=ifelse(is.na(rs_id)|rs_id=="","missing","reported")]
gwas[k, ':='(rs_id="rs35705950",identifier_source="restored_by_liftOver_and_alleles")]
fwrite(gwas,file.path(out,"IPF_GBMI_11p15p5_raw.tsv"),sep="\t",na="NA")
gwas <- gwas[!is.na(rs_id) & rs_id!="" & is.finite(beta) & is.finite(standard_error) & standard_error>0 &
               between(effect_allele_frequency,0.01,0.99) & is.finite(p_value) & p_value>=0 &
               N_case>0 & N_ctrl>0]
setnames(gwas,"rs_id","SNP")
x <- merge(bim,gwas,by=c("SNP","BP37"))
# A chain reversal changes the strand convention; the REF/ALT strings remain ordered.
x[mapped_strand=="-", ':='(effect_allele=chartr("ACGT","TGCA",effect_allele),
                           other_allele=chartr("ACGT","TGCA",other_allele))]
x[, orientation:=fifelse(effect_allele==REF1 & other_allele==REF2,"same",
                  fifelse(effect_allele==REF2 & other_allele==REF1,"swap",NA_character_))]
x <- x[!is.na(orientation)]
x <- x[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
stopifnot(all(c("rs35705950","rs138978923","rs111521887") %in% x$SNP))
x[, ':='(N_TOTAL=N_case+N_ctrl,N_EFF=4/(1/N_case+1/N_ctrl))]
fwrite(x[,.(SNP,A1=effect_allele,A2=other_allele,freq=effect_allele_frequency,
    b=beta,se=standard_error,p=pmax(p_value,1e-300),N=N_TOTAL)],
    file.path(data,"IPF_11p15p5.ma"),sep="\t")
fwrite(x[,.(SNP,A1=effect_allele,A2=other_allele,freq=effect_allele_frequency,
    b=beta,se=standard_error,p=pmax(p_value,1e-300),N=N_EFF)],
    file.path(data,"IPF_11p15p5_n_eff.ma"),sep="\t")
fwrite(x[,.(SNP,BP37,base_pair_location,A1=effect_allele,A2=other_allele,
    freq=effect_allele_frequency,b=beta,se=standard_error,p=p_value,N_case,N_ctrl,N_TOTAL,N_EFF,identifier_source)],
    file.path(out,"COJO_input_matched_GBMI_EUR.tsv"),sep="\t")
cat(nrow(x),"matched variants\n")
