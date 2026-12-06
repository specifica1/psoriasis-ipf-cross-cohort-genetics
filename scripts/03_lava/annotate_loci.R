suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
fields <- c("seqid","source","feature","start","stop","score","strand","phase","attributes")
x <- fread(args[1],skip="chr1\t",header=FALSE,col.names=fields,quote="")
x <- x[feature=="gene" & grepl('gene_type "protein_coding"',attributes,fixed=TRUE)]
x[, ':='(chr=as.integer(sub("^chr","",seqid)),
          gene=sub('^.*gene_name "([^"]+)".*$',"\\1",attributes))]
x <- x[chr %in% 1:22 & gene != attributes]
loci <- fread(args[2])
genes <- rbindlist(lapply(seq_len(nrow(loci)),function(i) {
  row <- loci[i]
  matched <- x[chr==row$CHR & start<=row$STOP & stop>=row$START]
  matched[,.(LOC=rep(row$LOC,.N),gene,start,stop,strand)]
}))
fwrite(genes,file.path(args[3],"GENCODE_v19_locus_genes.tsv"),sep="\t")
loci[, protein_coding_genes:=vapply(LOC,function(id) {
  paste(unique(genes[LOC==id]$gene),collapse=", ")
},character(1L))]
fwrite(loci,file.path(args[3],"Table1_LAVA_annotated.tsv"),sep="\t")
