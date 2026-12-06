suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
tissues <- fread(args[2])$tissue
results <- lapply(tissues,function(tissue) {
  x <- fread(file.path(args[1],paste0(tissue,".csv")))
  x[, model_tissue:=tissue]
  x
})
x <- rbindlist(results,fill=TRUE)
stopifnot(all(c("gene","gene_name","pvalue") %in% names(x)))
x[, fdr:=p.adjust(pvalue,method="BH")]
fwrite(x,paste0(args[3],"_all.tsv"),sep="\t")
fwrite(x[fdr < .05],paste0(args[3],"_fdr_0.05.tsv"),sep="\t")
fwrite(x[sub("\\..*$","",gene)=="ENSG00000174672"],paste0(args[3],"_BRSK2.tsv"),sep="\t")
