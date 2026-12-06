suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
files <- list.files(args[1],pattern="[.]csv$",full.names=TRUE)
x <- rbindlist(lapply(files,function(path) {
  labels <- strsplit(sub("[.]csv$","",basename(path)),"__",fixed=TRUE)[[1]]
  a <- fread(path)
  a[, ':='(tissue=labels[1], scenario=labels[2])]
  a
}),fill=TRUE)
stopifnot(nrow(x)>0L, "gene" %in% names(x))
fwrite(x[sub("\\..*$","",gene)=="ENSG00000174672"],args[2],sep="\t")
