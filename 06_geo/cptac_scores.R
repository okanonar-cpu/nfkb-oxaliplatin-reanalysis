suppressPackageStartupMessages(library(GSVA))
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[[1]])
stopifnot(as.character(packageVersion("GSVA")) == "2.0.0")
defs <- read.csv(file.path(root,"data","hallmark_gene_definitions.csv"))
genes <- unique(defs$gene[defs$set == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
for (cohort in c("PDAC","COAD")) {
  path <- file.path(root,"work","cptac","interim")
  x <- as.matrix(read.csv(file.path(path,paste0(cohort,"_tumour_expression.csv")),
                          row.names=1,check.names=FALSE))
  score <- gsva(ssgseaParam(x,list(TNFA_NFKB=genes),alpha=.25,normalize=TRUE))
  write.csv(t(score),file.path(path,paste0(cohort,"_gsva_tumour.csv")))
}
