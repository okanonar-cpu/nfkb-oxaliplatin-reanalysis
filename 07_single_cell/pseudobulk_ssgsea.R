.libPaths(c("rlib", .libPaths()))
suppressPackageStartupMessages(library(GSVA))
m <- as.matrix(read.csv("work/sc_out/pseudobulk_counts.csv", row.names=1, check.names=FALSE))
tnfa <- read.csv("data/tnfa_genes_msigdbr.csv")[[1]]
m <- log1p(t(t(m)/colSums(m))*1e6)
sets <- read.csv("work/sc_out/fresh_gene_sets.csv")
sets <- split(sets$target,sets$source)
sc <- gsva(ssgseaParam(exprData=m, geneSets=sets, alpha=0.25), verbose=FALSE)
write.csv(t(sc),"work/sc_out/pseudobulk_all_scores.csv")
write.csv(data.frame(patient=colnames(sc), ss=as.numeric(sc["TNFA",])),
          "work/sc_out/pseudobulk_ss.csv", row.names=FALSE)
