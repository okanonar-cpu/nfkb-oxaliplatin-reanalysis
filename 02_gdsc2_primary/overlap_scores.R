.libPaths(c("rlib",.libPaths()))
suppressPackageStartupMessages(library(GSVA))
stopifnot(as.character(packageVersion("GSVA"))=="2.0.0",
          as.character(packageVersion("tidyestimate"))=="1.1.0")
data("gene_sets",package="tidyestimate")
write.csv(gene_sets,"work/estimate_gene_sets.csv",row.names=FALSE)
defs <- read.csv("data/hallmark_gene_definitions.csv")
tnfa <- unique(defs$gene[defs$set=="HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
removed <- unique(unlist(gene_sets))
sets <- list(full=tnfa,overlap_removed=setdiff(tnfa,removed))
# SM S3 specifies the same 12 ESTIMATE-shared genes for all patient cohorts.
# Do not add an extra EMT exclusion only for the GSE83129 patient-level row.
for(g in c("28702","69657","83129")) {
  x <- as.matrix(read.csv(file.path("work/geo",paste0(g,"_expression.csv")),
                           row.names=1,check.names=FALSE))
  ss <- gsva(ssgseaParam(x,sets,alpha=.25))
  write.csv(t(ss),file.path("work/geo",paste0(g,"_overlap_scores.csv")))
  write.csv(data.frame(signature=names(sets),
                      n_genes_scored=sapply(sets,function(s) sum(s %in% rownames(x)))),
            file.path("work/geo",paste0(g,"_overlap_counts.csv")),row.names=FALSE)
}
