# Pan-cancer ssGSEA scoring for the RPPA p65 S536 positive control (stage 05 E).
# Same method as 01_cohort_scores/cohort_ssgsea.R: GSVA ssgseaParam, alpha=0.25,
# HALLMARK_TNFA_SIGNALING_VIA_NFKB, scored on all DepMap expression lines.
.libPaths(c("rlib", .libPaths()))
suppressMessages({library(GSVA); library(msigdbr)})
set.seed(20261030)

expr <- read.csv("data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv", check.names = FALSE)
mat <- as.matrix(expr[, -1]); rownames(mat) <- sub("^X", "", expr[[1]])
sym <- sub(" \\(.*\\)$", "", colnames(mat))
mmean <- colMeans(mat)
if (any(duplicated(sym))) {
  o <- order(sym, -mmean)
  mat <- mat[, o]; sym <- sym[o]
  keep <- !duplicated(sym)
  mat <- mat[, keep]; sym <- sym[keep]
}
colnames(mat) <- sym
cat("expression matrix:", nrow(mat), "x", ncol(mat), "\n")

h <- msigdbr(species = "Homo sapiens", category = "H")
hallmarks <- split(h$gene_symbol, h$gs_name)
sets <- list(TNFA_NFKB = hallmarks$HALLMARK_TNFA_SIGNALING_VIA_NFKB)
cat("TNFA set size:", length(sets$TNFA_NFKB), "\n")

scores <- gsva(ssgseaParam(exprData = t(mat), geneSets = sets, alpha = 0.25), verbose = FALSE)
out <- data.frame(ModelID = colnames(scores), TNFA_NFKB = as.numeric(scores[1, ]))
write.csv(out, "work/ssgsea_pancancer.csv", row.names = FALSE)
cat("DONE 05 scoring:", nrow(out), "lines\n")
