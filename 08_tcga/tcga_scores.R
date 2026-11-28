.libPaths(c("rlib", .libPaths()))
suppressPackageStartupMessages({library(GSVA)})
W <- "work"

h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
tnfa <- unique(h$gene_symbol[h$gs_name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
cat("TNFA set size:", length(tnfa), "\n")

est110 <- function(x) {
  stopifnot(as.character(packageVersion("tidyestimate")) == "1.1.0")
  ns <- loadNamespace("tidyestimate")
  common <- ns$filter_common_genes(as.data.frame(x), id = "hgnc_symbol",
                                   tell_missing = FALSE, find_alias = TRUE)
  ns$estimate_score(as.data.frame(common), is_affymetrix = FALSE)
}
mats <- c("ebpp_coadread", "ebpp_coad", "ebpp_read", "ebpp_paad_freeze", "ebpp_paad_p1",
          "ebpp_paad_ductal", "ebpp_paad_all", "dh_coadread", "dh_paad_freeze")
for (m in mats) {
  x <- as.matrix(read.csv(file.path(W, paste0("matrix_", m, ".csv")), row.names = 1, check.names = FALSE))
  est <- est110(x)  # tidyestimate 1.1.0
  write.csv(est, file.path(W, paste0("estimate_", m, ".csv")), row.names = FALSE)
  ss <- gsva(ssgseaParam(x, list(TNFA_NFKB = tnfa), alpha = .25))
  write.csv(t(ss), file.path(W, paste0("ssgsea_", m, ".csv")))
  cat(m, "done:", ncol(x), "samples; estimate rows:", nrow(est), "\n")
}
