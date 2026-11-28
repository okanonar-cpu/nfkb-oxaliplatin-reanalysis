# GEO cohort scoring: TNFA ssGSEA (GSVA 2.0.0, alpha 0.25) and ESTIMATE
# (tidyestimate 1.1.0, Affymetrix mode, find_alias = TRUE).
.libPaths(c("rlib", .libPaths()))
suppressPackageStartupMessages({library(GSVA)})
stopifnot(as.character(packageVersion("GSVA")) == "2.0.0")
stopifnot(as.character(packageVersion("tidyestimate")) == "1.1.0")
root <- "work/geo"
defs <- read.csv("data/hallmark_gene_definitions.csv")
tnfa <- unique(defs$gene[defs$set == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"])
template_env <- new.env()
data("templates.CMS", package="CMScaller", envir=template_env)
template <- template_env[["templates.CMS"]]
cms_sets <- split(template$symbol, template$class)
cat("TNFA set size:", length(tnfa), "\n")
for (g in c("28702", "69657", "83129")) {
  x <- as.matrix(read.csv(file.path(root, paste0(g, "_expression.csv")),
                          row.names = 1, check.names = FALSE))
  ss <- gsva(ssgseaParam(x, list(TNFA = tnfa), alpha = .25))
  write.csv(t(ss), file.path(root, paste0(g, "_ssgsea.csv")))
  # CMS sensitivity uses the primary GSVA implementation/exponent. Keep the
  # template family separate so TNFA singleton normalization is unchanged.
  cms_ss <- gsva(ssgseaParam(x, cms_sets, alpha = .25), verbose = FALSE)
  write.csv(t(cms_ss), file.path(root, paste0(g, "_cms_ssgsea.csv")))
  ns <- loadNamespace("tidyestimate")
  common <- ns$filter_common_genes(as.data.frame(x), id = "hgnc_symbol",
                                   tell_missing = FALSE, find_alias = TRUE)
  est <- ns$estimate_score(as.data.frame(common), is_affymetrix = TRUE)
  write.csv(est, file.path(root, paste0(g, "_estimate.csv")), row.names = FALSE)
  cat(g, "done:", ncol(x), "samples\n")
}
