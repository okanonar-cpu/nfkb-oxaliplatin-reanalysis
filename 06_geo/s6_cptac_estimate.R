.libPaths(c("rlib", .libPaths()))
stopifnot(as.character(packageVersion("tidyestimate")) == "1.1.0")
# ESTIMATE (tidyestimate) on CPTAC transcriptomics — regenerates {PDAC,COAD}_estimate.csv
# Input: work/cptac/interim/{cohort}_expr_for_estimate.tsv (samples x genes, rownames=sample)
suppressMessages(library(tidyestimate))
INT <- "work/cptac/interim"
for (cohort in c("PDAC", "COAD")) {
  e <- read.table(file.path(INT, paste0(cohort, "_expr_for_estimate.tsv")),
                  sep = "\t", header = TRUE, check.names = FALSE, quote = "",
                  comment.char = "")
  rn <- e[[1]]
  e <- as.matrix(e[, -1])
  rownames(e) <- rn
  e <- as.data.frame(t(e))                       # genes x samples
  est_in <- filter_common_genes(e, id="hgnc_symbol",
                               tell_missing=FALSE, find_alias=TRUE)
  est <- estimate_score(as.data.frame(est_in), is_affymetrix = FALSE)
  est <- as.data.frame(est)
  out <- data.frame(sample = est$sample, StromalScore = est$stromal,
                    ImmuneScore = est$immune, ESTIMATEScore = est$estimate)
  write.csv(out, file.path(INT, paste0(cohort, "_estimate.csv")), row.names = FALSE)
  cat(cohort, "->", nrow(out), "samples\n")
}
