# CMS NTP assignment with CMScaller (Guinney 2015 templates), seed 42,
# 1000 permutations, FDR < 0.05. Sample-level calls for each GEO cohort.
.libPaths(c("rlib", .libPaths()))
suppressPackageStartupMessages(library(CMScaller))
root <- "work/geo"
jobs <- list(
  list(c = "28702", probe = FALSE, log2 = TRUE),
  list(c = "69657", probe = FALSE, log2 = TRUE),
  list(c = "83129", probe = FALSE, log2 = FALSE))
# CMScaller with RNAseq=FALSE expects log2-scale microarray input; linear-scale cohorts are transformed.
for (j in jobs) {
  d <- read.csv(file.path(root, paste0(j$c, "_expression.csv")),
                row.names = 1, check.names = FALSE)
  # expression CSV is already genes x samples (CMScaller expects genes as rows)
  if (isTRUE(j$log2)) d <- log2(pmax(as.matrix(d), 1))
  cat("==", j$c, "dim:", dim(d), "\n")
  res <- CMScaller(as.matrix(d), rowNames = "symbol", RNAseq = FALSE,
                   FDR = 0.05, nPerm = 1000, seed = 42, verbose = FALSE,
                   doPlot = FALSE)
  res$sample <- rownames(res)
  write.csv(res, file.path(root, paste0(j$c, "_ntp_cms.csv")), row.names = FALSE)
  print(table(res$prediction, useNA = "ifany"))
}
cat("done\n")
