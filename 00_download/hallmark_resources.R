# Export the exact MSigDB release used by the statistical producers.
# Retain database row order and duplicate symbol rows (GSVA handles duplicate
# genes internally); do not deduplicate the public table before export.
.libPaths(c("rlib", .libPaths()))
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1]] else "work/resource_staging"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stopifnot(as.character(packageVersion("msigdbr")) == "26.1.1")
h <- msigdbr::msigdbr(species="Homo sapiens", collection="H")
stopifnot(identical(unique(h$db_version), "2026.1.Hs"),
          nrow(h) == 7331L, length(unique(h$gs_name)) == 50L)
z <- data.frame(set=h$gs_name, gene=h$gene_symbol)
write.csv(z, file.path(out, "hallmark_gene_definitions.csv"), row.names=FALSE)
write.csv(z$gene[z$set == "HALLMARK_TNFA_SIGNALING_VIA_NFKB"],
          file.path(out, "tnfa_genes_msigdbr.csv"), row.names=FALSE)
cat("MSigDB", unique(h$db_version), "rows", nrow(z), "sets",
    length(unique(z$set)), "\n")
