# Cell-line cohort and ssGSEA scores (Supplementary Methods S2, S3).
# GSVA 2.0.0 ssgseaParam, alpha = 0.25.
.libPaths(c("rlib", .libPaths()))
suppressMessages({library(GSVA); library(msigdbr)})
set.seed(20261030)
out <- "work"

## ---- S2: cohort ----
model <- read.csv("data/raw/Model.csv", stringsAsFactors = FALSE)
pan_bowel <- model[model$OncotreeLineage %in% c("Pancreas", "Bowel"), ]
cat("Pancreas+Bowel models:", nrow(pan_bowel), "\n")
cat("  by lineage:", table(pan_bowel$OncotreeLineage), "\n")

expr <- read.csv("data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv", check.names = FALSE)
# DepMap IDs: ACH-XXXXXXX -> strip model ID column names
mat <- as.matrix(expr[, -1]); rownames(mat) <- sub("^X", "", expr[[1]])
# gene columns: "SYMBOL (ENTREZ)" -> symbol
sym <- sub(" \\(.*\\)$", "", colnames(mat))
colnames(mat) <- sym
# deduplicate symbols (keep max mean)
mmean <- colMeans(mat)
keep <- !duplicated(sym) # keep first occurrence; check duplicates
if (any(duplicated(sym))) {
  o <- order(sym, -mmean)
  mat <- mat[, o]; sym <- sym[o]
  keep <- !duplicated(sym)
  mat <- mat[, keep]; sym <- sym[keep]
}
cat("expression matrix:", nrow(mat), "samples x", ncol(mat), "genes\n")
have_expr <- intersect(pan_bowel$ModelID, rownames(mat))
cat("with expression:", length(have_expr), "\n")

## ---- GDSC2 oxaliplatin ----
gd <- openxlsx::read.xlsx("data/raw/GDSC2_fitted_dose_response_27Oct23.xlsx")
ox <- gd[gd$DRUG_ID %in% c(1089, 1806), c("DRUG_ID", "SANGER_MODEL_ID", "COSMIC_ID", "LN_IC50", "AUC")]
cat("GDSC2 oxaliplatin rows:", nrow(ox), " unique cell lines:", length(unique(ox$COSMIC_ID)), "\n")
# join via SANGER_MODEL_ID (COSMIC_ID fallback)
sanger <- pan_bowel$SangerModelID; names(sanger) <- pan_bowel$ModelID
cosmic <- pan_bowel$COSMICID; names(cosmic) <- pan_bowel$ModelID
ox$model_id <- NA
m <- match(ox$SANGER_MODEL_ID, sanger)
ox$model_id[!is.na(m)] <- names(sanger)[m[!is.na(m)]]
miss <- is.na(ox$model_id)
m2 <- match(as.character(ox$COSMIC_ID[miss]), as.character(cosmic))
ox$model_id[miss][!is.na(m2)] <- names(cosmic)[m2[!is.na(m2)]]
cat("oxaliplatin rows linked by SANGER_MODEL_ID:", sum(!is.na(m)),
    " by COSMIC_ID fallback:", sum(!is.na(m2)), " unmatched:", sum(is.na(ox$model_id)), "\n")

# wide: per screen
ln1089 <- ox$LN_IC50[ox$DRUG_ID == 1089]; names(ln1089) <- ox$model_id[ox$DRUG_ID == 1089]
ln1806 <- ox$LN_IC50[ox$DRUG_ID == 1806]; names(ln1806) <- ox$model_id[ox$DRUG_ID == 1806]
auc1089 <- ox$AUC[ox$DRUG_ID == 1089]; names(auc1089) <- ox$model_id[ox$DRUG_ID == 1089]
auc1806 <- ox$AUC[ox$DRUG_ID == 1806]; names(auc1806) <- ox$model_id[ox$DRUG_ID == 1806]
cohort71 <- intersect(names(ln1089), have_expr)
cat("cohort with 1089 + expression:", length(cohort71), "\n")
cat("  with 1806 too:", sum(cohort71 %in% names(ln1806)), "\n")
# lineage split
lin <- pan_bowel$OncotreeLineage; names(lin) <- pan_bowel$ModelID
cat("  lineage split:", table(lin[cohort71]), "\n")

# averaged LN_IC50 / AUC
avg_ln <- avg_auc <- rep(NA_real_, length(cohort71)); names(avg_ln) <- names(avg_auc) <- cohort71
for (cl in cohort71) {
  v <- c(ln1089[cl], ln1806[cl]); v <- v[!is.na(v)]
  avg_ln[cl] <- mean(v)
  w <- c(auc1089[cl], auc1806[cl]); w <- w[!is.na(w)]
  avg_auc[cl] <- mean(w)
}
# in-range counts
cat("1089 fitted LN_IC50 > ln(10):", sum(ln1089[cohort71] > log(10), na.rm = TRUE), "of", length(cohort71), "\n")
in1806 <- cohort71[cohort71 %in% names(ln1806)]
cat("1806 fitted LN_IC50 > ln(20):", sum(ln1806[in1806] > log(20), na.rm = TRUE), "of", length(in1806), "\n")
cat("averaged LN_IC50 > ln(10):", sum(avg_ln > log(10)), "\n")
cat("averaged LN_IC50 > ln(20):", sum(avg_ln > log(20)), "\n")
# screen agreement in shared lines
sh <- intersect(names(ln1089), names(ln1806)); sh <- intersect(sh, cohort71)
cat("screen agreement (n=", length(sh), "): LN_IC50 rho=", cor(ln1089[sh], ln1806[sh], method = "spearman"),
    " AUC rho=", cor(auc1089[sh], auc1806[sh], method = "spearman"), "\n", sep = "")

## ---- S3: gene sets ----
h <- read.csv("data/hallmark_gene_definitions.csv")
hallmarks <- split(h$gene, h$set)
cat("hallmark sets:", length(hallmarks), "\n")
tnfa <- hallmarks$HALLMARK_TNFA_SIGNALING_VIA_NFKB
cat("TNFA set size:", length(tnfa), "\n")
antia <- c("BIRC2", "BIRC3", "XIAP", "BCL2L1", "CFLAR", "TNFAIP3", "NFKBIA", "CXCL8", "IL6")
emt <- hallmarks$HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION
write.csv(data.frame(gene=emt), file.path(out, "emt_genes.csv"), row.names=FALSE)
cat("EMT set size:", length(emt), " shared with TNFA:", length(intersect(tnfa, emt)), "\n")

# overlap-removed sets
tnfa_178 <- setdiff(tnfa, emt)
cat("TNFA minus EMT-shared:", length(tnfa_178), "\n")

# genes scored in this matrix
cat("TNFA genes in matrix:", length(intersect(tnfa, colnames(mat))), "\n")
cat("anti-apop genes in matrix:", length(intersect(antia, colnames(mat))), "\n")

## ---- ssGSEA all 50 hallmarks + anti-apop + 178-gene set ----
## Score all expression-profiled DepMap lines together, then subset to the
## cohort (Supplementary Methods S3). GSVA normalizes scores over the scored
## set, so scoring a subset would rescale the scores (ranks unchanged).
sets <- c(hallmarks, list(ANTIAPOP = antia, TNFA_178 = tnfa_178))
expr_all <- t(mat)  # genes x all profiled lines
gsva_par <- ssgseaParam(exprData = expr_all, geneSets = sets, alpha = 0.25)
scores_all <- gsva(gsva_par)
cat("ssGSEA all profiled lines:", dim(scores_all), "\n")
scores <- scores_all[, have_expr]
cat("ssGSEA scores (cohort subset):", dim(scores), "\n")
write.csv(t(scores), file.path(out, "ssgsea_scores_141.csv"))

## ---- covariates ----
# growth rate: mean of three 2D profiles
gr <- read.csv("data/raw/CRISPRInferredModelGrowthRate.csv", check.names = FALSE)
gr$growth_rate <- rowMeans(gr[, c("Achilles-Avana-2D", "Achilles-Humagne-CD-2D", "Achilles-KY-2D")], na.rm = TRUE)
gr$growth_rate[gr$growth_rate == 0] <- NA
names(gr$growth_rate) <- gr$ModelID
cat("growth-rate lines in cohort:", sum(cohort71 %in% gr$ModelID), "\n")
cat("  non-missing:", sum(cohort71 %in% gr$ModelID[!is.na(gr$growth_rate)]), "\n")

# mutation count for MSI proxy
mut <- read.csv("data/raw/OmicsSomaticMutations.csv", check.names=FALSE)
# number of mutation records per model in the DepMap somatic mutation table
mc <- table(mut$ModelID)
cat("MSI-proxy bowel lines (mut count > 2000):",
    sum(lin[cohort71] == "Bowel" & mc[cohort71] > 2000, na.rm = TRUE), "\n")

saveRDS(list(cohort71 = cohort71, avg_ln = avg_ln, avg_auc = avg_auc,
             ln1089 = ln1089, ln1806 = ln1806, auc1089 = auc1089, auc1806 = auc1806,
             lineage = lin, growth = gr$growth_rate, mutcount = mc,
             tnfa = tnfa, tnfa_178 = tnfa_178, antia = antia, emt = emt,
             hallmarks = hallmarks),
        file.path(out, "cohort.rds"))
cat("DONE 01\n")

# export the cohort table for stage 02
coh_out <- data.frame(ModelID = cohort71,
                      LN_IC50 = avg_ln[cohort71], AUC = avg_auc[cohort71],
                      LN1089 = ln1089[cohort71], LN1806 = ln1806[cohort71],
                      AUC1089 = auc1089[cohort71], AUC1806 = auc1806[cohort71],
                      lineage = lin[cohort71],
                      growth = gr$growth_rate[match(cohort71, gr$ModelID)],
                      mutcount = as.integer(mc[cohort71]))
coh_out$pancreas <- as.integer(coh_out$lineage == "Pancreas")
write.csv(coh_out, file.path(out, "cohort_table_raw.csv"), row.names = FALSE)
