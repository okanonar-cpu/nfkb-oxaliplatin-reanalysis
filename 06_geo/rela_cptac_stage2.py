"""Stage 2: A1 unadjusted comparisons, A2 ESTIMATE, A3 adjusted models,
A4 within-tumour correlations, A5 cross-cohort comparison."""
import json, os, pickle, subprocess, sys
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import statsmodels.api as sm

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))
from rela_utils import cliff_delta, partial_spearman, ISO2CAN

CPT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac')
OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')

with open(f"{INT}/stage1.pkl", "rb") as f:
    st = pickle.load(f)
data, rela_tables, ph_long = st["data"], st["rela_tables"], st["ph_long"]
pdac_mrna_t, pdac_mrna_n = st["pdac_mrna"]
coad_mrna = st["coad_mrna"]

# ============ A1: unadjusted tumour vs normal ============
a1_rows = []
for cohort in ["PDAC", "COAD"]:
    rela = rela_tables[cohort]
    meta = data[cohort]["meta"]
    df = pd.DataFrame({"value": rela}).join(meta)
    tum = df[df.tissue == "Tumour"].value
    nor = df[df.tissue == "Normal"].value
    mw = stats.mannwhitneyu(tum.dropna(), nor.dropna())
    tt = stats.ttest_ind(tum.dropna(), nor.dropna(), equal_var=False)
    a1_rows.append(dict(cohort=cohort, analyte="RELA_total_protein", site="",
                        n_tumour=tum.notna().sum(), n_normal=nor.notna().sum(),
                        median_tumour=tum.median(), median_normal=nor.median(),
                        median_diff=tum.median() - nor.median(),
                        cliffs_delta=cliff_delta(tum.dropna().values, nor.dropna().values),
                        wilcoxon_p=mw.pvalue, ttest_p=tt.pvalue))
    # phosphosites
    ph = ph_long[cohort]
    for site_can, g in ph.groupby("site_canonical"):
        t2 = g[g.tissue == "Tumour"].value
        n2 = g[g.tissue == "Normal"].value
        if len(t2.dropna()) < 5 or len(n2.dropna()) < 5:
            continue
        mw = stats.mannwhitneyu(t2.dropna(), n2.dropna())
        tt = stats.ttest_ind(t2.dropna(), n2.dropna(), equal_var=False)
        a1_rows.append(dict(cohort=cohort, analyte="RELA_phospho", site=site_can,
                            n_tumour=t2.notna().sum(), n_normal=n2.notna().sum(),
                            median_tumour=t2.median(), median_normal=n2.median(),
                            median_diff=t2.median() - n2.median(),
                            cliffs_delta=cliff_delta(t2.dropna().values, n2.dropna().values),
                            wilcoxon_p=mw.pvalue, ttest_p=tt.pvalue))
a1 = pd.DataFrame(a1_rows)
a1.to_csv(f"{OUT}/A1_unadjusted_rela_tumour_vs_normal.csv", index=False)
print("=== A1 ===")
print(a1.to_string(index=False))

# ============ A2: ESTIMATE on transcriptomics ============
# build expression matrices (genes x samples), tumour + normal
def build_expr(cohort):
    if cohort == "PDAC":
        # LinkedOmics columns use patient IDs for both tissue types.  Preserve
        # tissue in a unique expression-sample ID before calling ESTIMATE.
        et = pdac_mrna_t.copy()
        en = pdac_mrna_n.copy()
        et.columns = et.columns.str.replace(r"_[TN]$", "", regex=True) + "_T"
        en.columns = en.columns.str.replace(r"_[TN]$", "", regex=True) + "_N"
        expr = pd.concat([et, en], axis=1)
        tissue = pd.Series(["Tumour"] * pdac_mrna_t.shape[1] + ["Normal"] * pdac_mrna_n.shape[1],
                           index=expr.columns)
    else:
        expr = coad_mrna.copy()
        tissue = pd.Series(["Unknown"] * expr.shape[1], index=expr.columns)
    return expr, tissue

for cohort in ["PDAC", "COAD"]:
    expr, tissue = build_expr(cohort)
    expr.T.to_csv(f"{INT}/{cohort}_expr_for_estimate.tsv", sep="\t")  # samples x genes
    tissue.rename("tissue").to_csv(f"{INT}/{cohort}_estimate_samples.csv")
print("expression matrices written for ESTIMATE")
