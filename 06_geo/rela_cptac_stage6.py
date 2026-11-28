"""Stage 6: A5 cross-cohort comparison, verification numbers, session info."""
import json
import pickle, sys, platform, subprocess
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')

with open(f"{INT}/stage1.pkl", "rb") as f:
    st = pickle.load(f)
data, rela_tables, ph_long = st["data"], st["rela_tables"], st["ph_long"]
with open(f"{INT}/stage4_data.pkl", "rb") as f:
    s4 = pickle.load(f)
data, a3 = s4["data"], s4["a3"]

# full coefficient dump for the key models
coef_rows = []
for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"]
    d = meta.copy()
    d["y"] = rela_tables[cohort]
    d["tumour"] = (d.tissue == "Tumour").astype(int)
    dA = d.dropna(subset=["y", "immune_prot", "stromal_prot"])
    fA = smf.ols("y ~ tumour + immune_prot + stromal_prot", data=dA).fit(cov_type="HC3")
    for t in fA.params.index:
        coef_rows.append(dict(cohort=cohort, model="A_all_samples", term=t,
                              estimate=fA.params[t], se=fA.bse[t], p=fA.pvalues[t]))
    dB = d[(d.tissue == "Tumour")].dropna(subset=["y", "purity_genomic", "immune_prot", "stromal_prot"])
    fB = smf.ols("y ~ purity_genomic + immune_prot + stromal_prot", data=dB).fit(cov_type="HC3")
    for t in fB.params.index:
        coef_rows.append(dict(cohort=cohort, model="B_tumours_only", term=t,
                              estimate=fB.params[t], se=fB.bse[t], p=fB.pvalues[t]))
    # unadjusted tissue effect on the Model C subsample (PDAC)
    if cohort == "PDAC":
        dC = d.dropna(subset=["y", "ImmuneScore", "StromalScore"])
        f0C = smf.ols("y ~ tumour", data=dC).fit()
        coef_rows.append(dict(cohort=cohort, model="C_subsample_unadjusted", term="tumour",
                              estimate=f0C.params["tumour"], se=f0C.bse["tumour"], p=f0C.pvalues["tumour"]))
        fC = smf.ols("y ~ tumour + ImmuneScore + StromalScore", data=dC).fit(cov_type="HC3")
        for t in fC.params.index:
            coef_rows.append(dict(cohort=cohort, model="C_estimate_covariates", term=t,
                                  estimate=fC.params[t], se=fC.bse[t], p=fC.pvalues[t]))
coefs = pd.DataFrame(coef_rows)
coefs.to_csv(f"{OUT}/A3_model_coefficients_full.csv", index=False)
print("=== full coefficients ===")
print(coefs.to_string(index=False))

# ---------- A5 summary ----------
a1 = pd.read_csv(f"{OUT}/A1_unadjusted_rela_tumour_vs_normal.csv")
a2 = pd.read_csv(f"{OUT}/A2_composition_tumour_vs_normal.csv")
a4 = pd.read_csv(f"{OUT}/A4_within_tumour_correlations.csv")

def g(df, **kw):
    m = pd.Series(True, index=df.index)
    for k, v in kw.items():
        m &= df[k] == v
    return df[m]

rows = []
for cohort in ["PDAC", "COAD"]:
    r1 = g(a1, cohort=cohort, analyte="RELA_total_protein").iloc[0]
    r2s = g(a2, cohort=cohort, score="stromal_prot").iloc[0]
    r2i = g(a2, cohort=cohort, score="immune_prot").iloc[0]
    adj = g(a3, cohort=cohort, outcome="RELA_total_protein", model="adjusted (tissue + protein immune/stromal)").iloc[0]
    un = g(a3, cohort=cohort, outcome="RELA_total_protein", model="unadjusted (tissue only)").iloc[0]
    # within-tumour concordance (marginal + partial, ssGSEA vs RELA total)
    w_m = g(a4, cohort=cohort, activity="ssGSEA_TNFA_NFKB", readout="RELA_total", partial=False)
    w_p = g(a4, cohort=cohort, activity="ssGSEA_TNFA_NFKB", readout="RELA_total", partial=True)
    rows.append(dict(
        cohort=cohort,
        unadjusted_tissue_effect=un.estimate, unadjusted_p=un.p,
        unadjusted_cliffs_delta=r1.cliffs_delta,
        adjusted_tissue_effect=adj.estimate, adjusted_p=adj.p,
        frac_remaining=adj.frac_of_unadjusted,
        composition_only_R2=adj.R2_composition_only,
        stromal_tumour_vs_normal_delta=r2s.cliffs_delta,
        immune_tumour_vs_normal_delta=r2i.cliffs_delta,
        ssGSEA_vs_RELA_protein_rho_marginal=(w_m.spearman_rho.iloc[0] if len(w_m) else np.nan),
        ssGSEA_vs_RELA_protein_rho_partial=(w_p.spearman_rho.iloc[0] if len(w_p) else np.nan),
    ))
a5 = pd.DataFrame(rows)
a5.to_csv(f"{OUT}/A5_cross_cohort_summary.csv", index=False)
print("=== A5 ===")
print(a5.to_string(index=False))

# ---------- session info ----------
import scipy, statsmodels, decoupler, matplotlib
info = {
    "python": sys.version.split()[0], "pandas": pd.__version__, "numpy": np.__version__,
    "scipy": scipy.__version__, "statsmodels": statsmodels.__version__,
    "decoupler": decoupler.__version__, "platform": platform.platform(),
    "data_sources": {
        "PDAC_proteome": "PDC000270 (CPTAC PDA Discovery Study - Proteome, TMT11, log2 ratio)",
        "PDAC_phospho": "LinkedOmics CPTAC-PDAC phosphoproteomics_site_level_MD_abundance (tumour 142 / normal 77 samples)",
        "PDAC_mRNA": "LinkedOmics CPTAC-PDAC mRNA_RSEM_UQ_log2 (tumour 140 / normal 21)",
        "PDAC_clinical": "LinkedOmics CPTAC-PDAC clinical_table_140 (histologic fractions incl. Neoplastic_cellularity)",
        "COAD_proteome": "PDC000116 (Prospective Colon PNNL Proteome Qeplus, TMT10, log2 ratio)",
        "COAD_phospho": "LinkedOmics CPTAC-COAD PNNL Phosphoproteome TMT site-level (tumour 97 / normal 100)",
        "COAD_mRNA": "LinkedOmics CPTAC-COAD UNC RNAseq RSEM_UQ_log2 (106 tumour samples)",
        "COAD_clinical": "LinkedOmics CPTAC-COAD clinical (consortium TumorPurity = ESTIMATE-derived)",
    },
    "estimate": "R tidyestimate 1.1.0 filter_common_genes(id=hgnc_symbol, find_alias=TRUE), then estimate_score(is_affymetrix=FALSE); purity = cos(0.6049872018 + 0.0001467884*ESTIMATE). Common-gene counts are determined by the runtime inputs, not hardcoded.",
    "nfkb_activity": "Primary ssGSEA: GSVA 2.0.0, alpha=0.25, HALLMARK_TNFA_SIGNALING_VIA_NFKB; the mean-rank score is a sensitivity analysis only. RELA: decoupler 2.2.0 ULM, DoRothEA A-C, min 5 targets.",
}
with open(f"{OUT}/session_info.json", "w") as f:
    json.dump(info, f, indent=1, default=str)
print("session info saved")
