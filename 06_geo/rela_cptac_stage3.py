"""Stage 3 (final): composition, adjusted models, variance partitioning.
Design:
  - Purity (genomic/histological): PDAC = histologist Neoplastic_cellularity (tumours);
    COAD = consortium ESTIMATE-derived TumorPurity (tumours). Not applicable to normals.
  - Composition covariates available for ALL samples: protein-level immune/stromal
    marker scores from the PDC proteomes.
  - ESTIMATE (transcriptomic) as independent composition estimate.
  Models:
    A (all samples): y ~ tissue + immune_prot + stromal_prot
    B (tumours):     y ~ purity + immune_prot + stromal_prot
    C (PDAC only): y ~ tissue + ImmuneScore + StromalScore (no ESTIMATE purity term:
       the ESTIMATE purity formula is calibrated for Affymetrix data only)
"""
import pickle, sys
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))
from rela_utils import cliff_delta, partial_spearman

OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')

with open(f"{INT}/stage1.pkl", "rb") as f:
    st = pickle.load(f)
data, rela_tables, ph_long = st["data"], st["rela_tables"], st["ph_long"]
pdac_mrna_t, pdac_mrna_n = st["pdac_mrna"]
coad_mrna = st["coad_mrna"]

IMMUNE_MARKERS = ["PTPRC", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD79A", "MS4A1",
                  "HLA-DRA", "HLA-DRB1", "LCK", "CD68", "CD163", "FCGR3A", "LST1",
                  "AIF1", "IGLC1", "IGLC2", "IGLC3", "IGKC", "IGHG1", "IGHM", "CD14",
                  "NCAM1", "NKG7", "GZMB", "PRF1", "CD27", "CXCL9", "CXCL10"]
STROMAL_MARKERS = ["COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL5A2", "COL6A1", "COL6A2",
                   "COL6A3", "FN1", "VIM", "LUM", "DCN", "TAGLN", "ACTA2", "FAP",
                   "PDGFRB", "COL4A1", "COL4A2", "BGN", "THBS2", "SPARC", "MMP2", "CAV1"]

# ---------- protein-level composition scores ----------
for cohort in ["PDAC", "COAD"]:
    prot = data[cohort]["prot"]
    meta = data[cohort]["meta"].copy()
    imm_genes = [g for g in IMMUNE_MARKERS if g in prot.index]
    strk_genes = [g for g in STROMAL_MARKERS if g in prot.index]
    meta["immune_prot"] = prot.loc[imm_genes].median()
    meta["stromal_prot"] = prot.loc[strk_genes].median()
    data[cohort]["meta"] = meta
    print(cohort, "immune markers used:", len(imm_genes), "stromal:", len(strk_genes))

# ---------- ESTIMATE ----------
est = {}
for cohort in ["PDAC", "COAD"]:
    e = pd.read_csv(f"{INT}/{cohort}_estimate.csv", index_col=0)
    e.columns = ["StromalScore", "ImmuneScore", "ESTIMATEScore"]
    if cohort == "PDAC":
        e["case_id"] = e.index.str.replace("_[TN]$", "", regex=True)
        e["tissue"] = np.where(e.index.str.endswith("_T"), "Tumour", "Normal")
    else:
        e["case_id"] = e.index
        e["tissue"] = "Tumour"  # COAD mRNA samples are tumours (clinical table annotates
        # them with tumour-only attributes: stage, CMS, consortium TumorPurity)
    est[cohort] = e

# ---------- genomic/histological purity ----------
pdac_clin = pd.read_csv(f"{CPT}/pdac_clinical.tsv".replace("{CPT}", "work/cptac"),
                        sep="\t", index_col=0) if False else pd.read_csv("work/cptac/pdac_clinical.tsv", sep="\t", index_col=0)
pdac_purity = pd.to_numeric(pdac_clin["Neoplastic_cellularity"], errors="coerce")
pdac_stromal_hist = pd.to_numeric(pdac_clin["Stromal_fraction"], errors="coerce")
pdac_inflam = pd.to_numeric(pdac_clin["Inflammation_fraction"], errors="coerce")
coad_clin = pd.read_csv("work/cptac/coad_clinical.tsv", sep="\t", index_col=0)
coad_purity = pd.to_numeric(coad_clin.loc["TumorPurity"], errors="coerce")

for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"].copy()
    e = est[cohort]
    # merge ESTIMATE per (case, tissue) for PDAC; per case (tumour) for COAD
    if cohort == "PDAC":
        meta = meta.reset_index().merge(
            e.reset_index()[["case_id", "tissue", "StromalScore", "ImmuneScore", "ESTIMATEScore"]],
            on=["case_id", "tissue"], how="left").set_index("index")
        meta["purity_genomic"] = meta.case_id.map(pdac_purity)
        meta["stromal_hist"] = meta.case_id.map(pdac_stromal_hist)
        meta["inflammation_hist"] = meta.case_id.map(pdac_inflam)
        # histological fractions describe the TUMOUR specimen: blank on normals
        meta.loc[meta.tissue == "Normal", ["purity_genomic", "stromal_hist", "inflammation_hist"]] = np.nan
    else:
        er = e.reset_index()[["case_id", "StromalScore", "ImmuneScore",
                              "ESTIMATEScore"]].copy()
        er["case_id"] = er.case_id.astype(str)
        meta["case_id"] = meta.case_id.astype(str)
        meta = meta.join(er.set_index("case_id"), on="case_id", rsuffix="_est")
        # COAD mRNA is tumour-only: blank ESTIMATE on normal rows
        meta.loc[meta.tissue == "Normal", ["StromalScore", "ImmuneScore", "ESTIMATEScore"]] = np.nan
        meta["purity_genomic"] = meta.case_id.map(coad_purity)
        # consortium TumorPurity is a TUMOUR attribute: blank on normals
        meta.loc[meta.tissue == "Normal", "purity_genomic"] = np.nan
    data[cohort]["meta"] = meta
    print(cohort, "meta:", meta.shape,
          "| ESTIMATE non-null:", meta.ESTIMATEScore.notna().sum(),
          "| genomic purity non-null:", meta.purity_genomic.notna().sum())

# ---------- A2 table ----------
a2_rows = []
for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"]
    for score in ["ImmuneScore", "StromalScore", "immune_prot", "stromal_prot",
                  "purity_genomic", "stromal_hist", "inflammation_hist"]:
        if score not in meta.columns:
            continue
        t = meta[meta.tissue == "Tumour"][score]
        n = meta[meta.tissue == "Normal"][score]
        if len(t.dropna()) < 5 or len(n.dropna()) < 5:
            a2_rows.append(dict(cohort=cohort, score=score, n_tumour=t.notna().sum(),
                                n_normal=n.notna().sum(), median_tumour=np.nan,
                                median_normal=np.nan, diff=np.nan, cliffs_delta=np.nan,
                                wilcoxon_p=np.nan, note="comparison not available"))
            continue
        mw = stats.mannwhitneyu(t.dropna(), n.dropna())
        a2_rows.append(dict(cohort=cohort, score=score, n_tumour=t.notna().sum(),
                            n_normal=n.notna().sum(), median_tumour=t.median(),
                            median_normal=n.median(), diff=t.median() - n.median(),
                            cliffs_delta=cliff_delta(t.dropna().values, n.dropna().values),
                            wilcoxon_p=mw.pvalue, note=""))
a2 = pd.DataFrame(a2_rows)
a2.to_csv(f"{OUT}/A2_composition_tumour_vs_normal.csv", index=False)
print("=== A2 ===")
print(a2.to_string(index=False))

# 2b: genomic purity vs ESTIMATE purity (tumours)
corr_rows = []
for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"]
    tum = meta[meta.tissue == "Tumour"]
    pairs = [("ImmuneScore", "immune_prot", "ESTIMATE immune vs protein immune"),
             ("StromalScore", "stromal_prot", "ESTIMATE stromal vs protein stromal"),
             ("purity_genomic", "stromal_prot", "genomic purity vs protein stromal (tumours)"),
             ("stromal_hist", "stromal_prot", "histologic stromal fraction vs protein stromal (PDAC tumours)"),
             ("inflammation_hist", "immune_prot", "histologic inflammation vs protein immune (PDAC tumours)")]
    for a, b, lab in pairs:
        if a not in tum.columns:
            continue
        d = tum[[a, b]].dropna()
        if len(d) < 10:
            continue
        r, p = stats.spearmanr(d[a], d[b])
        corr_rows.append(dict(cohort=cohort, comparison=lab, x=a, y=b, n=len(d),
                              spearman_rho=r, p=p))
corr = pd.DataFrame(corr_rows)
corr.to_csv(f"{OUT}/A2b_purity_and_composition_correlations.csv", index=False)
print("=== A2b ===")
print(corr.to_string(index=False))

with open(f"{INT}/stage3_data.pkl", "wb") as f:
    pickle.dump(dict(data=data, est=est), f)
print("saved stage3_data.pkl")
