"""Stage 4: A3 adjusted models, A4 within-tumour correlations, A5 comparison."""
import pickle, sys
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))
from rela_utils import cliff_delta, partial_spearman
import decoupler as dc

OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')

with open(f"{INT}/stage1.pkl", "rb") as f:
    st = pickle.load(f)
data, rela_tables, ph_long = st["data"], st["rela_tables"], st["ph_long"]
pdac_mrna_t, pdac_mrna_n = st["pdac_mrna"]
coad_mrna = st["coad_mrna"]
with open(f"{INT}/stage3_data.pkl", "rb") as f:
    data = pickle.load(f)["data"]

# ---------------- A3: adjusted models ----------------
def ols_row(model_name, cohort, outcome, formula, d, cov_kind):
    f = smf.ols(formula, data=d).fit(cov_type="HC3")
    term = "tumour" if "tumour" in formula else None
    out = dict(cohort=cohort, outcome=outcome, covariates=cov_kind, model=model_name,
               n=int(f.nobs), R2=f.rsquared)
    if term and term in f.params:
        out.update(term="tissue_type (Tumour vs Normal)", estimate=f.params[term],
                   se=f.bse[term], p=f.pvalues[term])
    else:
        out.update(term=";", estimate=np.nan, se=np.nan, p=np.nan)
    return out, f

a3_rows = []
model_fits = {}
for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"]
    rela = rela_tables[cohort]
    d = meta.copy()
    d["y"] = rela
    d["tumour"] = (d.tissue == "Tumour").astype(int)

    # Model A: all samples, protein composition
    dA = d.dropna(subset=["y", "immune_prot", "stromal_prot"])
    f0 = smf.ols("y ~ tumour", data=dA).fit()
    fA = smf.ols("y ~ tumour + immune_prot + stromal_prot", data=dA).fit(cov_type="HC3")
    fA0 = smf.ols("y ~ immune_prot + stromal_prot", data=dA).fit()
    unadj = f0.params["tumour"]
    for name, f in [("unadjusted (tissue only)", f0), ("adjusted (tissue + protein immune/stromal)", fA)]:
        r, _ = ols_row(name, cohort, "RELA_total_protein", "y ~ tumour" if "unadj" in name else "y ~ tumour + immune_prot + stromal_prot", dA, "protein")
        if "unadj" not in name:
            r["frac_of_unadjusted"] = f.params["tumour"] / unadj
            r["R2_composition_only"] = fA0.rsquared
        a3_rows.append(r)
    model_fits[(cohort, "A")] = (f0, fA, fA0)

    # Model B: tumours only, genomic/histological purity + protein composition
    dB = d[(d.tissue == "Tumour")].dropna(subset=["y", "purity_genomic", "immune_prot", "stromal_prot"])
    if len(dB) >= 20:
        fB = smf.ols("y ~ purity_genomic + immune_prot + stromal_prot", data=dB).fit(cov_type="HC3")
        for t in ["purity_genomic", "immune_prot", "stromal_prot"]:
            a3_rows.append(dict(cohort=cohort, outcome="RELA_total_protein", covariates="protein",
                                model="tumours-only (purity + immune + stromal)", term=t, n=int(fB.nobs),
                                R2=fB.rsquared, estimate=fB.params[t], se=fB.bse[t], p=fB.pvalues[t],
                                frac_of_unadjusted=np.nan, R2_composition_only=np.nan))
        model_fits[(cohort, "B")] = fB

    # Model C (PDAC only): ESTIMATE immune/stromal covariates on all samples with mRNA
    if cohort == "PDAC":
        dC = d.dropna(subset=["y", "ImmuneScore", "StromalScore"])
        fC = smf.ols("y ~ tumour + ImmuneScore + StromalScore", data=dC).fit(cov_type="HC3")
        r, _ = ols_row("adjusted (tissue + ESTIMATE immune/stromal)", cohort,
                       "RELA_total_protein", "y ~ tumour + ImmuneScore + StromalScore", dC, "estimate")
        r["frac_of_unadjusted"] = fC.params["tumour"] / unadj
        fC0 = smf.ols("y ~ ImmuneScore + StromalScore", data=dC).fit()
        r["R2_composition_only"] = fC0.rsquared
        a3_rows.append(r)
        model_fits[(cohort, "C")] = (fC, fC0)

    # phosphosites + phospho/total ratios (Model A covariates)
    ph = ph_long[cohort]
    meta2 = meta.copy()
    meta2["key"] = meta2.case_id.astype(str) + "|" + meta2.tissue
    rela_map = rela
    for site_can, g in ph.groupby("site_canonical"):
        if g.groupby("tissue").value.count().min() < 5:
            continue
        g2 = g.copy()
        g2["key"] = g2.case_id.astype(str) + "|" + g2.tissue
        vals = g2.set_index("key").value
        for outcome, yvals in [(f"RELA_phospho_{site_can}", meta2.key.map(vals)),
                               (f"RELA_pT_ratio_{site_can}", meta2.key.map(vals) - meta2.key.map(rela_map))]:
            dd = meta2.copy()
            dd["y"] = yvals
            dd["tumour"] = (dd.tissue == "Tumour").astype(int)
            ddA = dd.dropna(subset=["y", "immune_prot", "stromal_prot"])
            if ddA.tumour.nunique() < 2 or len(ddA) < 20:
                continue
            fu = smf.ols("y ~ tumour", data=ddA).fit()
            fa = smf.ols("y ~ tumour + immune_prot + stromal_prot", data=ddA).fit(cov_type="HC3")
            fc = smf.ols("y ~ immune_prot + stromal_prot", data=ddA).fit()
            a3_rows.append(dict(cohort=cohort, outcome=outcome, covariates="protein",
                                model="unadjusted (tissue only)", term="tissue_type (Tumour vs Normal)",
                                n=int(fu.nobs), R2=fu.rsquared, estimate=fu.params["tumour"],
                                se=fu.bse["tumour"], p=fu.pvalues["tumour"],
                                frac_of_unadjusted=np.nan, R2_composition_only=np.nan))
            a3_rows.append(dict(cohort=cohort, outcome=outcome, covariates="protein",
                                model="adjusted (tissue + protein immune/stromal)",
                                term="tissue_type (Tumour vs Normal)", n=int(fa.nobs), R2=fa.rsquared,
                                estimate=fa.params["tumour"], se=fa.bse["tumour"], p=fa.pvalues["tumour"],
                                frac_of_unadjusted=fa.params["tumour"] / fu.params["tumour"] if fu.params["tumour"] != 0 else np.nan,
                                R2_composition_only=fc.rsquared))

a3 = pd.DataFrame(a3_rows)
a3.to_csv(f"{OUT}/A3_adjusted_models.csv", index=False)
print("=== A3 ===")
print(a3.to_string(index=False))

with open(f"{INT}/stage4_data.pkl", "wb") as f:
    pickle.dump(dict(data=data, a3=a3), f)
print("saved stage4_data.pkl")
