"""Patient-paired CPTAC sensitivities, recomputed from this-run PDC measurements."""
from pathlib import Path
import pickle
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[1]


def main():
    with (ROOT / "work/cptac/interim/stage1.pkl").open("rb") as f:
        raw = pickle.load(f)
    with (ROOT / "work/cptac/interim/stage4_data.pkl").open("rb") as f:
        scored = pickle.load(f)
    rows, phospho, fits = [], [], []
    for cohort in ["PDAC", "COAD"]:
        d = scored["data"][cohort]["meta"].copy()
        d["y"] = raw["rela_tables"][cohort]
        # Aggregate technical aliquots, if any, within patient and tissue.
        d = d.groupby(["case_id", "tissue"], sort=True)[
            ["y", "immune_prot", "stromal_prot"]].mean().reset_index()
        wide = d.pivot(index="case_id", columns="tissue", values="y").dropna()
        delta = wide.Tumour - wide.Normal
        rows.append(dict(
            cohort=cohort, outcome="RELA_total_protein",
            analysis="paired Wilcoxon signed-rank (median tumor-minus-normal difference)",
            n_pairs=len(wide), statistic="median_diff", value=delta.median(),
            SE=np.nan, p=stats.wilcoxon(wide.Tumour, wide.Normal).pvalue))
        matched = d.loc[d.case_id.isin(wide.index)].dropna().copy()
        assert matched.groupby("case_id").size().eq(2).all()
        matched["tumour"] = matched.tissue.eq("Tumour").astype(int)
        formula = "y ~ tumour + immune_prot + stromal_prot"
        model = smf.mixedlm(formula, matched, groups=matched.case_id)
        mixed = None
        for method in ["lbfgs", "powell"]:
            try:
                with warnings.catch_warnings(record=True) as caught:
                    trial = model.fit(reml=True, method=method, maxiter=2000, disp=False)
                fits.append(dict(cohort=cohort, method=method, REML=True,
                                 converged=bool(trial.converged),
                                 log_likelihood=trial.llf,
                                 random_intercept_variance=trial.cov_re.iloc[0, 0],
                                 warnings=" | ".join(str(w.message) for w in caught)))
                if trial.converged:
                    mixed = trial
                    break
            except (ValueError, np.linalg.LinAlgError) as e:
                fits.append(dict(cohort=cohort, method=method, converged=False, warnings=str(e)))
        if mixed is None:
            raise RuntimeError(f"No converged paired mixed model for {cohort}")
        cluster = smf.ols(formula, matched).fit(
            cov_type="cluster", cov_kwds={"groups": matched.case_id})
        for label, fit in [
            ("mixed model: tissue + protein immune/stromal + (1|patient)", mixed),
            ("OLS tissue + protein immune/stromal, patient-clustered SE", cluster),
        ]:
            rows.append(dict(
                cohort=cohort, outcome="RELA_total_protein", analysis=label,
                n_pairs=matched.case_id.nunique(), statistic="tissue_type (Tumor vs Normal)",
                value=fit.params.tumour, SE=fit.bse.tumour, p=fit.pvalues.tumour))
        ph = raw["ph_long"][cohort]
        for site, g in ph.groupby("site_canonical", sort=True):
            pw = g.pivot_table(index="case_id", columns="tissue", values="value").dropna()
            if {"Tumour", "Normal"}.issubset(pw) and len(pw) >= 5:
                phospho.append(dict(cohort=cohort, site=site, n_pairs=len(pw),
                                    median_difference=(pw.Tumour-pw.Normal).median(),
                                    p=stats.wilcoxon(pw.Tumour, pw.Normal).pvalue))
    out = ROOT / "work/cptac_results"
    pd.DataFrame(rows).to_csv(out / "paired_tumor_normal.csv", index=False)
    pd.DataFrame(phospho).to_csv(out / "paired_phosphosites.csv", index=False)
    pd.DataFrame(fits).to_csv(out / "paired_model_diagnostics.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
