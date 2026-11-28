"""Stage 5: A4 within-tumour NF-kB activity vs protein readouts; A5 cross-cohort."""
import pickle, sys, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))
from mean_rank import mean_rank_score
from rela_utils import partial_spearman
import decoupler as dc

OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')

with open(f"{INT}/stage1.pkl", "rb") as f:
    st = pickle.load(f)
pdac_mrna_t, pdac_mrna_n = st["pdac_mrna"]
coad_mrna = st["coad_mrna"]
with open(f"{INT}/stage4_data.pkl", "rb") as f:
    data = pickle.load(f)["data"]
rela_tables = st["rela_tables"]
ph_long = st["ph_long"]

# ---------- NF-kB activity from transcriptomics ----------
ROOT = Path(__file__).resolve().parents[1]
hall = pd.read_csv(ROOT/'data/hallmark_gene_definitions.csv')
tnfa_genes = set(hall.loc[hall['set'].eq('HALLMARK_TNFA_SIGNALING_VIA_NFKB'),'gene'])
net = pd.read_csv(ROOT/'data/dorothea_decoupler22_AC.csv')
net = net.loc[net.source.eq('RELA'),['source','target','weight']]
print("HALLMARK TNFA set:", len(tnfa_genes), "| DoRothEA regulons:", net.source.nunique())

for cohort,expr_t in [("PDAC",pdac_mrna_t),("COAD",coad_mrna)]:
    expr=expr_t.copy()
    expr.columns=[c.replace("_T","") for c in expr.columns]
    expr.to_csv(Path(INT)/f'{cohort}_tumour_expression.csv')
subprocess.run(['Rscript',str(ROOT/'06_geo/cptac_scores.R'),str(ROOT)],check=True)
activity = {}
crosscheck = []
for cohort, expr_t in [("PDAC", pdac_mrna_t), ("COAD", coad_mrna)]:
    expr = expr_t.copy()
    expr.columns = [c.replace("_T", "") for c in expr.columns]
    sc = mean_rank_score(expr, {"TNFA_NFKB": tnfa_genes})
    gsva = pd.read_csv(Path(INT)/f'{cohort}_gsva_tumour.csv',index_col=0).iloc[:,0]
    ulm, pvals = dc.mt.ulm(data=expr.T, net=net, tmin=5)
    rela_ulm = ulm["RELA"] if "RELA" in ulm.columns else ulm.loc["RELA"]
    act = pd.DataFrame({"ssGSEA_TNFA_NFKB": gsva, "RELA_ulm": rela_ulm,
                        "TNFA_mean_rank":sc["TNFA_NFKB"]})
    act.index.name = "case_id"
    activity[cohort] = act
    matched=act[['ssGSEA_TNFA_NFKB','TNFA_mean_rank']].dropna()
    crosscheck.append({'cohort/level':f'CPTAC {cohort} (tumours)','n':len(matched),
                      'spearman_rho_GSVA_vs_mean_rank':stats.spearmanr(matched.iloc[:,0],matched.iloc[:,1]).statistic})
    print(cohort, "activity scores:", act.shape, "cases:", act.index.nunique())

# ---------- A4: correlations within tumours ----------
a4_rows = []
same_subset_rows = []
for cohort in ["PDAC", "COAD"]:
    meta = data[cohort]["meta"]
    tum = meta[meta.tissue == "Tumour"].copy()
    act = activity[cohort]
    tum = tum.join(act, on="case_id")
    rela = rela_tables[cohort]
    tum["RELA_total"] = rela
    # phospho wide
    ph = ph_long[cohort]
    ph_t = ph[ph.tissue == "Tumour"]
    for site_can, g in ph_t.groupby("site_canonical"):
        tum[f"ph_{site_can}"] = tum.case_id.map(g.set_index("case_id").value)
        tum[f"ratio_{site_can}"] = tum[f"ph_{site_can}"] - tum["RELA_total"]
    readouts = ["RELA_total"] + [c for c in tum.columns if c.startswith(("ph_", "ratio_"))]
    for act_score in ["ssGSEA_TNFA_NFKB", "RELA_ulm", "TNFA_mean_rank"]:
        ps = []
        for ro in readouts:
            d = tum[[act_score, ro]].dropna()
            if len(d) < 15:
                continue
            r, p = stats.spearmanr(d[act_score], d[ro])
            ps.append(dict(cohort=cohort, activity=act_score, readout=ro, n=len(d),
                           spearman_rho=r, p=p))
        psdf = pd.DataFrame(ps)
        psdf["p_BH"] = np.nan
        psdf["partial"] = False
        psdf["note"] = "marginal"
        # BH within activity measure
        m = len(psdf)
        order = psdf.p.sort_values().index
        ranks = np.arange(1, m + 1)
        bh = psdf.loc[order, "p"].values * m / ranks
        bh = np.minimum.accumulate(bh[::-1])[::-1]
        psdf.loc[order, "p_BH"] = np.clip(bh, 0, 1)
        a4_rows.append(psdf)
        # partial correlations adjusting purity + immune + stromal (protein scores)
        cov = tum[["immune_prot", "stromal_prot", "purity_genomic"]].copy()
        cov.columns = ["cov_immune", "cov_stromal", "cov_purity"]
        for ro in readouts:
            d = tum[[act_score, ro]].join(cov).dropna()
            if len(d) < 15:
                continue
            r, p, n = partial_spearman(d[act_score], d[ro],
                                       d[["cov_purity", "cov_immune", "cov_stromal"]])
            a4_rows.append(pd.DataFrame([dict(cohort=cohort, activity=act_score, readout=ro,
                                              n=n, spearman_rho=r, p=p, p_BH=np.nan,
                                              partial=True, note="adjusted for purity + immune + stromal")]))
            # Prespecified marginal comparator on the *same* complete cases as
            # the adjusted PDAC RELA / S203-ratio model, not the full n=40 set.
            if cohort == "PDAC" and act_score == "RELA_ulm" and ro == "ratio_S203":
                mr, mp = stats.spearmanr(d[act_score], d[ro])
                same_subset_rows.append(dict(
                    cohort=cohort, activity=act_score, readout=ro, n=len(d),
                    spearman_rho=mr, p=mp, p_BH=mp, partial=False,
                    note="marginal in the same complete-case tumors as the adjusted model; single planned comparator"))
a4 = pd.concat(a4_rows, ignore_index=True)
# BH within (cohort, activity, marginal/partial) groups
def bh_group(g):
    ok = g.p.notna()
    m = ok.sum()
    if m == 0:
        return g
    order = g[ok].p.sort_values().index
    ranks = np.arange(1, m + 1)
    bh = g.loc[order, "p"].values * m / ranks
    bh = np.minimum.accumulate(bh[::-1])[::-1]
    g.loc[order, "p_BH"] = np.clip(bh, 0, 1)
    return g
a4 = a4.groupby(["cohort", "activity", "partial" if "partial" in a4.columns else "cohort"],
                group_keys=False).apply(bh_group)
a4["partial"] = a4.get("partial", False)
a4["partial"] = a4["partial"].fillna(False) if a4["partial"].dtype != object else a4["partial"]
a4.to_csv(f"{OUT}/A4_implementation_sensitivity.csv", index=False)
# Compare BH decisions in the same test families and complete-case populations.
keys = ["cohort", "readout", "partial"]
paired = a4[a4.activity.eq("ssGSEA_TNFA_NFKB")].merge(
    a4[a4.activity.eq("TNFA_mean_rank")], on=keys, suffixes=("_GSVA", "_mean_rank"),
    validate="one_to_one")
assert (paired.n_GSVA == paired.n_mean_rank).all()
paired["BH_decision_changed_at_005"] = (paired.p_BH_GSVA < .05) != (paired.p_BH_mean_rank < .05)
paired.to_csv(f"{OUT}/ssgsea_BH_decision_comparison.csv", index=False)
for row in crosscheck:
    cohort = row["cohort/level"].split()[1]
    tests = paired.loc[paired.cohort.eq(cohort)]
    row["note"] = (f"{len(tests)} matched tests; "
                   f"{int(tests.BH_decision_changed_at_005.sum())} BH decisions changed at 0.05")
a4 = a4.loc[~a4.activity.eq("TNFA_mean_rank")]
a4 = pd.concat([a4, pd.DataFrame(same_subset_rows)], ignore_index=True)
a4.to_csv(f"{OUT}/A4_within_tumour_correlations.csv", index=False)
pd.DataFrame(crosscheck).to_csv(f"{OUT}/ssgsea_implementation_comparison.csv",index=False)
print("=== A4 ===")
print(a4.to_string(index=False))

with open(f"{INT}/stage5_data.pkl", "wb") as f:
    pickle.dump(dict(activity=activity, a4=a4), f)
print("saved stage5_data.pkl")
