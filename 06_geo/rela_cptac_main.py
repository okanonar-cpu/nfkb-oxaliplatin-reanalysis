"""CPTAC RELA composition analysis: PDAC (PDC000270/271) + COAD (PDC000116/117).
Proteomics from PDC; phosphoproteomics from LinkedOmics (RELA absent from PDC
phospho matrices); transcriptomics from LinkedOmics. Outputs to
results/rela_cptac/ and work/cptac/interim/."""
import json, os, re, sys
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))

CPT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac')
OUT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac_results')
INT = str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'cptac' / 'interim')
os.makedirs(OUT, exist_ok=True)
os.makedirs(INT, exist_ok=True)

HOTSPOTS = set()  # not used here

# ---------- helpers ----------
def load_pdc_matrix(path):
    m = json.load(open(path))
    cols = [c.split(":")[1] for c in m[0][1:]]
    df = pd.DataFrame([r[1:] for r in m[1:]], index=[r[0] for r in m[1:]], columns=cols)
    return df.apply(pd.to_numeric, errors="coerce")

def cliff_delta(x, y):
    """Cliff's delta for x (tumour) vs y (normal)."""
    nx, ny = len(x), len(y)
    gt = sum((xi > y).sum() for xi in x)
    lt = sum((xi < y).sum() for xi in x)
    return (gt - lt) / (nx * ny)

def two_group_tests(tum, nor):
    tum, nor = tum.dropna(), nor.dropna()
    n1, n2 = len(tum), len(nor)
    mw = stats.mannwhitneyu(tum, nor, alternative="two-sided")
    tt = stats.ttest_ind(tum, nor, equal_var=False)
    return dict(n_tumour=n1, n_normal=n2, median_tumour=tum.median(),
                median_normal=nor.median, median_diff=tum.median() - nor.median(),
                cliffs_delta=cliff_delta(tum.values, nor.values),
                wilcoxon_p=mw.pvalue, ttest_p=tt.pvalue)

def partial_spearman(x, y, cov):
    """Spearman-based partial correlation: rank-transform all, residualize, Pearson on residuals."""
    df = pd.concat([x.rank(), y.rank(), cov.rank()], axis=1).dropna()
    df.columns = ["x", "y", *cov.columns]
    if len(df) < 10:
        return np.nan, np.nan, len(df)
    import statsmodels.api as sm
    rx = sm.OLS(df.x, sm.add_constant(df[cov.columns.tolist()])).fit().resid
    ry = sm.OLS(df.y, sm.add_constant(df[cov.columns.tolist()])).fit().resid
    r, p = stats.pearsonr(rx, ry)
    return r, p, len(df)

# ---------- load PDC proteomes + case maps ----------
data = {}
for cohort, prot, cases in [("PDAC", "pdac_proteome", "pdac_proteome"),
                            ("COAD", "coad_proteome", "coad_proteome")]:
    prot_df = load_pdc_matrix(f"{CPT}/{prot}_matrix.json")
    cj = json.load(open(f"{CPT}/{cases}_cases.json"))
    amap = {}
    for case in cj:
        for s in case["samples"]:
            tis = "Tumour" if "Tumor" in s["sample_type"] else "Normal"
            for a in s["aliquots"]:
                amap[a["aliquot_submitter_id"]] = (case["case_submitter_id"], tis)
    # columns are aliquot submitter ids (possibly truncated UUID prefix for COAD)
    colmap = {}
    for c in prot_df.columns:
        if c in amap:
            colmap[c] = amap[c]
        else:  # COAD columns are truncated UUID prefixes
            hits = [k for k in amap if k.startswith(c.rstrip("_D2")[:20])]
            if len(hits) == 1:
                colmap[c] = amap[hits[0]]
    prot_df = prot_df[[c for c in prot_df.columns if c in colmap]]
    meta = pd.DataFrame({c: colmap[c] for c in prot_df.columns},
                        index=["case_id", "tissue"]).T
    data[cohort] = dict(prot=prot_df, meta=meta)
    print(f"{cohort} proteome: {prot_df.shape[0]} genes x {prot_df.shape[1]} aliquots "
          f"({(meta.tissue=='Tumour').sum()} tumour / {(meta.tissue=='Normal').sum()} normal), "
          f"unmapped columns dropped: {len(load_pdc_matrix(f'{CPT}/{prot}_matrix.json').columns)-prot_df.shape[1]}")

# ---------- load LinkedOmics phospho ----------
# PDAC: gene rows x case columns, separate tumour/normal files
def load_lo_tsv(path):
    d = pd.read_csv(path, sep="\t", index_col=0)
    return d

pdac_ph_t = load_lo_tsv(f"{CPT}/pdac_phospho_lo_tumor.tsv")
pdac_ph_n = load_lo_tsv(f"{CPT}/pdac_phospho_lo_normal.tsv")
print("PDAC phospho LO: tumour", pdac_ph_t.shape, "normal", pdac_ph_n.shape)

# COAD: transposed (row1 = sample ids); site rows
coad_ph_t = pd.read_csv(f"{CPT}/coad_phospho_lo_tumor.tsv", sep="\t", index_col=0)
coad_ph_n = pd.read_csv(f"{CPT}/coad_phospho_lo_normal.tsv", sep="\t", index_col=0)
print("COAD phospho LO: tumour", coad_ph_t.shape, "normal", coad_ph_n.shape)

# ---------- RELA sites ----------
# PDAC site labels: NP_001138610.1_Sxxx (isoform) -> canonical Q04206 numbering
ISO2CAN = {"S45": "S45", "S200": "S203", "S202": "S205", "S235": "S238",
           "S334": "S337", "S335": "S338"}
pdac_rela_ph = pd.concat([pdac_ph_t[pdac_ph_t.Gene == "RELA"],
                          pdac_ph_n[pdac_ph_n.Gene == "RELA"]], axis=1)
# deduplicate columns (cases appearing in both files)
pdac_rela_ph = pdac_rela_ph.loc[:, ~pdac_rela_ph.columns.duplicated()]
coad_rela_ph_t = coad_ph_t[coad_ph_t.index.str.startswith("RELA_")]
coad_rela_ph_n = coad_ph_n[coad_ph_n.index.str.startswith("RELA_")]
coad_rela_ph = pd.concat([coad_rela_ph_t, coad_rela_ph_n], axis=1)
coad_rela_ph = coad_rela_ph.loc[:, ~coad_rela_ph.columns.duplicated()]
print("PDAC RELA phosphosite rows:", list(pdac_rela_ph.index))
print("COAD RELA phosphosite rows:", list(coad_rela_ph.index))

# ---------- build analysis tables ----------
# RELA total protein per sample (case-level; one aliquot per case per tissue)
rela_tables = {}
for cohort in ["PDAC", "COAD"]:
    d = data[cohort]
    rela = d["prot"].loc["RELA"]
    rela_tables[cohort] = rela

# phospho matrices keyed by case: PDAC columns are case ids; COAD columns are case ids
# tissue annotation: PDAC from file origin; COAD from file origin
ph_long = {}
for cohort in ["PDAC", "COAD"]:
    rows = []
    if cohort == "PDAC":
        for tissue, df in [("Tumour", pdac_ph_t), ("Normal", pdac_ph_n)]:
            sub = df[df.Gene == "RELA"].drop(columns=["Gene", "Peptide"], errors="ignore")
            for site in sub.index:
                for case, val in sub.loc[site].items():
                    if case == "Gene" or pd.isna(val):
                        continue
                    rows.append(dict(case_id=case, tissue=tissue, site=site, value=float(val)))
    else:
        for tissue, df in [("Tumour", coad_ph_t), ("Normal", coad_ph_n)]:
            sub = df[df.index.str.startswith("RELA_")]
            for site in sub.index:
                for case, val in sub.loc[site].items():
                    if pd.isna(val):
                        continue
                    rows.append(dict(case_id=case, tissue=tissue, site=site, value=float(val)))
    ph_long[cohort] = pd.DataFrame(rows)
    print(cohort, "RELA phospho long:", ph_long[cohort].shape,
          "cases:", ph_long[cohort].case_id.nunique())

# canonical site names
def canon(site):
    m = re.match(r"NP_\d+\.\d+_(S\d+)", site)
    if m:
        return ISO2CAN.get(m.group(1), m.group(1))
    m = re.match(r"RELA_(S\d+)", site)
    if m:
        return m.group(1)
    return site

for cohort in ["PDAC", "COAD"]:
    ph_long[cohort]["site_canonical"] = ph_long[cohort].site.map(canon)

# ---------- mRNA ----------
pdac_mrna_t = load_lo_tsv(f"{CPT}/pdac_mrna_tumor.tsv")
pdac_mrna_n = load_lo_tsv(f"{CPT}/pdac_mrna_normal.tsv")
coad_mrna = load_lo_tsv(f"{CPT}/coad_mrna_tumor.tsv")
print("PDAC mRNA tumour", pdac_mrna_t.shape, "normal", pdac_mrna_n.shape)
print("COAD mRNA", coad_mrna.shape)

# save interim state for stage-2 script
import pickle
with open(f"{INT}/stage1.pkl", "wb") as f:
    pickle.dump(dict(data=data, rela_tables=rela_tables, ph_long=ph_long,
                     pdac_mrna=(pdac_mrna_t, pdac_mrna_n), coad_mrna=coad_mrna), f)
print("stage1 saved")
