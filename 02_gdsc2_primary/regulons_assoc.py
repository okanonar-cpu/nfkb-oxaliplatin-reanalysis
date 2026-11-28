# Regulon activities (decoupler 2.2.0 ULM; DoRothEA A-C and CollecTRI) on all
# 1,673 DepMap lines and the cohort table used by the later stages
# (Supplementary Methods S3). Association statistics are computed in primary_sheets.py.
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

import numpy as np, pandas as pd, decoupler as dc
from scipy import stats
import sys, json
np.random.seed(20261030)
OUT = str(OUT)

def sp(x, y):
    m = ~np.isnan(x) & ~np.isnan(y)
    return stats.spearmanr(x[m], y[m])

# ---------- load stage-01 scores and cohort table ----------
sc = pd.read_csv(f"{OUT}/ssgsea_scores_141.csv", index_col=0)
coh = pd.read_csv(f"{OUT}/cohort_table_raw.csv")
cohort71 = list(coh['ModelID'])
lin = coh.set_index('ModelID')['lineage']


d = coh.set_index('ModelID').copy()
d['pancreas'] = (d['lineage'] == 'Pancreas').astype(int)
d['sig'] = sc.loc[d.index, 'HALLMARK_TNFA_SIGNALING_VIA_NFKB'].values
d['antia'] = sc.loc[d.index, 'ANTIAPOP'].values
d['emt'] = sc.loc[d.index, 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION'].values
d['sig178'] = sc.loc[d.index, 'TNFA_178'].values
d['msi'] = ((d['lineage'] == 'Bowel') & (d['mutcount'] > 2000)).astype(int)
print("cohort table:", d.shape, " pancreas:", (d.pancreas==1).sum(), " bowel:", (d.pancreas==0).sum())

# ---------- regulon activities: decoupler 2.2.0 ulm, DoRothEA A-C ----------
# Activities are inferred on ALL 1,673 expression-profiled DepMap lines with
# the full 19,193-gene universe, then subset to the cohort (SM S3; SD
# Fig2a_3_SourceData header note). The RELA/NFKB1 regulons are the frozen
# mode/confidence-weighted tables shipped in data/ (SD sheet Regulons).
doro = pd.read_csv(ROOT / "data" / "dorothea_RELA_NFKB1_frozen.csv")
reg = doro[["source", "target", "weight"]]
print("DoRothEA RELA/NFKB1 edges:", len(reg))
expr = pd.read_csv(str(RAW / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"), index_col=0)
expr.columns = [c.split(" (")[0] for c in expr.columns]
print("expression universe:", expr.shape)
est = dc.mt.ulm(data=expr, net=reg, verbose=False)
a_all = est[0]
acts = a_all.loc[expr.index] if expr.index[0] in a_all.index else a_all.T
assert len(acts) == 1673 and acts.index.equals(expr.index)
acts.to_csv(f"{OUT}/dorothea_all1673.csv")
for tf in ["RELA", "NFKB1"]:
    d[tf] = acts.loc[d.index, tf].values
# CollecTRI sensitivity (frozen RELA/NFKB1 table, SD sheet Regulons)
ct = pd.read_csv(ROOT / "data" / "collectri_RELA_frozen.csv")[["source", "target", "weight"]]
est2 = dc.mt.ulm(data=expr, net=ct, verbose=False)
a2 = est2[0]
a2t = a2.loc[expr.index] if expr.index[0] in a2.index else a2.T
rela_col = [c for c in a2t.columns if "RELA" in str(c)]
d["RELA_CT"] = a2t.loc[d.index, rela_col[0]].values
print("CollecTRI RELA vs DoRothEA RELA rho:", sp(d["RELA_CT"].values, d["RELA"].values)[0])

d.to_csv(f"{OUT}/cohort_table.csv")
print("DONE 02 part A")
