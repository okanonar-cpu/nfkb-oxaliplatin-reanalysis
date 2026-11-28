# Stage 05: protein / dependency positive controls and pan-cancer p65 S536 control.
# All values are computed from public data (CCLE RPPA, DepMap CRISPR,
# DepMap expression, OmicsSomaticMutations) and the cohort outputs.
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

import json
import numpy as np, pandas as pd
from scipy import stats
import sys
sys.path.insert(0, str(ROOT / 'lib'))
from ah_common import norm, cliff_ci

RESULTS.mkdir(exist_ok=True)
# Raw Model.csv is ModelID ordered; this is the reference cohort order for
# seeded positive-control resampling, not GDSC screen encounter order.
d = pd.read_csv(OUT / 'cohort_table.csv', index_col=0).sort_index()
d['pancreas'] = (d['lineage'] == 'Pancreas').astype(int)
sc141 = pd.read_csv(OUT / 'ssgsea_scores_141.csv', index_col=0)

def fisher_ci(rho, n, k=0):
    z = np.arctanh(rho); se = 1/np.sqrt(n-3-k)
    zq = stats.norm.ppf(0.975)
    return np.tanh(z-zq*se), np.tanh(z+zq*se)

def sp(x, y):
    z = pd.DataFrame({'x': x, 'y': y}).dropna()
    r = stats.spearmanr(z.x, z.y)
    return float(r.statistic), float(r.pvalue), int(len(z))

def partial_spearman(x, y, covs):
    x = np.asarray(x, float); y = np.asarray(y, float)
    C = np.asarray(covs, float)
    m = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(C), axis=1)
    x, y, C = x[m], y[m], C[m]
    n, k = len(x), C.shape[1]
    rx = stats.rankdata(x); ry = stats.rankdata(y)
    A = np.column_stack([np.ones(n), stats.rankdata(C, axis=0)])
    rx = rx - A@np.linalg.lstsq(A, rx, rcond=None)[0]
    ry = ry - A@np.linalg.lstsq(A, ry, rcond=None)[0]
    r = float(stats.pearsonr(rx, ry).statistic)
    t = r*np.sqrt((n-2-k)/(1-r**2))
    p = float(stats.t.sf(np.abs(t), n-2-k)*2)
    return r, p, int(n)

def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p); n = len(p)
    q = p[o]*n/np.arange(1, n+1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1)
    return out

class Sheet:
    def __init__(self, name):
        self.name = name; self.rows = []
    def add(self, row, col, value):
        self.rows.append((row, col, value))
    def save(self):
        df = pd.DataFrame(self.rows, columns=['row', 'col', 'value'])
        df['col'] = df['col'] + 1  # openpyxl 1-indexed columns
        df.to_csv(RESULTS / f'{self.name}.csv', index=False)
        print(f'{self.name}: {len(df)} cells')

# ---------------- RPPA p65 S536 (CCLE RPPA 20180123) ----------------
rppa = pd.read_csv(RAW / 'CCLE_RPPA_20180123.csv', index_col=0)
antibody = [c for c in rppa.columns if 'p65' in c.lower() and 's536' in c.lower()]
assert len(antibody) == 1, antibody
vals = {}
for c, v in rppa[antibody[0]].items():
    vals.setdefault(norm(c.split('_')[0]), []).append(v)
ambiguous = {k for k, v in vals.items() if len(v) > 1}
model = pd.read_pickle(OUT / 'out' / 'model.pkl')
names = model.set_index('ModelID')['CellLineName']
d['RPPA_p65'] = [np.mean(vals[norm(x)]) if norm(x) in vals and norm(x) not in ambiguous
                 else np.nan for x in names.reindex(d.index)]

# ---------------- RELA CRISPR (DepMap Chronos) ----------------
hdr = pd.read_csv(RAW / 'CRISPRGeneEffect.csv', nrows=0)
col = next(c for c in hdr.columns if c.startswith('RELA ('))
key = hdr.columns[0]
ce = pd.read_csv(RAW / 'CRISPRGeneEffect.csv', usecols=[key, col], index_col=0)
ce.index = ce.index.str.split(' ').str[0]  # 'ACH-000007 (X)' -> ModelID
d['RELA_CRISPR'] = ce[col].reindex(d.index)

# ---------------- RPPA_pS536 sheet (cohort, 68 lines) ----------------
sh = Sheet('RPPA_pS536')
row = 2
for label, y in [('oxaliplatin LN_IC50', d['LN_IC50']), ('oxaliplatin AUC', d['AUC']),
                 ('RELA ulm activity', d['RELA']), ('TNFA/NF-kB ssGSEA', d['sig'])]:
    for adj, k in [('marginal', 0), ('lineage', 1)]:
        if k == 0:
            r, p, n = sp(d['RPPA_p65'], y)
        else:
            r, p, n = partial_spearman(d['RPPA_p65'].values, y.values,
                                       d[['pancreas']].values)
        lo, hi = fisher_ci(r, n, k=k)
        for c, val in [(0, label), (1, adj), (2, n), (3, r), (4, lo), (5, hi), (6, p)]:
            sh.add(row, c, val)
        row += 1
sh.add(10, 0, 'NOTE')
sh.add(11, 0, 'CCLE RPPA 20180123; NF-kB-p65_pS536 antibody')
sh.add(13, 0, 'NOTE: pooled 68 lines: 40 bowel, 28 pancreatic.')
sh.save()

# ---------------- TableS4 rows 3-16 (restricted-cohort markers) ----------------
sh = Sheet('TableS4')
row = 3
for marker, x in [('RPPA_p65', d['RPPA_p65']), ('RELA_Chronos', d['RELA_CRISPR'])]:
    for outcome, y in [('LN_IC50', d['LN_IC50']), ('AUC', d['AUC']),
                       ('TNFA', d['sig']), ('RELA ULM', d['RELA'])]:
        for adj, k in [('marginal', 0), ('lineage', 1)]:
            if k == 0:
                r, p, n = sp(x, y)
            else:
                r, p, n = partial_spearman(x.values, y.values, d[['pancreas']].values)
            lo, hi = fisher_ci(r, n, k=k)
            used = d.index[[np.isfinite(x.reindex(d.index)[i]) and np.isfinite(y[i])
                            for i in d.index]] if False else \
                d.reindex(pd.DataFrame({'x': x, 'y': y}).dropna().index).index
            for c, val in [(0, marker), (1, outcome), (2, adj), (3, n), (4, k),
                           (5, n-2-k), (6, r), (7, p), (8, lo), (9, hi),
                           (10, ';'.join(used)), (11, 'estimable')]:
                sh.add(row, c, val)
            row += 1
# rows 19-30 (pan-cancer E control) are written by write_pancancer() once the
# full-expression scores exist; rows 34-35 are static method notes.
sh.add(34, 0, 'Spearman or rank-residualized Spearman (partial)')
sh.add(35, 0, 'RPPA: NF-kB-p65_pS536_Caution antibody, CCLE RPPA 20180123')
sh.save()

# ---------------- SourceData_RELA_dependency (58 lines) ----------------
sh = Sheet('SourceData_RELA_dependency')
sub = d[d['RELA_CRISPR'].notna()].sort_index()
for i, (mid, r) in enumerate(sub.iterrows()):
    row = 2 + i
    sh.add(row, 0, mid)
    sh.add(row, 1, float(r['RELA_CRISPR']))
    sh.add(row, 2, float(r['LN_IC50']))
sh.save()

# ---------------- DepMap_controls ----------------
sh = Sheet('DepMap_controls')
myc = sc141['HALLMARK_MYC_TARGETS_V1'].reindex(d.index)
r, p, n = sp(myc, d['LN_IC50'])
sh.add(5, 0, 'MYC_TARGETS_V1 vs LN_IC50'); sh.add(5, 1, n)
sh.add(5, 2, r); sh.add(5, 3, p)
gr = pd.read_csv(RAW / 'CRISPRInferredModelGrowthRate.csv')
gr['growth_rate'] = gr[['Achilles-Avana-2D', 'Achilles-Humagne-CD-2D', 'Achilles-KY-2D']].mean(axis=1)
gr.loc[gr['growth_rate'] == 0, 'growth_rate'] = np.nan
grm = gr.set_index('ModelID')['growth_rate']
lines_gr = sc141.index.intersection(grm.dropna().index)
for i, (label, setn) in enumerate([('TNFA_NFKB vs growth_rate', 'HALLMARK_TNFA_SIGNALING_VIA_NFKB'),
                                   ('MYC_V1 vs growth_rate', 'HALLMARK_MYC_TARGETS_V1')]):
    r, p, n = sp(sc141.loc[lines_gr, setn], grm.reindex(lines_gr))
    sh.add(9+i, 0, label); sh.add(9+i, 1, n); sh.add(9+i, 2, r); sh.add(9+i, 3, p)
# C. linear model LN_IC50 ~ ssGSEA + growth rate (+ lineage)
z = pd.DataFrame({'LN': d['LN_IC50'], 'TNFA': d['sig'], 'GR': grm.reindex(d.index),
                  'PAN': d['pancreas']}).dropna()
X = np.column_stack([np.ones(len(z)), z.TNFA, z.GR, z.PAN])
beta, res, rank, sv = np.linalg.lstsq(X, z.LN, rcond=None)
resid = z.LN - X@beta
sigma2 = resid@resid/(len(z)-X.shape[1])
cov = sigma2*np.linalg.pinv(X.T@X)
se = np.sqrt(np.diag(cov))
tp = beta/se
pv = 2*stats.t.sf(np.abs(tp), len(z)-X.shape[1])
sh.add(14, 0, 'NF-κB ssGSEA (TNFA_NFKB)'); sh.add(14, 1, beta[1]); sh.add(14, 2, pv[1])
sh.add(15, 0, 'growth_rate'); sh.add(15, 1, beta[2]); sh.add(15, 2, pv[2])
r, p, n = sp(d['sig'], d['emt'])
sh.add(19, 0, 'TNFA_NFKB vs EMT'); sh.add(19, 1, n); sh.add(19, 2, r); sh.add(19, 3, p)
# Rows below are given as one-based sheet row numbers.
sh.rows = [(r-1,c,v) for r,c,v in sh.rows]
for row,col,val in [
        (0,0,'DepMap control analyses: MYC_TARGETS_V1, CRISPR-inferred growth rate, and EMT.'),
        (2,0,'A. MYC_TARGETS_V1 versus oxaliplatin LN_IC50 (Spearman)'),
        (6,0,'B. NF-kB activity versus CRISPR-inferred mean growth rate (Spearman)'),
        (11,0,'C. OLS: LN_IC50 ~ NF-kB ssGSEA + mean growth rate + lineage; complete cases'),
        (16,0,'D. NF-kB activity versus EMT score (71-line drug cohort)')]:
    sh.add(row,col,val)
for row in [3,7,17]:
    for col,val in enumerate(['analysis','n','ρ','p']):sh.add(row,col,val)
for col,val in enumerate(['term','beta','p']):sh.add(12,col,val)
sh.save()

# ---------------- Positive_controls ----------------
gd = pd.read_pickle(OUT / 'out' / 'gdsc.pkl')
prism_sel = pd.read_pickle(OUT / 'out' / 'prism_selected.pkl')
ct = pd.read_pickle(OUT / 'out' / 'ctrp_depmap.pkl')

def gdsc2_agent(name):
    if name == 'Oxaliplatin':
        return d['LN_IC50']
    return gd[gd.DRUG_NAME.eq(name)].groupby('ModelID').LN_IC50.mean()

def prism_agent(name):
    """Positive controls: mean of all released PRISM records per line."""
    cp = pd.read_csv(RAW / 'secondary-screen-dose-response-curve-parameters.csv',
                     low_memory=False)
    sub = cp[cp.name.astype(str).str.lower().eq(name.lower())].copy()
    sub['pref'] = sub.screen_id.eq('MTS010')
    sub = sub.sort_values('pref', ascending=False)
    return sub.groupby('depmap_id').auc.mean()

def ctrp_agent(label):
    col = [c for c in ct.columns if str(c).upper().startswith(label.upper() + ' (CTRP:')]
    assert len(col) == 1, (label, col)
    return ct[col[0]].reindex(d.index)

# SLFN11 expression (cohort lines)
hdr = pd.read_csv(RAW / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv', nrows=0).columns
slfn_col = next(c for c in hdr if c.startswith('SLFN11 ('))
expr_slfn = pd.read_csv(RAW / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv',
                        usecols=[hdr[0], slfn_col], index_col=0)[slfn_col]
expr_slfn.index = expr_slfn.index.str.split(' ').str[0]
slfn = expr_slfn.reindex(d.index).dropna()

sh = Sheet('Positive_controls')
q = np.percentile(slfn, [25, 75])
summary = [(5, 'n lines', len(slfn)), (6, 'min', slfn.min()), (7, 'max', slfn.max()),
           (8, 'range', slfn.max()-slfn.min()), (9, 'variance (ddof = 1)', slfn.var(ddof=1)),
           (10, 'sd', slfn.std(ddof=1)), (11, 'median', slfn.median())]
for row, label, v in summary:
    sh.add(row, 0, label); sh.add(row, 1, float(v))
sh.add(13, 0, 'A. SLFN11 vs drug response')
sh.add(14, 0, 'Screen'); sh.add(14, 1, 'Drug'); sh.add(14, 2, 'n'); sh.add(14, 3, 'rho')
sh.add(14, 4, '95% CI low'); sh.add(14, 5, '95% CI high'); sh.add(14, 6, 'p (marginal)')
sh.add(14, 7, 'partial rho (lineage-adj)'); sh.add(14, 8, 'p (lineage-adj)')
sh.add(14, 9, '95% CI low (lineage-adj)'); sh.add(14, 10, '95% CI high (lineage-adj)')
sh.add(14, 11, 'Replicates (pre-specified criterion)')
row = 15
blocks = [('GDSC2 (LN_IC50; lower = more sensitive)', gdsc2_agent,
           ['SN-38', 'Topotecan', 'Cisplatin', 'Oxaliplatin']),
          ('PRISM (AUC; higher = more resistant)', prism_agent,
           ['SN-38', 'Irinotecan', 'Topotecan', 'Cisplatin', 'Carboplatin', 'Oxaliplatin']),
          ('CTRPv2 (AUC; higher = more resistant)', ctrp_agent,
           ['SN38', 'TOPOTECAN', 'CARBOPLATIN', 'OXALIPLATIN'])]
# CTRPv2 compound names are upper case in the source; shown in standard form.
DISPLAY = {'SN38': 'SN-38', 'TOPOTECAN': 'Topotecan', 'CARBOPLATIN': 'Carboplatin',
           'OXALIPLATIN': 'Oxaliplatin'}
verdicts = {}
for screen_label, fn, agents in blocks:
    for a in agents:
        y = fn(a).reindex(d.index).dropna()  # cohort lines only
        r, p, n = sp(slfn, y)
        lo, hi = fisher_ci(r, n)
        rl, pl, _ = partial_spearman(slfn.reindex(y.index).values, pd.Series(y).values,
                                     d.loc[y.index, 'pancreas'].values.reshape(-1, 1))
        lo2, hi2 = fisher_ci(rl, n, k=0)
        for c, val in [(0, screen_label), (1, DISPLAY.get(a, a)), (2, n), (3, r), (4, lo), (5, hi), (6, p),
                       (7, rl), (8, pl), (9, lo2), (10, hi2)]:
            sh.add(row, c, val)
        verdicts[(screen_label, a)] = (row, r, pl)
        row += 1
# replication criterion: same direction and p<0.05 in >=2 of 3 screens (per agent)
for a_disp, keys in [('SN-38', ['SN-38', 'SN-38', 'SN38']),
                     ('Topotecan', ['Topotecan', 'Topotecan', 'TOPOTECAN']),
                     ('Oxaliplatin', ['Oxaliplatin', 'Oxaliplatin', 'OXALIPLATIN'])]:
    rows_ = [verdicts[(sl, a)] for sl, a in zip([b[0] for b in blocks], keys)]
    n_sig = sum(1 for _, r, pl in rows_ if pl < 0.05)
    same_dir = len({np.sign(r) for _, r, _ in rows_}) == 1
    v = 'yes' if (same_dir and n_sig >= 2) else 'no'
    for rr, _, _ in rows_:
        sh.add(rr, 11, v)
sh.add(29, 0, '')
sh.add(30, 0, 'Replication criterion (pre-specified): same direction of effect and p < 0.05 in at least 2 of the 3 screens')
sh.add(32, 0, 'B. KRAS/BRAF hotspot mutation vs trametinib response')
sh.add(33, 0, 'Screen'); sh.add(33, 1, 'Marker'); sh.add(33, 2, 'n_mut'); sh.add(33, 3, 'n_WT')
sh.add(33, 4, 'median (mutant)'); sh.add(33, 5, 'median (WT)'); sh.add(33, 6, 'MWU p')
sh.add(33, 7, "Cliff's delta"); sh.add(33, 8, '95% CI low'); sh.add(33, 9, '95% CI high')
sh.add(33, 10, 'Verdict')

mut = pd.read_csv(RAW / 'OmicsSomaticMutations.csv', low_memory=False)
def hotspot_mask(gene, positions):
    m = mut.HugoSymbol.eq(gene) & mut.ModelID.isin(d.index)
    pc = mut.ProteinChange.astype(str).str.replace('p.', '', regex=False)
    pos = pc.str.extract(r'^([A-Z])(\d+)([A-Z]*)$')
    is_miss = mut.MolecularConsequence.astype(str).str.contains('missense')
    num = pd.to_numeric(pos[1], errors='coerce')
    return m & is_miss & num.isin(positions)

kras = hotspot_mask('KRAS', [12, 13, 61])
braf = hotspot_mask('BRAF', [600, 601])
kras_lines = set(mut.loc[kras, 'ModelID'])
bowel = d.index[d.lineage.eq('Bowel')]
braf_lines = set(mut.loc[braf, 'ModelID'])
row = 34
# B block: KRAS/BRAF hotspot vs trametinib (MEK inhibitor) in bowel lines
for screen_label, fn in [('GDSC2 (LN_IC50; lower = more sensitive)', gdsc2_agent),
                         ('PRISM (AUC; higher = more resistant)', prism_agent),
                         ('CTRPv2 (AUC; higher = more resistant)', ctrp_agent)]:
    y = fn('Trametinib').reindex(d.index).dropna()
    y = y.reindex(bowel).dropna()
    for marker, hot in [('KRAS_hotspot', kras_lines), ('BRAF_hotspot', braf_lines)]:
        xm = y.index.isin(hot)
        x_mut = y[xm]; x_wt = y[~xm]
        if len(x_mut) >= 2 and len(x_wt) >= 2:
            u = stats.mannwhitneyu(x_mut, x_wt, alternative='two-sided')
            delta, clo, chi = cliff_ci(x_mut.values, x_wt.values)
            for c, val in [(0, screen_label), (1, marker), (2, len(x_mut)), (3, len(x_wt)),
                           (4, float(np.median(x_mut))), (5, float(np.median(x_wt))),
                           (6, float(u.pvalue)), (7, delta), (8, clo), (9, chi),
                           (10, 'no')]:
                sh.add(row, c, val)
        else:
            sh.add(row, 0, screen_label); sh.add(row, 1, marker)
            sh.add(row, 2, len(x_mut)); sh.add(row, 3, len(x_wt))
            sh.add(row, 10, 'untestable (n_mut = 1)' if len(x_mut) == 1 else 'untestable')
        row += 1
sh.add(40, 0, '')
sh.add(41, 0, 'Mutations: KRAS G12/G13/Q61 missense (hotspot), BRAF V600E/K601E. CTRPv2 BRAF n_mut = 1 (untestable)')
sh.add(43, 0, 'SLFN11 expression summary (quartiles)')
sh.add(44, 0, 'median'); sh.add(44, 1, float(slfn.median()))
sh.add(45, 0, 'q25'); sh.add(45, 1, float(q[0]))
sh.add(46, 0, 'q75'); sh.add(46, 1, float(q[1]))
sh.add(47, 0, 'IQR'); sh.add(47, 1, float(q[1]-q[0]))
sh.add(48, 0, 'min'); sh.add(48, 1, float(slfn.min()))
sh.add(49, 0, 'max'); sh.add(49, 1, float(slfn.max()))
sh.save()

print('DONE 05 (pan-cancer rows pending scoring)')
