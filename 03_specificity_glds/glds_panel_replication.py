# GLDS, drug panel, dual GDSC2 screens and CTRPv2 panel.
# Inputs: eligible response matrices from build_glds_inputs.py and the
# build_cohort pickles; row/column labels below are layout strings only.
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'
GLDSDIR = ROOT / '03_specificity_glds'

import json
import numpy as np, pandas as pd
from scipy import stats

np.random.seed(20261030)

SIGS = {'sig': 'TNFA/NF-kB ssGSEA', 'RELA': 'RELA ulm activity', 'antia': 'Anti-apoptotic (9-gene)'}

def fisher_ci(rho, n, k=0):
    """Fisher z CI, SE = 1/sqrt(n-3-k); z = qnorm(0.975)."""
    z = np.arctanh(rho); se = 1/np.sqrt(n-3-k)
    zq = stats.norm.ppf(0.975)
    return np.tanh(z-zq*se), np.tanh(z+zq*se)

def sp(x, y):
    z = pd.DataFrame({'x': x, 'y': y}).dropna()
    r = stats.spearmanr(z.x, z.y)
    return float(r.statistic), float(r.pvalue), int(len(z))

def partial_spearman(x, y, covs):
    """Rank-residual OLS partial Spearman; returns rho, p (t, df=n-2-k)."""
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

def glds(mat):
    """PC1 of the compound-compound correlation matrix of standardized LN_IC50/AUC."""
    z = (mat - mat.mean())/mat.std()
    z = z.fillna(0)
    corr = z.corr().fillna(0)
    w, v = np.linalg.eigh(corr.values)
    v1 = v[:, -1]
    g = pd.Series(z.values @ v1, index=z.index)
    if stats.spearmanr(g, z.mean(axis=1))[0] < 0:
        g = -g
    return g

def glds_inormal(mat):
    """PC1 of the correlation matrix of inverse-normal-rank AUC (r/(n_obs+1));
    missing imputed at 0; oriented higher = more resistant (PRISM/CTRP recipe)."""
    z = mat.rank()
    nobs = mat.notna().sum()
    z = z.apply(lambda col: stats.norm.ppf(col/(nobs[col.name]+1)))
    z = z.fillna(0)
    corr = z.corr().fillna(0)
    w, v = np.linalg.eigh(corr.values)
    g = pd.Series(z.values @ v[:, -1], index=z.index)
    if stats.spearmanr(g, z.mean(axis=1))[0] < 0:
        g = -g
    return g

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
        df['col'] = df['col'] + 1  # module CSVs use openpyxl 1-indexed columns
        df.to_csv(RESULTS / f'{self.name}.csv', index=False)
        print(f'{self.name}: {len(df)} cells')

RESULTS.mkdir(exist_ok=True)
d = pd.read_csv(OUT / 'cohort_table.csv', index_col=0)
d['pancreas'] = (d['lineage'] == 'Pancreas').astype(int)

# in-run derived eligible matrices (build_glds_inputs.py)
gd_mat = pd.read_pickle(GLDSDIR / 'GDSC2_LN_IC50_eligible.pkl')
pr_mat = pd.read_pickle(GLDSDIR / 'PRISM_eligible.pkl')
ct_mat = pd.read_pickle(GLDSDIR / 'CTRP_DepMap_eligible.pkl')
print('eligible matrices:', gd_mat.shape, pr_mat.shape, ct_mat.shape)

glds_gd = glds(gd_mat)          # 71 x 276, sample-SD-standardized LN_IC50
glds_pr = glds_inormal(pr_mat)  # 44 x 1181, inverse-normal-rank AUC
glds_ct = glds_inormal(ct_mat)  # 65 x 405, inverse-normal-rank AUC

# ---------------- GLDS sheet ----------------
sh = Sheet('GLDS')
# rows 5-22: platform GLDS vs signatures, marginal / lineage
blocks = [('GDSC2 (276 agents)', glds_gd, d.index),
          ('PRISM (1181 compounds)', glds_pr, pr_mat.index),
          ('CTRP (405 compounds)', glds_ct, ct_mat.index)]
row = 5
for label, g, idx in blocks:
    for key in ['sig', 'RELA', 'antia']:
        y = d.loc[idx, key] if key != 'RELA' else d.loc[idx, 'RELA']
        r, p, n = sp(g.reindex(idx), y)
        lo, hi = fisher_ci(r, n)
        pan = d.loc[idx, 'pancreas']
        rl, pl, _ = partial_spearman(g.reindex(idx).values, y.values, pan.values.reshape(-1, 1))
        lo2, hi2 = fisher_ci(rl, n, k=1)
        for col, val in [(0, label), (2, SIGS[key]), (3, 'marginal'), (4, n), (5, r),
                         (6, lo), (7, hi), (8, p)]:
            sh.add(row, col, val)
        row += 1
        for col, val in [(0, label), (2, SIGS[key]), (3, 'lineage'), (4, n), (5, rl),
                         (6, lo2), (7, hi2), (8, pl)]:
            sh.add(row, col, val)
        row += 1
assert row == 23, row

# rows 23-46: oxaliplatin association adjusted for GLDS / GLDS + lineage
adj_blocks = [
    ('oxaliplatin adjusted (GDSC2 LN_IC50)', d['LN_IC50'], d.index, glds_gd),
    ('oxaliplatin adjusted (GDSC2 AUC)', d['AUC'], d.index, glds_gd),
    ('oxaliplatin adjusted (PRISM AUC)', d['AUC_PRISM'] if 'AUC_PRISM' in d else None, None, glds_pr),
]
# PRISM oxaliplatin AUC per line: from prism_selected pickle
prism_sel = pd.read_pickle(OUT / 'out' / 'prism_selected.pkl')
ox = prism_sel[prism_sel.name.astype(str).str.fullmatch('oxaliplatin', case=False)]
prism_auc = ox.groupby('depmap_id').auc.mean()
ct_depmap = pd.read_pickle(OUT / 'out' / 'ctrp_depmap.pkl')
ct_ox_col = [c for c in ct_depmap.columns if '(CTRP:375582)' in c]
assert len(ct_ox_col) == 1
ctrauc = ct_depmap[ct_ox_col[0]].reindex(d.index).dropna()

row = 23
for label, y, idx, gadj in [
        ('oxaliplatin adjusted (GDSC2 LN_IC50)', d['LN_IC50'], d.index, glds_gd),
        ('oxaliplatin adjusted (GDSC2 AUC)', d['AUC'], d.index, glds_gd),
        ('oxaliplatin adjusted (PRISM AUC)', prism_auc, prism_auc.index, glds_pr),
        ('oxaliplatin adjusted (CTRP AUC)', ctrauc, ctrauc.index, glds_ct)]:
    yy = pd.Series(y).reindex(idx)
    pan = d.loc[idx, 'pancreas']
    gg = gadj.reindex(idx)
    if label.endswith('CTRP AUC)'):
        # published CTRP block: rows 41-43 GLDS, 44-46 GLDS+lineage (adjustment-outer)
        loops = [(adj, key) for adj in ['GLDS', 'GLDS + lineage']
                 for key in ['sig', 'RELA', 'antia']]
    else:
        # published GDSC2/PRISM blocks: signature-outer, adjustment-inner
        loops = [(adj, key) for key in ['sig', 'RELA', 'antia']
                 for adj in ['GLDS', 'GLDS + lineage']]
    for adj, key in loops:
        xs = d.loc[idx, key]
        if adj == 'GLDS':
            r, p, n = partial_spearman(xs.values, yy.values, gg.values.reshape(-1, 1))
            lo, hi = fisher_ci(r, n, k=1)
        else:
            r, p, n = partial_spearman(xs.values, yy.values,
                                       np.column_stack([gg.values, pan.values]))
            lo, hi = fisher_ci(r, n, k=2)
        for col, val in [(0, label), (2, SIGS[key]), (3, adj), (4, n), (5, r),
                         (6, lo), (7, hi), (8, p)]:
            sh.add(row, col, val)
        row += 1
assert row == 47, row

# row 47: GDSC2 GLDS Bowel vs Pancreas, Mann-Whitney p (medians in the label text)
gb = glds_gd.reindex(d.index)[d.lineage == 'Bowel'].dropna()
gp = glds_gd.reindex(d.index)[d.lineage == 'Pancreas'].dropna()
u = stats.mannwhitneyu(gb, gp, alternative='two-sided')
label47 = (f'GDSC2 GLDS Bowel vs Pancreas | median Bowel {gb.median()} (n={len(gb)}) '
           f'vs Pancreas {gp.median()} (n={len(gp)}) | Mann-Whitney')
sh.add(47, 0, label47.split(' | ')[0])
sh.add(47, 1, label47.split(' | ')[1])
sh.add(47, 3, 'Mann-Whitney')
sh.add(47, 4, f'{len(gb)} vs {len(gp)}')
sh.add(47, 8, float(u.pvalue))

# rows 48-50: cross-platform GLDS concordance
for row_i, (a, ga, b, gb_) in [
        (48, ('GLDS_GDSC2 vs GLDS_PRISM', glds_gd, 'PRISM', glds_pr)),
        (49, ('GLDS_GDSC2 vs GLDS_CTRP', glds_gd, 'CTRP', glds_ct)),
        (50, ('GLDS_PRISM vs GLDS_CTRP', glds_pr, 'CTRP', glds_ct))]:
    idx = ga.index.intersection(gb_.index)
    r, p, n = sp(ga.reindex(idx), gb_.reindex(idx))
    lo, hi = fisher_ci(r, n)
    sh.add(row_i, 0, 'cross-platform GLDS')
    sh.add(row_i, 2, a)
    sh.add(row_i, 3, 'marginal')
    sh.add(row_i, 4, n); sh.add(row_i, 5, r); sh.add(row_i, 6, lo); sh.add(row_i, 7, hi); sh.add(row_i, 8, p)
sh.save()

# ---------------- Fig2b_LN_IC50: 11-agent GDSC2 LN_IC50 panel ----------------
gd = pd.read_pickle(OUT / 'out' / 'gdsc.pkl')
AGENTS = [('Gemcitabine', 'cytotoxic'), ('Erlotinib', 'targeted-EGFR'),
          ('SN-38', 'cytotoxic'), ('Trametinib', 'targeted-MEK'),
          ('Paclitaxel', 'cytotoxic'), ('Cisplatin', 'cytotoxic'),
          ('Irinotecan', 'cytotoxic'), ('Docetaxel', 'cytotoxic'),
          ('5-Fluorouracil', 'cytotoxic'), ('Oxaliplatin', 'cytotoxic'),
          ('Palbociclib', 'targeted-CDK4/6')]
ln = {}
for a, _ in AGENTS:
    if a == 'Oxaliplatin':
        ln[a] = d['LN_IC50']  # averaged 1089+1806 primary endpoint
    else:
        ln[a] = gd[gd.DRUG_NAME.eq(a)].groupby('ModelID').LN_IC50.mean()

sh = Sheet('Fig2b_LN_IC50')
res = []
for a, cls in AGENTS:
    for key, tag in [('sig', 'TNFA_NFKB'), ('antia', 'ANTIAPOP')]:
        r, p, n = sp(ln[a], d[key])
        rl, pl, _ = partial_spearman(
            pd.Series(ln[a]).reindex(d.index).values, d[key].values,
            d['pancreas'].values.reshape(-1, 1))
        res.append((a, cls, tag, n, r, p, rl, pl))
pbh = bh([x[5] for x in res])
pbh_l = bh([x[7] for x in res])
# published row order (layout labels): TNFA block rows 2-12, ANTIAPOP rows 13-23
order = [('Gemcitabine', 'TNFA_NFKB'), ('Erlotinib', 'TNFA_NFKB'), ('SN-38', 'TNFA_NFKB'),
         ('Trametinib', 'TNFA_NFKB'), ('Paclitaxel', 'TNFA_NFKB'), ('Cisplatin', 'TNFA_NFKB'),
         ('Irinotecan', 'TNFA_NFKB'), ('Docetaxel', 'TNFA_NFKB'),
         ('5-Fluorouracil', 'TNFA_NFKB'), ('Oxaliplatin', 'TNFA_NFKB'),
         ('Palbociclib', 'TNFA_NFKB'),
         ('Oxaliplatin', 'ANTIAPOP'), ('Cisplatin', 'ANTIAPOP'),
         ('5-Fluorouracil', 'ANTIAPOP'), ('Irinotecan', 'ANTIAPOP'),
         ('SN-38', 'ANTIAPOP'), ('Gemcitabine', 'ANTIAPOP'), ('Paclitaxel', 'ANTIAPOP'),
         ('Docetaxel', 'ANTIAPOP'), ('Trametinib', 'ANTIAPOP'), ('Palbociclib', 'ANTIAPOP'),
         ('Erlotinib', 'ANTIAPOP')]
pos = {(a, tag): i for i, (a, tag) in enumerate(order)}
for i, (a, cls, tag, n, r, p, rl, pl) in enumerate(res):
    row = 2 + pos[(a, tag)]
    for col, val in [(0, a), (1, cls), (2, tag), (3, n), (4, r), (5, p), (6, float(pbh[i])),
                     (7, 'yes' if pbh[i] < 0.05 else 'no'), (8, rl), (9, pl),
                     (10, float(pbh_l[i]))]:
        sh.add(row, col, val)
sh.save()

# ---------------- Dual_GDSC2_screens (1089 / 1806) ----------------
sh = Sheet('Dual_GDSC2_screens')
row = 4
for scr, ln_c, au_c in [('1089', 'LN1089', 'AUC1089'), ('1806', 'LN1806', 'AUC1806')]:
    sub = d[d[ln_c].notna()]
    for ep, col in [('LN_IC50', ln_c), ('AUC', au_c)]:
        idx = sub.index
        for key in ['sig', 'RELA', 'antia']:
            for adj in ['marginal', 'lineage', 'GLDS + lineage']:
                y = sub[col]
                x = sub[key]
                if adj == 'marginal':
                    r, p, n = sp(x, y)
                    k = 0
                else:
                    covs = [sub['pancreas'].values]
                    if adj == 'GLDS + lineage':
                        covs.append(glds_gd.reindex(idx).values)
                    covs = np.column_stack(covs)
                    r, p, n = partial_spearman(x.values, y.values, covs)
                    k = covs.shape[1]
                # p_df_n2: t p with df n-2; p_df_n2_k: df n-2-k
                t = r*np.sqrt((n-2)/(1-r**2))
                p_n2 = float(stats.t.sf(np.abs(t), n-2)*2)
                t2 = r*np.sqrt((n-2-k)/(1-r**2))
                p_n2k = float(stats.t.sf(np.abs(t2), n-2-k)*2)
                for c, val in [(0, scr), (1, ep), (2, SIGS[key]), (3, adj), (4, n),
                               (5, r), (6, p_n2), (7, p_n2k)]:
                    sh.add(row, c, val)
                row += 1
assert row == 40, row
sh.save()

# ---------------- Dual_GDSC2_screens_cross ----------------
sh = Sheet('Dual_GDSC2_screens_cross')
for row_i, (metric, c1, c2) in [(4, ('LN_IC50', 'LN1089', 'LN1806')),
                                (5, ('AUC', 'AUC1089', 'AUC1806'))]:
    z = d[[c1, c2]].dropna()
    r, p, n = sp(z[c1], z[c2])
    sh.add(row_i, 0, metric); sh.add(row_i, 1, n); sh.add(row_i, 2, r); sh.add(row_i, 3, p)
sh.save()

# ---------------- CTRP_panel (8 agents x 2 signatures x 2 adjustments) ----------------
ct = pd.read_pickle(OUT / 'out' / 'ctrp_depmap.pkl')
import re
PANEL = ['Oxaliplatin', '5-Fluorouracil', 'SN-38', 'Gemcitabine',
         'Paclitaxel', 'Docetaxel', 'Trametinib', 'Erlotinib']
# CTRP column names are uppercase; 5-FU and SN-38 use release-specific labels
CTRP_LABEL = {'Oxaliplatin': 'OXALIPLATIN', '5-Fluorouracil': 'FLUOROURACIL',
              'SN-38': 'SN38', 'Gemcitabine': 'GEMCITABINE', 'Paclitaxel': 'PACLITAXEL',
              'Docetaxel': 'DOCETAXEL', 'Trametinib': 'TRAMETINIB', 'Erlotinib': 'ERLOTINIB'}
cols = {}
for a in PANEL:
    matches = [c for c in ct.columns
               if re.match(rf'^{re.escape(CTRP_LABEL[a])} \(CTRP:\d+\)$', str(c))]
    assert len(matches) == 1, (a, matches)
    cols[a] = matches[0]

sh = Sheet('CTRP_panel')
res = []
for a in PANEL:
    y = ct[cols[a]].reindex(d.index)  # cohort lines only
    for key in ['sig', 'antia']:
        x = d[key].reindex(y.index)
        r, p, n = sp(x, y)
        rl, pl, _ = partial_spearman(x.values, y.values,
                                     d.loc[y.index, 'pancreas'].values.reshape(-1, 1))
        res.append((a, key, 'marginal', n, r, p, 0))
        res.append((a, key, 'lineage', n, rl, pl, 1))
# p_BH within each adjustment family (16 marginal + 16 lineage tests)
pbh_m = bh([x[5] for x in res if x[6] == 0])
pbh_l = bh([x[5] for x in res if x[6] == 1])
for i, (a, key, adj, n, r, p, k) in enumerate(res):
    row = 2 + i  # published order matches this loop order
    lo, hi = fisher_ci(r, n, k=k)
    pbh = pbh_m if k == 0 else pbh_l
    j = sum(1 for x in res[:i+1] if x[6] == k) - 1
    for c, val in [(0, a), (1, SIGS[key]), (2, adj), (3, n), (4, r), (5, lo), (6, hi),
                   (7, p), (8, float(pbh[j]))]:
        sh.add(row, c, val)
sh.save()

# ---------------- CTRPv2_original ----------------
# Block 1: target oxaliplatin line identity mapping.
# Block 2: original-release versus DepMap-distributed AUC agreement (A2) and
# NF-kB/SLFN11 response associations (A3), recomputed from the raw public
# CTRPv2 expanded release and the DepMap subsetted AUC file.
original = pd.read_pickle(OUT / 'out' / 'ctrp_original.pkl')
expmap = pd.read_csv(OUT / 'out' / 'A_experiment_mapping.csv')
model = pd.read_pickle(OUT / 'out' / 'model.pkl')
mnames = model.set_index('ModelID')
lines = sorted(set(expmap.ModelID) & set(original.index) & set(d.index))

# GLDS PC1 of the original-release matrix (fixed 65-line population, eligible
# compounds >= 80% profiled, oxaliplatin excluded), same inverse-normal-rank
# recipe as the other screens.
orig_pop = original.reindex(ct_depmap.index.intersection(d.index))
orig_pop = orig_pop.loc[orig_pop.notna().any(axis=1)]
keep_o = [c for c in orig_pop if c != 375582 and orig_pop[c].notna().mean() >= .8]
glds_orig = glds_inormal(orig_pop[keep_o])

dc = pd.read_pickle(OUT / 'out' / 'cohort_enriched.pkl')
dc['CTRP_ORIGINAL'] = original[375582].reindex(dc.index)
READS = [('sig', 'TNFA'), ('RELA', 'RELA ULM'), ('antia', 'ANTIAPOP')]

def corr_a3(x, y, covs):
    """Rank-residual partial Spearman with Fisher-z CI; returns stat dict."""
    dd = pd.DataFrame({'x': x, 'y': y})
    for j, c in enumerate(covs):
        dd[f'c{j}'] = c
    dd = dd.replace([np.inf, -np.inf], np.nan).dropna()
    n = len(dd)
    used = ';'.join(map(str, dd.index))
    out = dict(n=n, k=0, df=n - 2, rho=np.nan, p=np.nan, ci_low=np.nan,
               ci_high=np.nan, used_lines=used, status='estimable')
    if n < 4:
        out['status'] = 'insufficient n'
        return out
    cols = ['x', 'y'] + [f'c{j}' for j in range(len(covs))]
    ranks = dd[cols].rank()
    A = np.column_stack([np.ones(n), ranks[cols[2:]].values]) if covs else \
        np.column_stack([np.ones(n)])
    k = np.linalg.matrix_rank(A) - 1
    rx = ranks['x'] - A @ np.linalg.lstsq(A, ranks['x'], rcond=None)[0]
    ry = ranks['y'] - A @ np.linalg.lstsq(A, ranks['y'], rcond=None)[0]
    r = float(np.clip(np.corrcoef(rx, ry)[0, 1], -1, 1))
    t = r * np.sqrt((n - 2 - k) / max(1 - r * r, 1e-30))
    p = float(2 * stats.t.sf(abs(t), n - 2 - k))
    zq = stats.norm.ppf(.975)
    lo, hi = np.tanh(np.arctanh(max(min(r, 1 - 1e-15), -1 + 1e-15))
                     + zq * np.array([-1, 1]) / np.sqrt(n - k - 3))
    out.update(k=k, df=n - 2 - k, rho=r, p=p, ci_low=float(lo), ci_high=float(hi))
    return out

a3 = []
# A2 compound agreement over every common compound (full DepMap CTRP index).
import re as _re
for c in ct_depmap.columns:
    m = _re.search(r'\(CTRP:(\d+)\)', c)
    if not m or int(m[1]) not in original.columns:
        continue
    cid = int(m[1])
    z = pd.concat([ct_depmap[c].rename('depmap'),
                   original[cid].rename('original')], axis=1).dropna()
    if len(z) < 4:
        continue
    r = stats.spearmanr(z.depmap, z.original).statistic
    slope, intercept = np.polyfit(z.original, z.depmap, 1)
    a3.append(dict(analysis='A2 compound agreement',
                   compound=c.split(' (CTRP:')[0], compound_id=cid, n=len(z),
                   rho=r, pearson=stats.pearsonr(z.depmap, z.original).statistic,
                   monotone_one=bool(abs(r - 1) < 1e-12), slope=slope,
                   intercept=intercept,
                   max_affine_residual=float(np.max(np.abs(
                       z.depmap - (intercept + slope * z.original)))),
                   original_min=z.original.min(), original_max=z.original.max(),
                   depmap_min=z.depmap.min(), depmap_max=z.depmap.max(),
                   used_lines=';'.join(z.index), status='complete'))
# A3 oxaliplatin and eight-agent panel, DepMap and original sources.
glds_by_src = {'DepMap': glds_ct, 'original': glds_orig}
for src in ['DepMap', 'original']:
    glds_src = glds_by_src[src].reindex(dc.index)
    ep = 'CTRP_AUC' if src == 'DepMap' else 'CTRP_ORIGINAL'
    for pop, sel in [('all', pd.Series(True, index=dc.index)),
                     ('pancreas', dc.pancreas.eq(1)),
                     ('bowel', dc.pancreas.eq(0))]:
        choices = [('marginal', [])]
        if pop == 'all':
            choices += [('lineage', ['pancreas']), ('GLDS', ['glds']),
                        ('GLDS + lineage', ['glds', 'pancreas'])]
        for adj, cv in choices:
            for col, rd in READS:
                q = dc[sel.reindex(dc.index).fillna(False).values].copy()
                q['glds'] = glds_src
                z = corr_a3(q[col], q[ep], [q[c] for c in cv])
                a3.append(dict(analysis='A3 oxaliplatin', source=src,
                               compound='Oxaliplatin', population=pop,
                               adjustment=adj, readout=rd,
                               family=f'A3:{src}:{pop}:{adj}', **z))
    panel = ['5-Fluorouracil', 'Docetaxel', 'Erlotinib', 'Gemcitabine',
             'Oxaliplatin', 'Paclitaxel', 'SN-38', 'Trametinib']
    for drug in panel:
        key = _re.sub('[^a-z0-9]', '', (
            'Fluorouracil' if drug == '5-Fluorouracil' else drug).lower())
        cs = [c for c in ct_depmap.columns
              if '(CTRP:' in c and
              _re.sub('[^a-z0-9]', '', c.split(' (CTRP:')[0].lower()) == key]
        assert len(cs) == 1, (drug, cs)
        cid = int(_re.search(r'CTRP:(\d+)', cs[0])[1])
        for rd_col, rd in [('sig', 'TNFA'), ('antia', 'ANTIAPOP')]:
            v = ct_depmap[cs[0]] if src == 'DepMap' else \
                original[cid] if cid in original.columns else pd.Series(dtype=float)
            for adj, cv in [('marginal', []), ('lineage', ['pancreas'])]:
                q = dc.copy()
                q['drug'] = v.reindex(dc.index)
                z = corr_a3(q[rd_col], q['drug'], [q[c] for c in cv])
                a3.append(dict(analysis='A3 eight-agent panel', source=src,
                               compound=drug, compound_id=cid, readout=rd,
                               adjustment=adj, family=f'A3panel:{src}:{adj}', **z))
    # SLFN11: exact frozen control agents, unavailable agents kept as rows.
    expression_raw = ROOT / 'data' / 'raw' / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv'
    hdr = pd.read_csv(expression_raw, nrows=0).columns
    ec = [c for c in hdr if any(c.startswith(g + ' ') for g in ['SLFN11', 'ABCB1'])]
    ex = pd.read_csv(expression_raw,
                     usecols=[hdr[0]] + ec, index_col=0)
    ex.columns = [c.split(' ')[0] for c in ex.columns]
    dc = dc.drop(columns=list(ex.columns), errors='ignore').join(ex)
    for drug in ['SN-38', 'Irinotecan', 'Topotecan', 'Cisplatin', 'Carboplatin',
                 'Oxaliplatin']:
        key = _re.sub('[^a-z0-9]', '', drug.lower())
        cs = [c for c in ct_depmap.columns
              if '(CTRP:' in c and
              _re.sub('[^a-z0-9]', '', c.split(' (CTRP:')[0].lower()) == key]
        if not cs:
            for adj in ['marginal', 'lineage']:
                a3.append(dict(analysis='A3 SLFN11', source=src, compound=drug,
                               adjustment=adj, readout='SLFN11', n=0, p=np.nan,
                               status='agent unavailable',
                               family=f'A3SLFN11:{src}'))
            continue
        cid = int(_re.search(r'CTRP:(\d+)', cs[0])[1])
        for adj, cv in [('marginal', []), ('lineage', ['pancreas'])]:
            q = dc.copy()
            q['drug'] = (ct_depmap[cs[0]] if src == 'DepMap'
                         else original[cid] if cid in original.columns
                         else pd.Series(dtype=float)).reindex(dc.index)
            z = corr_a3(q['SLFN11'], q['drug'], [q[c] for c in cv])
            a3.append(dict(analysis='A3 SLFN11', source=src, compound=drug,
                           adjustment=adj, readout='SLFN11',
                           family=f'A3SLFN11:{src}', **z))
a3 = pd.DataFrame(a3)
# BH within each declared family.
for fam, g in a3.groupby(a3['family'].fillna('')):
    if str(fam) in ('', 'nan', 'None') or 'p' not in g:
        continue
    a3.loc[g.index, 'p_BH'] = bh(g['p'].fillna(1).values)
# Side-by-side DepMap counterpart values for original-source rows.
dep = a3[a3.source.eq('DepMap')] if 'source' in a3 else pd.DataFrame()
for _, ii in a3[a3.analysis.str.startswith('A3')].groupby(
        ['analysis', 'compound', 'readout', 'adjustment', 'population'],
        dropna=False).groups.items():
    inds = [i for i in ii if a3.loc[i, 'source'] == 'DepMap']
    if len(inds) == 1:
        j = inds[0]
        for k2 in ['n', 'rho', 'p', 'ci_low', 'ci_high', 'p_BH']:
            if k2 in a3:
                a3.loc[list(ii), 'DepMap_matrix_' + k2] = a3.loc[j, k2]
# Replication_platforms counterparts for the DepMap eight-agent panel rows
# (same frozen panel correlations as the CTRP_panel block above).
for _, ii in a3[a3.analysis.eq('A3 eight-agent panel') &
                a3.source.eq('DepMap')].groupby(
        ['compound', 'readout', 'adjustment']).groups.items():
    i = list(ii)[0]
    sig_label = {'TNFA': 'TNFA/NF-kB ssGSEA',
                 'ANTIAPOP': 'Anti-apoptotic (9-gene)'}[a3.loc[i, 'readout']]
    m = [x for x in res if x[0] == a3.loc[i, 'compound'] and
         x[1] == sig_label and x[2] == a3.loc[i, 'adjustment']]
    if len(m) == 1:
        x = m[0]
        a3.loc[list(ii), 'Replication_platforms_n'] = x[3]
        a3.loc[list(ii), 'Replication_platforms_rho'] = x[4]
        a3.loc[list(ii), 'Replication_platforms_p'] = x[5]
        a3.loc[list(ii), 'Replication_platforms_context'] = 'eight-agent panel'
        a3.loc[list(ii), 'Replication_platforms_p_BH'] = x[8]
# A2 cohort-matched panel agreement (71-line cohort).
extra = []
panel_ids = a3[a3.analysis.eq('A3 eight-agent panel')][
    ['compound', 'compound_id']].drop_duplicates()
for r in panel_ids.itertuples():
    col = next(c for c in ct_depmap.columns
               if f'(CTRP:{int(r.compound_id)})' in c)
    z = pd.DataFrame({'DepMap': ct_depmap[col],
                      'original': original[int(r.compound_id)]}
                     ).reindex(dc.index).dropna()
    rho = stats.spearmanr(z.DepMap, z.original).statistic
    slope, intercept = np.polyfit(z.original, z.DepMap, 1)
    extra.append(dict(analysis='A2 cohort-matched panel agreement',
                      compound=r.compound, compound_id=r.compound_id, n=len(z),
                      rho=rho, pearson=stats.pearsonr(z.DepMap, z.original).statistic,
                      slope=slope, intercept=intercept,
                      max_affine_residual=float(np.max(np.abs(
                          z.DepMap - intercept - slope * z.original))),
                      original_min=z.original.min(), original_max=z.original.max(),
                      depmap_min=z.DepMap.min(), depmap_max=z.DepMap.max(),
                      monotone_one=bool(abs(rho - 1) < 1e-12),
                      used_lines=';'.join(z.index)))
a3 = pd.concat([a3, pd.DataFrame(extra)], ignore_index=True)
keep = (a3.analysis.str.startswith('A3') |
        a3.analysis.eq('A2 cohort-matched panel agreement') |
        (a3.analysis.eq('A2 compound agreement') & a3.compound_id.eq(375582)))
block2 = a3[keep].dropna(axis=1, how='all')

sh = Sheet('CTRPv2_original')
sh.add(0, 0, 'Target oxaliplatin lines: original-release identity mapping')
for j, h in enumerate(['ModelID', 'CellLineName', 'lineage', 'original_cell_names']):
    sh.add(1, j, h)
for i, mid in enumerate(lines):
    row = 2 + i
    name = mnames.loc[mid, 'CellLineName']
    lin = 'Pancreas' if d.loc[mid, 'lineage'] == 'Pancreas' else 'Bowel'
    orig = expmap.loc[expmap.ModelID == mid, 'cell_name']
    sh.add(row, 0, mid); sh.add(row, 1, name); sh.add(row, 2, lin)
    if len(orig):
        sh.add(row, 3, str(orig.iloc[0]))
r0 = len(lines) + 4  # two blank rows after the line list
sh.add(r0, 0, 'Original AUC response associations and source agreement')
for j, h in enumerate(block2.columns):
    sh.add(r0 + 1, j, h)
for i, r in enumerate(block2.itertuples(index=False, name=None)):
    for j, v in enumerate(r):
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            continue
        if isinstance(v, (np.integer,)):
            v = int(v)
        elif isinstance(v, (np.floating,)):
            v = float(v)
        elif isinstance(v, (np.bool_,)):
            v = bool(v)
        sh.add(r0 + 2 + i, j, v)
sh.save()

print('DONE 03b panel replication')
