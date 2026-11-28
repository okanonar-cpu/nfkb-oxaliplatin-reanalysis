# Stage 05 E: pan-cancer RPPA p65 S536 positive control (RPPA_pancancer sheet
# and TableS4 rows 19-30). All inputs are public data + in-run scores
# (work/ssgsea_pancancer.csv from score_pancancer.R).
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
from ah_common import norm

def fisher_ci(rho, n, k=0):
    z = np.arctanh(rho); se = 1/np.sqrt(n-3-k)
    zq = stats.norm.ppf(0.975)
    return np.tanh(z-zq*se), np.tanh(z+zq*se)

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

# ---- expression-derived scores ----
sc = pd.read_csv(OUT / 'ssgsea_pancancer.csv').set_index('ModelID')['TNFA_NFKB']
expr = pd.read_csv(RAW / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv', index_col=0)
expr.index = expr.index.str.split(' ').str[0]
expr.columns = [c.split(' (')[0] for c in expr.columns]
import decoupler as dc
reg = pd.read_csv(ROOT / 'data' / 'dorothea_RELA_NFKB1_frozen.csv')
reg = reg[['source', 'target', 'weight']]
est = dc.mt.ulm(data=expr, net=reg, verbose=False)
a2t = est[0] if isinstance(est, tuple) else est
rela_col = [c for c in a2t.columns if 'RELA' in str(c)]
rela_ulm = a2t[rela_col[0]]
rela_ulm.index = expr.index
print('RELA ULM computed for', len(rela_ulm), 'lines')

meta = pd.read_csv(RAW / 'Model.csv').set_index('ModelID')
d = meta[['OncotreeLineage', 'StrippedCellLineName']].reindex(sc.index).copy()
d['TNFA'] = sc
d['RELA_ULM'] = rela_ulm.reindex(sc.index)

# ---- RPPA p65 S536 ----
rppa = pd.read_csv(RAW / 'CCLE_RPPA_20180123.csv', index_col=0)
antibody = [c for c in rppa.columns if 'p65' in c.lower() and 's536' in c.lower()]
assert len(antibody) == 1
vals = {}
for c, v in rppa[antibody[0]].items():
    vals.setdefault(norm(c.split('_')[0]), []).append(v)
ambiguous = {k for k, v in vals.items() if len(v) > 1}
d['RPPA'] = [np.mean(vals[norm(x)]) if norm(x) in vals and norm(x) not in ambiguous
             else np.nan for x in d.StrippedCellLineName]

# ---- RELA CRISPR ----
hdr = pd.read_csv(RAW / 'CRISPRGeneEffect.csv', nrows=0)
col = next(c for c in hdr.columns if c.startswith('RELA ('))
key = hdr.columns[0]
ce = pd.read_csv(RAW / 'CRISPRGeneEffect.csv', usecols=[key, col], index_col=0)
ce.index = ce.index.str.split(' ').str[0]
d['RELA_CRISPR'] = ce[col].reindex(d.index)

# ---- TMT total protein (NFKBIA, TNFAIP3) ----
prot = pd.read_csv(RAW / 'protein_quant_current_normalized.csv.gz', low_memory=False)
cols = [c for c in prot.columns if '_TenPx' in c
        and c not in ['SW948_LARGE_INTESTINE_TenPx18', 'HCT15_LARGE_INTESTINE_TenPx30']]
for gene in ['NFKBIA', 'TNFAIP3']:
    q = prot[prot.Gene_Symbol.eq(gene)]
    if q.empty:
        d[gene] = np.nan
        continue
    v = q[cols].mean(axis=0)
    keys = {norm(c.split('_')[0]): val for c, val in v.items()}
    d[gene] = [keys.get(norm(x), np.nan) for x in d.StrippedCellLineName]

# ---- lineage dummies (full-table, for the sample-level block) ----
dum = pd.get_dummies(d.OncotreeLineage, prefix='lineage', drop_first=True, dtype=float)
dum.loc[d.OncotreeLineage.isna().values, :] = np.nan
d = d.join(dum)

# ---- E statistics ----
# Lineage-adjusted rows: dummies are built WITHIN each readout's analysed subset
# (drop-first), so k = lineages present in the subset - 1; the fit span is
# identical to the full-table dummies because absent lineages' dummies are
# all-zero within the subset.
rows = []
for rd in ['TNFA', 'RELA_ULM', 'NFKBIA', 'TNFAIP3', 'RELA_CRISPR']:
    # marginal
    z = pd.DataFrame({'x': d['RPPA'], 'y': d[rd]}).dropna()
    r = stats.spearmanr(z.x, z.y)
    rho, p, n = float(r.statistic), float(r.pvalue), int(len(z))
    lo, hi = fisher_ci(rho, n, k=0)
    rows.append(dict(readout=rd, adjustment='marginal',
                     expected_direction=-1 if rd == 'RELA_CRISPR' else 1,
                     k=0, n=n, rho=rho, p=p, lo=lo, hi=hi,
                     used=';'.join(z.index)))
    # lineage-adjusted
    m = np.isfinite(d['RPPA']) & np.isfinite(d[rd]) & d.OncotreeLineage.notna()
    sub = d[m]
    dum_s = pd.get_dummies(sub.OncotreeLineage, drop_first=True, dtype=float)
    rho, p, n = partial_spearman(sub['RPPA'].values.astype(float),
                                 sub[rd].values.astype(float), dum_s.values.astype(float))
    k = int(dum_s.shape[1])
    lo, hi = fisher_ci(rho, n, k=k)
    rows.append(dict(readout=rd, adjustment='OncotreeLineage',
                     expected_direction=-1 if rd == 'RELA_CRISPR' else 1,
                     k=k, n=n, rho=rho, p=p, lo=lo, hi=hi,
                     used=';'.join(sub.index)))
pb = bh([r['p'] for r in rows])
for i, r in enumerate(rows):
    r['p_BH'] = float(pb[i])
    r['direction_observed'] = r['rho']*r['expected_direction'] > 0
    r['decision_positive'] = bool(r['adjustment'] == 'OncotreeLineage' and
                                  r['direction_observed'] and r['p_BH'] < 0.05)

# ---- write RPPA_pancancer ----
out = []
def add(row, col, value):
    out.append((row, col, value))
for i, r in enumerate(rows):
    row = 3 + i
    for c, val in [(0, 'E RPPA positive control'), (1, r['readout']), (2, r['adjustment']),
                   (3, r['expected_direction']), (4, 'E10'), (5, r['n']), (6, r['k']),
                   (7, r['n']-2-r['k']), (8, r['rho']), (9, r['p']), (10, r['lo']),
                   (11, r['hi']), (12, r['used']), (13, 'estimable'), (14, r['p_BH']),
                   (15, r['direction_observed']), (16, r['decision_positive'])]:
        add(row, c, val)
add(15, 0, 'Sample-level measurements (expression-file line order)')
hdrs = ['ModelID', 'OncotreeLineage', 'StrippedCellLineName', 'RPPA', 'TNFA', 'RELA_ULM',
        'RELA_CRISPR', 'NFKBIA', 'TNFAIP3'] + list(dum.columns)
for c, hname in enumerate(hdrs):
    add(16, c, hname)
for i, (mid, r) in enumerate(d.iterrows()):
    row = 17 + i
    add(row, 0, mid)
    add(row, 1, r.OncotreeLineage if pd.notna(r.OncotreeLineage) else '')
    add(row, 2, r.StrippedCellLineName)
    for c, cn in [(3, 'RPPA'), (4, 'TNFA'), (5, 'RELA_ULM'), (6, 'RELA_CRISPR'),
                  (7, 'NFKBIA'), (8, 'TNFAIP3')]:
        if pd.notna(r[cn]):
            add(row, c, float(r[cn]))
    for c, cn in enumerate(dum.columns):
        add(row, 9+c, float(r[cn]) if pd.notna(r[cn]) else '')
df = pd.DataFrame(out, columns=['row', 'col', 'value'])
df['col'] = df['col'] + 1
df.to_csv(RESULTS / 'RPPA_pancancer.csv', index=False)
print('RPPA_pancancer:', len(df), 'cells')

# ---- TableS4 data rows 21-30 (19 title, 20 column headers) ----
t4 = pd.read_csv(RESULTS / 'TableS4.csv', dtype={'value': str})
t4 = t4[~((t4.row.astype(int) >= 19) & (t4.row.astype(int) <= 30))]
add_rows = []
for i, r in enumerate(rows):
    row = 21 + i
    vals = [(0, 'E RPPA positive control'), (1, r['readout']), (2, r['adjustment']),
            (3, r['expected_direction']), (4, 'E10'), (5, r['n']), (6, r['k']),
            (7, r['n']-2-r['k']), (8, r['rho']), (9, r['p']), (10, r['lo']),
            (11, r['hi']), (12, r['used']), (13, 'estimable'), (14, r['p_BH']),
            (15, r['direction_observed']), (16, r['decision_positive'])]
    for c, val in vals:
        add_rows.append((row, c, val))
t4add = pd.DataFrame(add_rows, columns=['row', 'col', 'value'])
t4add['col'] = t4add['col'] + 1
t4 = pd.concat([t4, t4add], ignore_index=True)
t4['row'] = t4['row'].astype(int); t4['col'] = t4['col'].astype(int)
t4 = t4.sort_values(['row', 'col'])
t4.to_csv(RESULTS / 'TableS4.csv', index=False)
print('TableS4:', len(t4), 'cells')

info = {r['readout'] + '_' + r['adjustment']: dict(n=r['n'], rho=r['rho'], p=r['p'],
       p_BH=r['p_BH']) for r in rows}
(OUT / 'pancancer_E_summary.json').write_text(json.dumps(info, indent=2))
print(json.dumps(info, indent=2))
