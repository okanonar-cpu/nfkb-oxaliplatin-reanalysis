"""TableS3: restricted pancreatic+bowel cohort phospho-p65/RELA dependency."""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'
import sys
sys.path.insert(0, str(ROOT / 'lib'))
sys.path.insert(0, str(ROOT / '05_protein_dependency'))

import numpy as np
import pandas as pd


def main():
    # rebuild the restricted-cohort frame exactly as protein_dependency.py does
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'pd_mod', ROOT / '05_protein_dependency' / 'protein_dependency.py')
    # protein_dependency.py writes sheets on import; instead recompute here
    from ah_common import norm
    from scipy import stats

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
        rx = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]
        ry = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]
        r = float(stats.pearsonr(rx, ry).statistic)
        t = r * np.sqrt((n - 2 - k) / (1 - r ** 2))
        p = float(stats.t.sf(np.abs(t), n - 2 - k) * 2)
        return r, p, int(n)

    def fisher_ci(rho, n, k=0):
        z = np.arctanh(rho); se = 1 / np.sqrt(n - 3 - k)
        zq = stats.norm.ppf(0.975)
        return np.tanh(z - zq * se), np.tanh(z + zq * se)

    d = pd.read_pickle(OUT / 'out' / 'cohort_enriched.pkl').sort_index()
    # cohort_enriched lineage is already encoded 0 = Bowel, 1 = Pancreas
    d['pancreas'] = (d['lineage'] == 1).astype(int)
    rppa = pd.read_csv(ROOT / 'data' / 'raw' / 'CCLE_RPPA_20180123.csv', index_col=0)
    antibody = [c for c in rppa.columns if 'p65' in c.lower() and 's536' in c.lower()][0]
    vals = {}
    for c, v in rppa[antibody].items():
        vals.setdefault(norm(c.split('_')[0]), []).append(v)
    ambiguous = {k for k, v in vals.items() if len(v) > 1}
    names = pd.read_pickle(OUT / 'out' / 'model.pkl').set_index('ModelID')['CellLineName']
    d['RPPA_p65'] = [np.mean(vals[norm(x)]) if norm(x) in vals and norm(x) not in ambiguous
                     else np.nan for x in names.reindex(d.index)]
    hdr = pd.read_csv(ROOT / 'data' / 'raw' / 'CRISPRGeneEffect.csv', nrows=0)
    col = next(c for c in hdr.columns if c.startswith('RELA ('))
    key = hdr.columns[0]
    ce = pd.read_csv(ROOT / 'data' / 'raw' / 'CRISPRGeneEffect.csv',
                     usecols=[key, col], index_col=0)
    ce.index = ce.index.str.split(' ').str[0]
    d['RELA_Chronos'] = ce[col].reindex(d.index)

    rows = []
    for marker, x in [('RPPA_p65', d['RPPA_p65']), ('RELA_Chronos', d['RELA_Chronos'])]:
        for outcome, y in [('LN_IC50', d['LN_IC50']), ('AUC', d['AUC']),
                           ('TNFA', d['sig']), ('RELA ULM', d['RELA'])]:
            if marker == 'RELA_Chronos' and outcome == 'RELA ULM':
                continue
            for adj, k in [('marginal', 0), ('lineage', 1)]:
                if k == 0:
                    r, p, n = sp(x, y)
                else:
                    r, p, n = partial_spearman(x.values, y.values, d[['pancreas']].values)
                lo, hi = fisher_ci(r, n, k=k)
                rows.append(dict(marker=marker, outcome=outcome, adjustment=adj,
                                 n=n, k=k, df=n - 2 - k, rho=r, p=p,
                                 ci_low=lo, ci_high=hi,
                                 used_lines=';'.join(pd.concat([x,y],axis=1).dropna().index),
                                 status='estimable'))
    from sheet_output import Sheet
    from ah_common import corr, bh_fixed
    sh = Sheet('TableS3')
    sh.row(0,['Restricted pancreatic and bowel cohort: phospho-p65 and RELA dependency'])
    hdr = ['marker','outcome','adjustment','n','k','df','rho','p','ci_low','ci_high',
           'used_lines','status','p_BH','BH_note','description']
    sh.row(1,hdr)
    ce_hdr=pd.read_csv(ROOT/'data/raw/CRISPRGeneEffect.csv',nrows=0).columns
    nfk_col=next(c for c in ce_hdr if c.startswith('NFKB1 ('))
    nfk=pd.read_csv(ROOT/'data/raw/CRISPRGeneEffect.csv',usecols=[ce_hdr[0],nfk_col],index_col=0)
    nfk.index=nfk.index.str.split(' ').str[0]
    d['NFKB1_dep']=nfk[nfk_col].reindex(d.index)
    for rn,r in enumerate(rows,2):
        qval = None
        note = 'no BH family defined'
        if r['marker']=='RELA_Chronos' and r['outcome']=='LN_IC50':
            other=corr(d,'NFKB1_dep','LN_IC50',('pancreas',) if r['k'] else ())
            qval=bh_fixed([r['p'],other['p']])[0]
            note='two-TF BH family'
        sh.row(rn,[r[c] for c in hdr[:12]]+[qval,note,
                  'RPPA restricted-cohort table' if r['marker']=='RPPA_p65'
                  else 'Computed from matched cohort measurements'])
    sh.row(18,['Pan-cancer p65 S536 controls; one 10-test BH family'])
    e=pd.read_csv(OUT/'out/E_statistics.csv')
    sh.row(19,list(e.columns))
    for rn,r in enumerate(e.itertuples(index=False),20):sh.row(rn,list(r))
    sh.row(32,['Methods and antibody limitation'])
    sh.row(33,['method','measurement','scope'])
    sh.row(34,['Spearman or rank-residual partial Spearman; df=n-2-k; Fisher-z CI SE=1/sqrt(n-k-3). '
               'BH families as defined in Supplementary Methods; blank where no family is defined.',
               'RPPA: NF-kB-p65_pS536_Caution; matched n shown; RELA gene effect is more negative for stronger dependency.',
               'Restricted-cohort null associations and pan-cancer positive controls answer different questions; '
               'no antibody-specificity validation.'])
    sh.save()
    pd.DataFrame(rows).to_csv(OUT/'table_s3_restricted_statistics.csv',index=False)
    print('TableS3:', len(rows), 'rows; ns:', sorted({r['n'] for r in rows}))


if __name__ == '__main__':
    main()
