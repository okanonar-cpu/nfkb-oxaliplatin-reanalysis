#!/usr/bin/env python3
"""TCGA step 4: RELA ULM activity, variance partitioning and RPPA statistics.

PAAD primary = the 150-tumor analysis set (Raphael 2017 Table S1); genes with any
missing value excluded per cohort; ESTIMATE via tidyestimate 1.1.0.
"""
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import decoupler as dc
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W = ROOT / 'work'
W.mkdir(parents=True, exist_ok=True)
Z = 1.959964

net = pd.read_csv(ROOT / 'data' / 'dorothea_decoupler22_AC.csv')
if 'weight' not in net:
    net['weight'] = net['mor'] / net['confidence'].map({'A': 1, 'B': 2, 'C': 3})
net = net.loc[net.source.eq('RELA'), ['source', 'target', 'weight']]

rpp = pd.read_csv(ROOT / 'data' / 'raw' / 'TCGA-RPPA-pancan-clean.txt', sep='\t', index_col=0)
rpp = rpp[[s[13:15] == '01' for s in rpp.index]]
rpp['patient'] = rpp.index.str[:12]
p536 = rpp.groupby('patient')['NFKBP65_pS536'].mean()


def ulm_rela(matrix_csv):
    x = pd.read_csv(matrix_csv, index_col=0)
    try:
        res = dc.mt.ulm(x.T, net, min_n=5)
    except TypeError:
        res = dc.mt.ulm(x.T, net, tmin=5)
    s = res[0]['RELA'] if 'RELA' in res[0].columns else res[0].iloc[:, 0]
    return pd.Series(np.asarray(s).ravel(), index=x.columns, name='RELA')


def ols_r2(y, cov):
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, float) for c in cov])
    y = np.asarray(y, float)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    fit = X @ b
    return 1 - ((y - fit) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def build(tag):
    ss = pd.read_csv(W / f'ssgsea_{tag}.csv', index_col=0).iloc[:, 0].rename('TNFA')
    rela = ulm_rela(W / f'matrix_{tag}.csv')
    est = pd.read_csv(W / f'estimate_{tag}.csv').set_index('sample')
    est.index = [s.replace('.', '-') for s in est.index]
    est = est.rename(columns={'stromal': 'StromalScore', 'immune': 'ImmuneScore'})
    d = pd.concat([ss, rela, est['StromalScore'], est['ImmuneScore']], axis=1).dropna()
    d['patient'] = [s[:12] for s in d.index]
    d = d.groupby('patient', sort=True).mean()
    d['pS536'] = p536.reindex(d.index)
    return d


def variance_partitioning(d, label):
    rows = []
    for score in ('TNFA', 'RELA'):
        dd = d[[score, 'StromalScore', 'ImmuneScore']].dropna()
        r2_full = ols_r2(dd[score], [dd.StromalScore, dd.ImmuneScore])
        r2_s = ols_r2(dd[score], [dd.ImmuneScore])
        r2_i = ols_r2(dd[score], [dd.StromalScore])
        rows.append(dict(analysis=label, score=score, n=len(dd), R2=r2_full,
                         partial_R2_stromal=(r2_full - r2_s) / (1 - r2_s),
                         partial_R2_immune=(r2_full - r2_i) / (1 - r2_i)))
    return rows


def rppa_tests(d, label):
    dd = d[['TNFA', 'RELA', 'StromalScore', 'ImmuneScore', 'pS536']].dropna()
    n = len(dd)
    rows = []
    for score in ('TNFA', 'RELA'):
        rho = stats.spearmanr(dd[score], dd.pS536).statistic
        t = rho * np.sqrt((n - 2) / (1 - rho ** 2))
        p = 2 * stats.t.sf(abs(t), n - 2)
        z = np.arctanh(rho); se = 1 / np.sqrt(n - 3)
        rows.append(dict(analysis=label, score=score, type='marginal', n=n, rho=rho,
                         p=p, CI_lo=np.tanh(z - Z * se), CI_hi=np.tanh(z + Z * se)))
        rk = dd[[score, 'pS536', 'StromalScore', 'ImmuneScore']].rank()
        C = np.column_stack([np.ones(n), rk.StromalScore, rk.ImmuneScore])

        def resid(v):
            b, *_ = np.linalg.lstsq(C, np.asarray(v, float), rcond=None)
            return np.asarray(v, float) - C @ b

        r = stats.pearsonr(resid(rk[score]), resid(rk.pS536)).statistic
        t = r * np.sqrt((n - 4) / (1 - r ** 2))
        p = 2 * stats.t.sf(abs(t), n - 4)
        z = np.arctanh(r); se = 1 / np.sqrt(n - 5)
        rows.append(dict(analysis=label, score=score, type='adjusted', n=n, rho=r,
                         p=p, CI_lo=np.tanh(z - Z * se), CI_hi=np.tanh(z + Z * se)))
    return rows


# ---- primary -----------------------------------------------------------------
d_cr = build('ebpp_coadread')
d_pa = build('ebpp_paad_freeze')
d_cr.to_csv(W / 'sample_scores_coadread.csv')
d_pa.to_csv(W / 'sample_scores_paad.csv')

vp = variance_partitioning(d_cr, 'COADREAD') + variance_partitioning(d_pa, 'PAAD')
tests = rppa_tests(d_cr, 'COADREAD') + rppa_tests(d_pa, 'PAAD')
tp = pd.DataFrame(tests)
tp['p_bh'] = multipletests(tp.p, method='fdr_bh')[1]
pd.DataFrame(vp).to_csv(W / 'variance_partitioning_primary.csv', index=False)
tp.to_csv(W / 'rppa_tests_primary.csv', index=False)

# ---- sensitivities -----------------------------------------------------------
d_p1 = build('ebpp_paad_p1')
d_p2 = build('ebpp_paad_ductal')
d_p3 = build('ebpp_paad_all')
d_cr_dh = build('dh_coadread')
d_pa_dh = build('dh_paad_freeze')
d_co = build('ebpp_coad')
d_re = build('ebpp_read')

vp_s = (variance_partitioning(d_p1, 'PAAD_P1_freeze_plus_lowcell')
        + variance_partitioning(d_p2, 'PAAD_P2_cdrc_ductal')
        + variance_partitioning(d_p3, 'PAAD_P3_all_primary')
        + variance_partitioning(d_cr_dh, 'COADREAD_cBioPortal_datahub')
        + variance_partitioning(d_pa_dh, 'PAAD_cBioPortal_datahub')
        + variance_partitioning(d_co, 'COAD_only')
        + variance_partitioning(d_re, 'READ_only'))
tests_s = (rppa_tests(d_p1, 'PAAD_P1_freeze_plus_lowcell')
           + rppa_tests(d_p2, 'PAAD_P2_cdrc_ductal')
           + rppa_tests(d_p3, 'PAAD_P3_all_primary')
           + rppa_tests(d_cr_dh, 'COADREAD_cBioPortal_datahub')
           + rppa_tests(d_pa_dh, 'PAAD_cBioPortal_datahub')
           + rppa_tests(d_co, 'COAD_only')
           + rppa_tests(d_re, 'READ_only'))
pd.DataFrame(vp_s).to_csv(W / 'variance_partitioning_sensitivity.csv', index=False)
pd.DataFrame(tests_s).to_csv(W / 'rppa_tests_sensitivity.csv', index=False)

# ---- source comparison (COADREAD, descriptive) --------------------------------
eb = pd.read_csv(W / 'matrix_ebpp_coadread.csv', index_col=0)
dh = pd.read_csv(W / 'matrix_dh_coadread.csv', index_col=0)
shared_genes = eb.index.intersection(dh.index)
dhmap = {c[:12]: c for c in dh.columns}
cols_e = [s for s in eb.columns if s[:12] in dhmap]
A = eb.loc[shared_genes, cols_e].to_numpy()
B = dh.loc[shared_genes, [dhmap[s[:12]] for s in cols_e]].to_numpy()
per_sample = [stats.spearmanr(A[:, i], B[:, i]).statistic for i in range(A.shape[1])]
src = pd.DataFrame([
    dict(metric='n_genes_ebpp_after_exclusion', value=eb.shape[0]),
    dict(metric='n_genes_datahub_after_exclusion', value=dh.shape[0]),
    dict(metric='n_genes_shared', value=len(shared_genes)),
    dict(metric='n_samples_ebpp', value=eb.shape[1]),
    dict(metric='n_samples_datahub', value=dh.shape[1]),
    dict(metric='n_samples_paired', value=A.shape[1]),
    dict(metric='value_range_ebpp_log2_min', value=eb.values.min()),
    dict(metric='value_range_ebpp_log2_max', value=eb.values.max()),
    dict(metric='value_range_datahub_log2_min', value=dh.values.min()),
    dict(metric='value_range_datahub_log2_max', value=dh.values.max()),
    dict(metric='per_sample_spearman_median', value=float(np.median(per_sample))),
    dict(metric='per_sample_spearman_min', value=float(np.min(per_sample))),
    dict(metric='per_sample_spearman_max', value=float(np.max(per_sample))),
])
src.to_csv(W / 'source_comparison.csv', index=False)
pd.Series(per_sample).describe().to_csv(W / 'source_comparison_per_sample_stats.csv')

pd.set_option('display.width', 220)
print(pd.DataFrame(vp).to_string(index=False))
print(tp.to_string(index=False))
print(src.to_string(index=False))
