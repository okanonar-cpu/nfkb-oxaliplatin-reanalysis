"""GEO patient-cohort statistics: GEO_statistics (sections A-F),
CMS_NTP, GSE28702_lesion, Patient_pooled, Fig4 and the GEO rows of
MeanRank_sensitivity.

Scope notes (fixed definitions):
- Tissue composition is estimated with ESTIMATE only; BH corrections of the
  composition tests run over the ESTIMATE stromal and immune tests.
- GSE83129 statistics are patient-level (per-patient means) unless stated.
- Bootstrap and power simulations use numpy.random.default_rng(20261030).
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib')]
from mean_rank import mean_rank_score
from sheet_output import Sheet

GEO = ROOT / 'work' / 'geo'
RESULTS = ROOT / 'work' / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)
SEED = 20261030
Z975 = stats.norm.ppf(0.975)

defs = pd.read_csv(ROOT / 'data' / 'hallmark_gene_definitions.csv')
TNFA = sorted(defs.loc[defs['set'].eq('HALLMARK_TNFA_SIGNALING_VIA_NFKB'), 'gene'].unique())

# CMS templates from the CMScaller package (Guinney 2015)
import subprocess, re
template_path = GEO / 'templates_cms.csv'
r = subprocess.run(['Rscript', '-e',
                    'e <- new.env(); data("templates.CMS", package="CMScaller", envir=e);'
                    f'write.csv(e[["templates.CMS"]], "{template_path.as_posix()}", row.names=FALSE)'],
                   capture_output=True, text=True, check=True)
t = pd.read_csv(template_path)
CMS_SETS = {c: set(t.loc[t['class'].eq(c), 'symbol']) for c in ['CMS1', 'CMS2', 'CMS3', 'CMS4']}


def cliffs_delta(x, y):
    x = np.asarray(x); y = np.asarray(y)
    gt = sum((xi > y).sum() for xi in x)
    lt = sum((xi < y).sum() for xi in x)
    return (gt - lt) / (len(x) * len(y))


def mwu(x, r):
    a = np.asarray(x)[np.asarray(r) == 1]
    b = np.asarray(x)[np.asarray(r) == 0]
    u = stats.mannwhitneyu(a, b, alternative='two-sided')
    return dict(n=len(x), n_R=len(a), n_NR=len(b),
                delta=2 * u.statistic / (len(a) * len(b)) - 1, p=u.pvalue)


def sim_power(nR, nNR, delta, sims=20000, seed=SEED):
    rng = np.random.default_rng(seed)
    dshift = np.sqrt(2) * stats.norm.ppf((1 + delta) / 2)
    # Row-wise draws preserve the former per-replicate x-then-y RNG sequence.
    draws = rng.normal(size=(sims,nR+nNR))
    x = draws[:,:nR] + dshift
    y = draws[:,nR:]
    return float(np.mean(stats.mannwhitneyu(x,y,axis=1,alternative='two-sided').pvalue < .05))


def first_mode(series):
    """Majority call; split-call ties use first classifiable dataset sample."""
    z = series.dropna()
    if z.empty:
        return np.nan
    counts = z.value_counts()
    return next(v for v in z if counts[v] == counts.max())


def mdes_80(nR, nNR, lo=0.0, hi=1.0, tol=0.005):
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if sim_power(nR, nNR, mid) >= 0.80:
            hi = mid
        else:
            lo = mid
    return hi


def bootstrap_ci(x, y, n_boot=10000, seed=SEED):
    rng = np.random.default_rng(seed)
    x = np.asarray(x); y = np.asarray(y)
    ds = []
    for _ in range(n_boot):
        xr = rng.choice(x, len(x), replace=True)
        yr = rng.choice(y, len(y), replace=True)
        ds.append(cliffs_delta(xr, yr))
    return float(np.quantile(ds, 0.025)), float(np.quantile(ds, 0.975))


def load_cohort(g):
    x = pd.read_csv(GEO / f'{g}_expression.csv', index_col=0)
    m = pd.read_csv(GEO / f'{g}_metadata.csv', index_col=0)
    d = m[['R', 'patient']].copy()
    d['TNFA'] = pd.read_csv(GEO / f'{g}_ssgsea.csv', index_col=0).iloc[:, 0]
    d['RELA'] = pd.read_csv(GEO / f'{g}_rela.csv', index_col=0).iloc[:, 0]
    est = pd.read_csv(GEO / f'{g}_estimate.csv').set_index('sample')
    est.index = [s.replace('.', '-') for s in est.index]
    d['ESTIMATE:StromalScore'] = est.stromal.reindex(d.index).values
    d['ESTIMATE:ImmuneScore'] = est.immune.reindex(d.index).values
    # Mean within-sample rank of the TNFA genes: a method-independent check of
    # the primary GSVA scores (MeanRank_sensitivity).
    mean_rank = mean_rank_score(x, {'TNFA': set(TNFA)})
    d['mean_rank'] = mean_rank.reindex(d.index)['TNFA'].values
    cms_ss = pd.read_csv(GEO / f'{g}_cms_ssgsea.csv', index_col=0)
    assert set(cms_ss.columns) == set(CMS_SETS)
    cms_ss = cms_ss.reindex(d.index)[list(CMS_SETS)]
    assert cms_ss.notna().all().all()
    z = (cms_ss - cms_ss.mean()) / cms_ss.std(ddof=1)
    z['nearest_CMS'] = z[['CMS1', 'CMS2', 'CMS3', 'CMS4']].idxmax(axis=1)
    d['CMS_zssGSEA'] = z['nearest_CMS'].values
    ntp = pd.read_csv(GEO / f'{g}_ntp_cms.csv').set_index('sample')['prediction']
    d['CMS_NTP'] = ntp.reindex(d.index).values
    return x, d


def logistic_adjusted(z, sig):
    dd = z[[sig, 'ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore', 'R']].dropna()
    X = sm.add_constant(dd[[sig, 'ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore']],
                        has_constant='add')
    try:
        fit = sm.Logit(dd.R, X).fit(disp=0)
        return float(fit.pvalues[sig]), float(np.exp(fit.params[sig]))
    except Exception:
        return np.nan, np.nan


def main():
    cohorts = {}
    for g in ['28702', '69657', '83129']:
        x, d = load_cohort(g)
        cohorts[g] = (x, d)
        d.to_csv(GEO / f'{g}_scores_full.csv')

    # ---------- section A: treatment response ----------
    response = []
    for g, (x, d) in cohorts.items():
        z = d if g != '83129' else d.groupby('patient', sort=True).mean(numeric_only=True)
        # patient-level CMS majority call for 83129
        if g == '83129':
            maj = d.groupby('patient')['CMS_NTP'].agg(first_mode)
            zmaj = d.groupby('patient')['CMS_zssGSEA'].agg(first_mode)
            z['CMS_NTP'] = maj
            z['CMS_zssGSEA'] = zmaj
        cohorts[g] = (x, d, z)
        for sig in ['TNFA', 'RELA']:
            u = mwu(z[sig], z.R)
            p_log, or_log = logistic_adjusted(z, sig)
            design = np.column_stack([np.ones(len(z)), z['ESTIMATE:StromalScore'],
                                      z['ESTIMATE:ImmuneScore']])
            resid = z[sig].values - design @ np.linalg.lstsq(
                design, z[sig].values, rcond=None)[0]
            res = mwu(resid, z.R)
            response.append(dict(cohort=f'GSE{g}', signature=sig, **u,
                                 p_logistic_adjusted=p_log, OR_logistic_adjusted=or_log,
                                 p_residual=res['p'], delta_residual=res['delta']))
    q = pd.DataFrame(response)
    for col, src in [('p_unadjusted_Wilcoxon_BH', 'p'),
                     ('p_residual_Wilcoxon_BH', 'p_residual')]:
        q[col] = multipletests(q[src], method='fdr_bh')[1]
    q = q.rename(columns={'p': 'p_unadjusted_Wilcoxon',
                          'n_R': 'n_Responders', 'n_NR': 'n_NonResponders',
                          'delta_residual': 'delta_residual_R_minus_NR'})
    cols_a = ['cohort', 'signature', 'n', 'n_Responders', 'n_NonResponders',
              'p_unadjusted_Wilcoxon', 'p_logistic_adjusted', 'OR_logistic_adjusted',
              'p_residual', 'p_residual_Wilcoxon_BH', 'p_unadjusted_Wilcoxon_BH',
              'delta_residual_R_minus_NR']

    # ---------- section B: CMS ----------
    cms_rows = []
    for g, (x, d, z) in cohorts.items():
        for assign, col, level in [
                ('NTP (primary; sample-level)', 'CMS_NTP', 'sample'),
                ('z-scored ssGSEA (sensitivity; sample-level)', 'CMS_zssGSEA', 'sample')]:
            zz = z if (g == '83129') else d
            if g == '83129':
                level_txt = ('NTP (primary; patient-level (per-patient means))'
                             if col == 'CMS_NTP' else
                             "z-scored ssGSEA (sensitivity; patient-level (majority call))")
            else:
                level_txt = assign
            cls = zz[col].dropna()
            groups = [zz.loc[zz[col].eq(c), 'TNFA'].dropna() for c in ['CMS1', 'CMS2', 'CMS3', 'CMS4']]
            groups = [gr for gr in groups if len(gr) > 0]
            kw = stats.kruskal(*groups)
            row = dict(cohort=f'GSE{g}', assignment=level_txt, n=len(cls),
                       KW_p_NFkB_ssGSEA=kw.pvalue)
            for c in ['CMS1', 'CMS2', 'CMS3', 'CMS4']:
                row[f'n_{c}'] = int(zz[col].eq(c).sum())
                row[f'median_ssTNA_{c}'] = float(zz.loc[zz[col].eq(c), 'TNFA'].median())
                row[f'median_ImmuneScore_{c}'] = float(
                    zz.loc[zz[col].eq(c), 'ESTIMATE:ImmuneScore'].median())
            cms_rows.append(row)
    pd.DataFrame(cms_rows).to_csv(ROOT/'work/geo_cms_summaries.csv',index=False)

    # ---------- section C: ESTIMATE variance partitioning ----------
    c_rows = []
    for g, (x, d, z) in cohorts.items():
        for sig in ['TNFA', 'RELA']:
            dd = z[[sig, 'ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore']].dropna()
            X = np.column_stack([np.ones(len(dd)), dd['ESTIMATE:StromalScore'],
                                 dd['ESTIMATE:ImmuneScore']])
            y = dd[sig].values
            b, *_ = np.linalg.lstsq(X, y, rcond=None)
            r2 = 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()
            c_rows.append(dict(cohort=f'GSE{g}', signature=sig, n=len(dd),
                               R2_stromal_immune=r2, R2_with_purity=r2))

    # ---------- section D: MDES and observed effects ----------
    d_rows = []
    for g, (x, d, z) in cohorts.items():
        level = 'sample-level' if g != '83129' else 'patient-level (per-patient means)'
        nR = int(z.R.sum()); nNR = int((1 - z.R).sum())
        mdes = mdes_80(nR, nNR)
        dshift = np.sqrt(2) * stats.norm.ppf((1 + mdes) / 2)
        for sig, label in [('TNFA', 'TNFA_NFkB_ssGSEA'), ('RELA', 'RELA_ulm_activity')]:
            obs = cliffs_delta(z.loc[z.R.eq(1), sig], z.loc[z.R.eq(0), sig])
            lo, hi = bootstrap_ci(z.loc[z.R.eq(1), sig].values, z.loc[z.R.eq(0), sig].values)
            d_rows.append(dict(cohort=f'GSE{g}', level=level, variable=label,
                               n_R=nR, n_NR=nNR, MDES_delta_80power=mdes,
                               MDES_shift_d_80power=dshift, observed_delta=obs,
                               bootstrap_CI_low=lo, bootstrap_CI_high=hi))

    # ---------- section F (reduced): ESTIMATE composition, sample level ----------
    f_rows = []
    for g, (x, d, z) in cohorts.items():
        rows = []
        for sig in ['TNFA', 'RELA']:
            for c in ['ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore']:
                rr = stats.spearmanr(d[sig], d[c])
                rows.append(dict(cohort=f'GSE{g}', signature=sig, composition=c,
                                 n=len(d), rho=rr.statistic, p=rr.pvalue))
        bh = multipletests([r['p'] for r in rows], method='fdr_bh')[1]
        for r, p in zip(rows, bh):
            r['p_BH'] = p
        f_rows.extend(rows)

    # ---------- section G (reduced): 83129 patient level ----------
    g_rows = []
    zp = cohorts['83129'][2]
    rows = []
    for sig in ['TNFA', 'RELA']:
        for c in ['ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore']:
            rr = stats.spearmanr(zp[sig], zp[c])
            rows.append(dict(cohort='GSE83129', signature=sig, composition=c,
                             n=len(zp), rho=rr.statistic, p=rr.pvalue))
    bh = multipletests([r['p'] for r in rows], method='fdr_bh')[1]
    for r, p in zip(rows, bh):
        r['p_BH'] = p
    g_rows.extend(rows)

    # ---------- GSE28702 lesion split ----------
    sdrf = pd.read_csv(ROOT / 'data' / 'sources' / 'E-GEOD-28702.sdrf.txt', sep='\t')
    gc = 'Hybridization Name'
    lc = next(c for c in sdrf if 'lesion' in c.lower())
    les = sdrf.drop_duplicates(gc).set_index(gc)[lc]
    d28 = cohorts['28702'][1]
    les = les.reindex(d28.index)
    lesion_rows = []
    for sig, label in [('TNFA', 'TNFA/NF-kB ssGSEA'), ('RELA', 'RELA ulm activity')]:
        for scope, sel in [('all samples', pd.Series(True, index=d28.index)),
                           ('primary lesions only', les.str.lower().eq('primary')),
                           ('metastatic lesions only', les.str.lower().eq('metastasis'))]:
            dd = d28.loc[sel[sel].index]
            u = mwu(dd[sig], dd.R)
            lesion_rows.append(dict(variable=label, scope=scope, n_R=u['n_R'],
                                    n_NR=u['n_NR'],
                                    median_R=float(dd.loc[dd.R.eq(1), sig].median()),
                                    median_NR=float(dd.loc[dd.R.eq(0), sig].median()),
                                    MWU_p=u['p']))

    # ---------- Patient_pooled: frozen patient-level synthesis ----------
    # Per-cohort Cliff delta with within-cohort stratified bootstrap variance
    # (10000 resamples per response group, seed 20261030), inverse-variance
    # fixed-effect pool over the two pretreatment cohorts, van Elteren
    # stratified statistic (centered cohort U, weights 1/(N+1), tie-corrected
    # variance) and descriptive heterogeneity. Post-treatment GSE69657 is in
    # the direction table only.
    LABEL = {'TNFA': 'TNFA_NFKB_ssGSEA', 'RELA': 'RELA_ulm_activity'}
    effects, values_rows, ve = [], [], {}
    for g, level, timing in [
            ('28702', 'sample = unique patient', 'pre-treatment; pooled'),
            ('69657', 'sample = unique patient', 'post-treatment; not pooled'),
            ('83129', 'patient', 'pre-treatment; pooled')]:
        z = cohorts[g][2].copy()
        if g == '83129':
            z.index = [f'patient {int(p)}' for p in z.index]
        for sig in ['TNFA', 'RELA']:
            variable = LABEL[sig]
            z[variable] = pd.to_numeric(z[sig], errors='raise')
            a = z.loc[z.R.eq(1), variable].to_numpy(float)
            c = z.loc[z.R.eq(0), variable].to_numpy(float)
            delta = float(np.sign(a[:, None] - c).mean())
            rng = np.random.default_rng(SEED)
            boot = np.empty(10000)
            for j in range(10000):
                aa = rng.choice(a, len(a), replace=True)
                cc = rng.choice(c, len(c), replace=True)
                boot[j] = np.sign(aa[:, None] - cc).mean()
            n = len(a) + len(c)
            ranks = stats.rankdata(np.r_[a, c])
            u = ranks[:len(a)].sum() - len(a) * (len(a) + 1) / 2
            _, counts = np.unique(ranks, return_counts=True)
            var_u = len(a) * len(c) / 12 * (n + 1 - (counts ** 3 - counts).sum() / (n * (n - 1)))
            ve[(g, variable)] = (u - len(a) * len(c) / 2, var_u, 1 / (n + 1))
            obs3 = next(r['observed_delta'] for r in d_rows
                        if r['cohort'] == f'GSE{g}' and r['variable'] ==
                        ('TNFA_NFkB_ssGSEA' if sig == 'TNFA' else 'RELA_ulm_activity'))
            agree = ('consistent at displayed precision'
                     if abs(delta - round(obs3, 3)) <= 0.0005 + 1e-12 else 'differs')
            effects.append(dict(cohort=f'GSE{g}', variable=variable, level=level,
                                timing=timing, n=n, n_R=len(a), n_NR=len(c),
                                delta=delta, bootstrap_SE=boot.std(ddof=1),
                                ci_low=np.quantile(boot, .025),
                                ci_high=np.quantile(boot, .975),
                                delta_GEO_statistics=round(obs3, 3),
                                delta_agreement=agree,
                                used_units=';'.join(z.index), seed=SEED,
                                bootstrap_replicates=10000))
            for unit, row in z.iterrows():
                values_rows.append(dict(cohort=f'GSE{g}', unit=unit,
                                        response='R' if row.R == 1 else 'NR',
                                        variable=variable, value=row[variable]))
    effects = pd.DataFrame(effects)
    pooled = []
    for variable, gset in effects[effects.cohort.ne('GSE69657')].groupby(
            'variable', sort=False):
        w = 1 / gset.bootstrap_SE.to_numpy() ** 2
        effect = float(np.sum(w * gset.delta) / w.sum())
        se = float(np.sqrt(1 / w.sum()))
        qeff = float(np.sum(w * (gset.delta - effect) ** 2))
        u_sum, var_sum = 0.0, 0.0
        for co in gset.cohort:
            uc, vc, wc = ve[(co.replace('GSE', ''), variable)]
            u_sum += wc * uc
            var_sum += wc * wc * vc
        zstat = u_sum / np.sqrt(var_sum)
        pooled.append(dict(variable=variable, cohorts='GSE28702;GSE83129',
                           n_cohorts=2, n=109, pooled_delta=effect, pooled_SE=se,
                           ci_low=effect - stats.norm.ppf(.975) * se,
                           ci_high=effect + stats.norm.ppf(.975) * se,
                           p=2 * stats.norm.sf(abs(effect / se)),
                           van_Elteren_z=zstat,
                           van_Elteren_p=2 * stats.norm.sf(abs(zstat)),
                           Cochran_Q=qeff, Q_df=1, Q_p=stats.chi2.sf(qeff, 1),
                           I_squared=max(0, (qeff - 1) / qeff) if qeff else 0,
                           weighting='inverse within-cohort stratified-bootstrap '
                                     'variance; fixed effect'))
        effects.loc[gset.index, 'pool_weight_fraction'] = w / w.sum()
    pooled = pd.DataFrame(pooled)
    pooled['p_BH'] = multipletests(pooled.p, method='fdr_bh')[1]
    pooled.to_csv(ROOT/'work/geo_pooled_statistics.csv',index=False)
    effects.to_csv(ROOT/'work/geo_cohort_effects.csv',index=False)
    pp = pooled
    # GSE28702 sample-to-patient identity verification from the SDRF
    sdrf_id = pd.read_csv(ROOT / 'data' / 'sources' / 'E-GEOD-28702.sdrf.txt', sep='\t')
    sdrf_id = sdrf_id.drop_duplicates('Hybridization Name')
    sdrf_id['case_id'] = sdrf_id['Comment [Sample_title]'].str.extract(r'#(\d+)')
    assert sdrf_id.case_id.notna().all() and len(sdrf_id) == 83
    sdrf_id = sdrf_id.sort_values('Hybridization Name', ascending=False)
    id_cols = ['Hybridization Name', 'case_id', 'Comment [Sample_title]',
               'Characteristics[lesion]', 'Characteristics[mfolfox6]']
    sdrf_id = sdrf_id[id_cols].rename(columns={'Hybridization Name': 'GSM'})

    # ---------- MeanRank_sensitivity (GEO rows) ----------
    ih_rows = []
    for g in ['28702', '69657']:
        d = cohorts[g][1]
        r = stats.spearmanr(d.TNFA, d.mean_rank)
        ih_rows.append(dict(**{'cohort/level': f'GSE{g} (sample level)'}, n=len(d),
                            spearman_rho_GSVA_vs_mean_rank=r.statistic,
                            R2_GSVA=np.nan, R2_mean_rank=np.nan, note=np.nan))
    for level, z in [('GSE83129 (sample level)', cohorts['83129'][1]),
                     ('GSE83129 (patient level, per-patient means)', cohorts['83129'][2])]:
        r = stats.spearmanr(z.TNFA, z.mean_rank)
        r2s = {}
        for sc, key in [('TNFA', 'R2_GSVA'), ('mean_rank', 'R2_mean_rank')]:
            dd = z[[sc, 'ESTIMATE:StromalScore', 'ESTIMATE:ImmuneScore']].dropna()
            X = np.column_stack([np.ones(len(dd)), dd['ESTIMATE:StromalScore'],
                                 dd['ESTIMATE:ImmuneScore']])
            y = dd[sc].values
            b, *_ = np.linalg.lstsq(X, y, rcond=None)
            r2s[key] = 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()
        ih_rows.append(dict(**{'cohort/level': level}, n=len(z),
                            spearman_rho_GSVA_vs_mean_rank=r.statistic,
                            R2_GSVA=r2s['R2_GSVA'], R2_mean_rank=r2s['R2_mean_rank'],
                            note=np.nan))

    # ---------- write sheets ----------
    s = Sheet('GEO_statistics')
    s.row(0, ['GEO patient-cohort statistics. Supports Results (patient cohorts) '
              'and Discussion heterogeneity statements.', np.nan])
    s.row(2, ['A. Treatment response association, unadjusted vs composition-adjusted'])
    s.row(3, cols_a)
    rn = 4
    for r in q[cols_a].itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    s.row(rn, ['NOTE: p_residual_Wilcoxon_BH = BH correction across the six '
               'residual tests; p_unadjusted_Wilcoxon_BH across the six unadjusted tests.'])
    s.row(11, ['B. NF-kB activity by consensus molecular subtype (Kruskal-Wallis)'])
    hdr_b = ['cohort', 'assignment', 'n', 'KW_p_NFkB_ssGSEA', 'n_CMS1', 'n_CMS2',
             'n_CMS3', 'n_CMS4', 'median_ssTNA_CMS1', 'median_ssTNA_CMS2',
             'median_ssTNA_CMS3', 'median_ssTNA_CMS4']
    immune_headers=[f'median_ImmuneScore_CMS{i}' for i in range(1,5)]
    for rn in (12,16):
        s.row(rn,hdr_b)
        # Columns M:P are left empty; ImmuneScore medians are written to Q:T.
        s.row(rn,immune_headers,17)
    for row in cms_rows:
        index=['GSE28702','GSE69657','GSE83129'].index(row['cohort'])
        rn=(13 if row['assignment'].startswith('NTP') else 17)+index
        s.row(rn, [row[c] for c in hdr_b])
        s.row(rn,[row[c] for c in immune_headers],17)
    s.row(20, ['NOTE: Primary CMS assignment is the native CMScaller NTP call '
               '(seed 42, 1000 permutations, FDR < 0.05); ESTIMATE ImmuneScore '
               'medians are shown per subtype.'])
    s.row(21, ['C. Variance in NF-kB signature activity explained by ESTIMATE scores (OLS R2)'])
    hdr_c = ['cohort', 'signature', 'n', 'R2_stromal_immune', 'R2_with_purity']
    s.row(22, hdr_c); rn=23
    for r in c_rows:
        s.row(rn, [r[c] for c in hdr_c]); rn += 1
    s.row(29, ['NOTE: ESTIMATE computed with tidyestimate 1.1.0 (Affymetrix mode, '
               'find_alias = TRUE) after filtering to common genes.'])
    s.row(30, ['D. Minimum detectable effect at 80% power and observed response effects'])
    hdr_d = ['cohort', 'level', 'variable', 'n_R', 'n_NR', 'MDES_delta_80power',
             'MDES_shift_d_80power', 'observed_delta', 'bootstrap_CI_low', 'bootstrap_CI_high']
    s.row(31, hdr_d); rn=32
    for r in d_rows:
        s.row(rn, [r[c] for c in hdr_d]); rn += 1
    s.row(38, ["NOTE: MDES_delta_80power = smallest Cliff's delta detectable with "
               "power >= 0.80 (two-sided Wilcoxon rank-sum simulation, 20,000 "
               "replicates, seed 20261030); MDES_shift_d_80power = sqrt(2) * "
               "Phi^-1((1 + MDES_delta)/2)."])
    s.row(46, ['E. ESTIMATE composition correlations (Spearman, per cohort)'])
    hdr_f = ['cohort', 'signature', 'composition', 'n', 'rho', 'p', 'p_BH']
    s.row(47, hdr_f)
    for r in f_rows:
        ci=['GSE28702','GSE69657','GSE83129'].index(r['cohort'])
        si=['TNFA','RELA'].index(r['signature'])
        ei=['ESTIMATE:StromalScore','ESTIMATE:ImmuneScore'].index(r['composition'])
        s.row(48+12*ci+6*si+ei,[r[c] for c in hdr_f])
    s.row(85, ['NOTE: p_BH = BH correction within each cohort across the four tests.'])
    s.row(86, ['F. GSE83129 patient-level ESTIMATE composition correlations'])
    s.row(87, hdr_f)
    for r in g_rows:
        si=['TNFA','RELA'].index(r['signature'])
        ei=['ESTIMATE:StromalScore','ESTIMATE:ImmuneScore'].index(r['composition'])
        s.row(88+5*si+ei,[r[c] for c in hdr_f])
    s.row(98, ['NOTE: p_BH = BH correction across the four patient-level tests.'])
    s.save()

    # CMS_NTP sheet
    s = Sheet('CMS_NTP')
    s.row(0, ['Primary CMS assignment: CMScaller NTP on log2-scale expression (GSE28702 and '
              'GSE69657 log2-transformed, values below 1 set to 1; seed 42, 1000 permutations, '
              'FDR < 0.05); sensitivity: within-cohort z-scored ssGSEA of the four '
              'CMScaller template sets.'])
    hdr = ['cohort', 'samples_analyzed', 'patients', 'unclassified_samples',
           'unclassified_fraction', 'patients_with_no_classification',
           'classified_units', 'patient_CMS_distribution', 'KW_p_NFkB_ssGSEA_NTP']
    s.row(1,hdr)
    rn = 2
    for g in ['28702', '69657', '83129']:
        d = cohorts[g][1]
        z = cohorts[g][2]
        uncl = int(d.CMS_NTP.isna().sum())
        pat_no_class = int(z.CMS_NTP.isna().sum()) if g == '83129' else 0
        dist = z.CMS_NTP.value_counts().sort_index()
        dist_str = ', '.join(f'{k}={v}' for k, v in dist.items())
        kw = [r for r in cms_rows
              if r['cohort'] == f'GSE{g}' and r['assignment'].startswith('NTP')][0]
        n_classified_units = int(z.CMS_NTP.notna().sum())  # NTP-classified units: samples (28702/69657) or patients (83129)
        s.row(rn, [f'GSE{g}', len(d), d.patient.nunique(), uncl,
                   uncl / len(d), pat_no_class, n_classified_units,
                   dist_str, kw['KW_p_NFkB_ssGSEA']])
        rn += 1
    s.row(rn, ['NOTE: GSE83129 patient-level calls are majority calls across '
               'classifiable samples; patients with no classifiable sample are '
               'unclassified. Split-call ties use first classifiable sample in dataset order.'])
    rn = 7
    s.row(rn,['A. NTP-classified vs NTP-unclassified units (selection check)']); rn += 1
    s.row(rn,['cohort','level','variable','n_classified','n_unclassified',
              'median_classified','median_unclassified','MWU_p','cliffs_delta']);rn += 1
    fisher_rows=[]
    for g,(_,d,z) in cohorts.items():
        unit = z if g=='83129' else d
        classified = unit.CMS_NTP.notna()
        level = 'patient' if g=='83129' else 'sample'
        for sig,label in [('TNFA','ss_TNFA'),('RELA','ulm_RELA')]:
            a = unit.loc[classified,sig].dropna()
            b = unit.loc[~classified,sig].dropna()
            u = stats.mannwhitneyu(a,b,alternative='two-sided')
            s.row(rn,[f'GSE{g}',level,label,len(a),len(b),a.median(),b.median(),
                      u.pvalue,2*u.statistic/(len(a)*len(b))-1]);rn += 1
        counts=[int((classified & unit.R.eq(1)).sum()),int((classified & unit.R.eq(0)).sum()),
                int((~classified & unit.R.eq(1)).sum()),int((~classified & unit.R.eq(0)).sum())]
        fisher_rows.append([f'GSE{g}',level]+counts+[stats.fisher_exact(np.array(counts).reshape(2,2)).pvalue])
    s.row(rn,['cohort','level','classified_R','classified_NR','unclassified_R','unclassified_NR','Fisher_p']);rn+=1
    for row in fisher_rows:s.row(rn,row);rn+=1
    s.row(19,['Classifiability checks are descriptive; non-significance does not establish absence of selection bias.'])
    s.row(21,['B. Within-cohort z-scored ssGSEA assignment (sensitivity) and agreement with NTP'])
    s.row(22,['cohort','level','n','KW_p_NFkB_ssGSEA_z','n_CMS1','n_CMS2','n_CMS3','n_CMS4','kappa_vs_NTP'])
    from sklearn.metrics import cohen_kappa_score
    for rn,(g,(_,d,z)) in enumerate(cohorts.items(),23):
        unit = z if g=='83129' else d
        ok = unit.CMS_NTP.notna() & unit.CMS_zssGSEA.notna()
        kw = stats.kruskal(*[unit.loc[unit.CMS_zssGSEA.eq(c),'TNFA'].dropna()
                            for c in CMS_SETS if unit.CMS_zssGSEA.eq(c).any()])
        kappa = cohen_kappa_score(unit.loc[ok,'CMS_NTP'],unit.loc[ok,'CMS_zssGSEA'])
        s.row(rn,[f'GSE{g}','patient (majority call)' if g=='83129' else 'sample',
                  len(unit),kw.pvalue]+[int(unit.CMS_zssGSEA.eq(c).sum()) for c in CMS_SETS]+[kappa])
    s.row(26,['Z-scored template scores classify all units. Patient activity is the mean across all samples; '
              'patient CMS uses majority call, first classifiable sample to break ties. '
              'Kappa uses NTP-classifiable units only.'])
    s.save()

    # GSE28702_lesion
    s = Sheet('GSE28702_lesion')
    s.row(0, ['variable', 'scope', 'n_R', 'n_NR', 'median_R', 'median_NR', 'MWU_p'])
    for i, r in enumerate(lesion_rows, 1):
        s.row(i, [r['variable'], r['scope'], r['n_R'], r['n_NR'], r['median_R'],
                  r['median_NR'], r['MWU_p']])
    s.save()

    # Patient_pooled (full block layout)
    s = Sheet('Patient_pooled')
    rn = 0
    s.row(rn, ['Pretreatment fixed-effect Cliff delta; BH across two readouts']); rn += 1
    s.row(rn, list(pp.columns)); rn += 1
    for r in pp.itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    rn += 2
    s.row(rn, ['Three-cohort directions and within-cohort bootstrap uncertainty']); rn += 1
    s.row(rn, list(effects.columns)); rn += 1
    for r in effects.itertuples(index=False):
        s.row(rn, [np.nan if (isinstance(v, float) and not np.isfinite(v)) else v
                   for v in r]); rn += 1
    rn += 2
    s.row(rn, ['Analysis-unit scores']); rn += 1
    s.row(rn, ['cohort', 'unit', 'response', 'variable', 'value']); rn += 1
    for r in values_rows:
        s.row(rn, [r['cohort'], r['unit'], r['response'], r['variable'], r['value']]); rn += 1
    rn += 2
    s.row(rn, ['GSE28702 sample-to-patient metadata verification']); rn += 1
    s.row(rn, list(sdrf_id.columns)); rn += 1
    for r in sdrf_id.itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    rn += 2
    s.row(rn, ['Pooled analysis methods']); rn += 1
    s.row(rn, ['effect', 'primary', 'secondary', 'exclusion']); rn += 1
    s.row(rn, [
        'Cliff delta: responder minus non-responder. GSE28702 83 unique patients; '
        'GSE83129 26 patient means.',
        'Fixed effect, inverse stratified-bootstrap variance; 10000 resamples within '
        'each response group; seed 20261030; normal CI and p; BH across two readouts.',
        'Van Elteren: centered cohort U, weights 1/(N+1), tie-corrected variance, '
        'asymptotic two-sided normal p; no continuity correction.',
        'Post-treatment GSE69657 is in the direction table only. Q and I-squared are '
        'descriptive with two pretreatment cohorts.'])
    s.save()

    # Fig4 per-sample table
    s = Sheet('Fig4')
    s.row(0, ['GSM_ID', 'Cohort', 'Patient_ID', 'Response', 'TNFA_NFKB_ssGSEA',
              'RELA_ulm_activity', 'CMS_NTP', 'CMS_zssGSEA', 'TNFA_mean_rank'])
    rn = 1
    for g in ['28702', '69657', '83129']:
        d = cohorts[g][1]
        for idx, r in d.iterrows():
            s.row(rn, [idx, f'GSE{g}', r.patient if g == '83129' else np.nan,
                       'R' if r.R == 1 else 'NR', r.TNFA, r.RELA,
                       r.CMS_NTP if isinstance(r.CMS_NTP, str) else np.nan,
                       r.CMS_zssGSEA if isinstance(r.CMS_zssGSEA, str) else np.nan,
                       r.mean_rank])
            rn += 1
    rn = 149
    s.row(rn,['Patient_ID','Cohort','Response','TNFA_NFKB_ssGSEA',
              'RELA_ulm_activity','CMS_NTP','CMS_zssGSEA','TNFA_mean_rank']);rn += 1
    for patient,r in cohorts['83129'][2].iterrows():
        s.row(rn,[patient,'GSE83129','R' if r.R==1 else 'NR',r.TNFA,r.RELA,
                  r.CMS_NTP,r.CMS_zssGSEA,r.mean_rank]);rn += 1
    s.save()

    # MeanRank_sensitivity (GEO rows; CPTAC rows appended by the CPTAC producer)
    s = Sheet('MeanRank_sensitivity')
    s.row(0, ['Sensitivity: mean within-sample rank of the TNFA genes versus GSVA 2.0.0 '
              'ssGSEA (alpha = 0.25).'])
    s.row(1, ['Same 200-gene TNFA set. Mean-rank scores are in Fig4 column TNFA_mean_rank.'])
    s.row(3, ['cohort/level', 'n', 'spearman_rho_GSVA_vs_mean_rank', 'R2_GSVA',
              'R2_mean_rank', 'note'])
    rn = 4
    for r in ih_rows:
        s.row(rn, [r['cohort/level'], r['n'], r['spearman_rho_GSVA_vs_mean_rank'],
                   r['R2_GSVA'], r['R2_mean_rank'], r['note']])
        rn += 1
    s.save()

    pd.DataFrame(ih_rows).to_csv(RESULTS / 'mean_rank_geo_rows.csv', index=False)
    print('GEO_statistics, CMS_NTP, GSE28702_lesion, Patient_pooled, Fig4, '
          'MeanRank_sensitivity (GEO rows) written')
    print(q[cols_a].to_string(index=False))
    print(pp.to_string(index=False))


if __name__ == '__main__':
    main()
