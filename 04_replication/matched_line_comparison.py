"""B3 matched-line comparison sheet (Matched_line_comparison).

Populations: PRISM42 (lines with GDSC2 LN_IC50/AUC and PRISM oxaliplatin AUC),
CTRP64 (GDSC2 LN_IC50/AUC with CTRP DepMap and CTRP original oxaliplatin AUC),
and the triple overlap. Readouts: TNFA ssGSEA, RELA ULM, anti-apoptotic set.
Dependent rho differences use Zou (2007) CIs and 10,000-resample line
bootstrap with NumPy default_rng(20261030) (lib/ah_common.difference).
"""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'
import sys
sys.path.insert(0, str(ROOT / 'lib'))

import re
import numpy as np
import pandas as pd
from ah_common import corr, difference


def main():
    # Reference cohort construction groups raw GDSC2 rows by ModelID
    # (pandas groupby default sort=True). Preserve that deterministic order:
    # a fixed RNG seed alone does not define a bootstrap if row order changes.
    d = pd.read_csv(OUT / 'cohort_table.csv', index_col=0).sort_index()
    d['pancreas'] = (d['lineage'] == 'Pancreas').astype(int)
    pr = pd.read_pickle(OUT / 'out' / 'prism_selected.pkl')
    ct = pd.read_pickle(OUT / 'out' / 'ctrp_depmap.pkl').set_index('cell_line_display_name')
    co = pd.read_pickle(OUT / 'out' / 'ctrp_original.pkl')
    meta = pd.read_csv(ROOT / 'data' / 'raw' / 'Model.csv').set_index('ModelID')
    n2i = pd.Series(meta.index, index=meta['StrippedCellLineName'].map(
        lambda x: re.sub('[^a-z0-9]', '', str(x).lower())))
    ox = [c for c in ct.columns if 'OXALIPLATIN' in str(c).upper()][0]
    ct_id = pd.Series(ct[ox].values, index=ct.index.map(
        lambda x: n2i.get(re.sub('[^a-z0-9]', '', str(x).lower()))))
    ct_id = ct_id[~ct_id.index.duplicated(keep='first')]
    d['PRISM_AUC'] = pr[pr.name.eq('oxaliplatin')].set_index('depmap_id').auc.reindex(d.index)
    d['CTRP_AUC'] = ct_id.reindex(d.index)
    d['CTRP_ORIG_AUC'] = co[375582].reindex(d.index)  # oxaliplatin master_cpd_id

    reads = [('TNFA', 'sig'), ('RELA ULM', 'RELA'), ('ANTIAPOP', 'antia')]
    rows = []

    def block(pop, s1, s2, m1, m2, y1, y2, sub, read, rcol, adj, covs):
        add = rows.append
        add(dict(analysis='B3 matched rho difference', population=pop, screen=s1,
                 comparison=s2, metric=m1, readout=read, adjustment=adj,
                 family=f'B3diff:{s2}:{pop}',
                 **difference(sub, rcol, y1, y2, covs)))
        add(dict(analysis='B3 matched correlation', population=pop, screen=s1,
                 comparison=s2, metric=m1, readout=read, adjustment=adj,
                 family=f'B3rho:{s1}:{s2}:{m1}:{pop}:{adj}',
                 **corr(sub, rcol, y1, covs)))
        add(dict(analysis='B3 matched correlation', population=pop, screen=s2,
                 comparison=s2, metric=m2, readout=read, adjustment=adj,
                 family=f'B3rho:{s2}:{s2}:{m1}:{pop}:{adj}',
                 **corr(sub, rcol, y2, covs)))

    # Preserve the published neutral layout: population, comparison, endpoint,
    # readout, adjustment; dependent difference precedes its two correlations.
    for pop in ['PRISM42', 'CTRP64', 'triple']:
        required = ['LN_IC50','AUC']
        required += ['PRISM_AUC'] if pop == 'PRISM42' else ['CTRP_AUC','CTRP_ORIG_AUC']
        if pop == 'triple':
            required += ['PRISM_AUC']
        sub = d.dropna(subset=required)
        comparisons = [('PRISM','PRISM_AUC')] if pop == 'PRISM42' else [
            ('CTRP DepMap','CTRP_AUC'), ('CTRP original','CTRP_ORIG_AUC')]
        if pop == 'triple':
            comparisons = [('PRISM','PRISM_AUC')] + comparisons
        for other, endpoint in comparisons:
            for metric in ['LN_IC50','AUC']:
                for read, rcol in reads:
                    for adj,covs in [('marginal',()),('lineage',('pancreas',))]:
                        block(pop,'GDSC2',other,metric,'AUC',metric,endpoint,
                              sub,read,rcol,adj,covs)

    res = pd.DataFrame(rows)
    from statsmodels.stats.multitest import multipletests
    res['p_BH'] = np.nan
    # Both rho and dependent-difference rows carry prespecified families.
    # The rho families must be populated; an empty family would drop a block.
    for fam, grp in res.groupby('family'):
        res.loc[grp.index, 'p_BH'] = multipletests(grp['p'], method='fdr_bh')[1]
    columns=['analysis','population','screen','comparison','metric','readout',
             'adjustment','family','n','k','df','rho_gdsc','rho_other',
             'rho_between_endpoints','rho_difference','p','zou_low','zou_high',
             'used_lines','bootstrap_low','bootstrap_high','bootstrap_valid',
             'bootstrap_total','rho','ci_low','ci_high','status','p_BH']
    res=res.reindex(columns=columns)
    res.to_csv(OUT/'matched_line_statistics.csv',index=False)
    from sheet_output import Sheet
    sheet=Sheet('Matched_line_comparison')
    sheet.add(0,1,'Matched-line correlations and dependent differences')
    sheet.row(1,columns)
    for row,values in enumerate(res.itertuples(index=False,name=None),2):
        sheet.row(row,values)
    sheet.save()
    print('Matched_line_comparison:', len(res), 'rows; ns:', sorted(res.n.unique()))


if __name__ == '__main__':
    main()
