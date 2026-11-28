"""Derive the drug-response analysis pickles from the public raw data.

Source assembly for the replication analyses (Supplementary Methods S2): DepMap model mapping, GDSC2 fitted responses, PRISM
secondary-screen record selection, CTRPv2 original-release curve aggregation,
and the 71-line analytic cohort with the DepMap CTRPv2 oxaliplatin AUC.

Inputs  : data/raw (Model.csv, GDSC2_fitted_dose_response_27Oct23.xlsx,
          secondary-screen-dose-response-curve-parameters.csv,
          Drug_sensitivity_AUC_(CTD^2)_subsetted.csv, CTRPv2.0_2015 zip),
          work/cohort_table.csv (stage 02 output)
Outputs : work/out/{cohort_enriched,model,gdsc,prism_raw,prism_selected,
          ctrp_depmap,compounds,ctrp_original}.pkl,
          work/out/A_cell_mapping.csv, A_curve_aggregation.csv,
          A_experiment_mapping.csv, prep_summary.json
"""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
OUTDIR = ROOT / 'work' / 'out'

import re, json, zipfile
import numpy as np
import pandas as pd

PRISM_TOP = 10.2704   # uM, PRISM secondary-screen top dose (SM S7)
CTRP_TOP = 66.0       # uM, CTRPv2 top test concentration


def norm(s):
    return re.sub('[^a-z0-9]', '', str(s).lower())


def select(p):
    """PRISM record selection: prefer MTS010 when a line-drug was screened twice."""
    p = p.copy()
    p['pref'] = (p.screen_id == 'MTS010').astype(int)
    old = p.sort_values('pref').drop_duplicates(['depmap_id', 'name']).set_index(['depmap_id', 'name'])
    grp = p.groupby(['depmap_id', 'name'], observed=True)
    screens = grp.screen_id.nunique()
    mts = p[p.screen_id.eq('MTS010')].drop_duplicates(['depmap_id', 'name']).set_index(['depmap_id', 'name'])
    override = screens.index[(screens > 1) & screens.index.isin(mts.index)]
    new = old.copy()
    new.loc[override, :] = mts.loc[override, new.columns]
    chosen = new.reset_index()
    return chosen


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    cohort_table = pd.read_csv(OUT / 'cohort_table.csv')
    cohort_ids = list(cohort_table['ModelID'])
    assert len(cohort_ids) == 71

    model = pd.read_csv(RAW / 'Model.csv')

    # GDSC2 fitted dose responses mapped to DepMap ModelIDs
    gd = pd.read_excel(RAW / 'GDSC2_fitted_dose_response_27Oct23.xlsx')
    sm = model.dropna(subset=['SangerModelID']).drop_duplicates('SangerModelID').set_index('SangerModelID').ModelID
    cm = model.dropna(subset=['COSMICID']).drop_duplicates('COSMICID').set_index('COSMICID').ModelID
    gd['ModelID'] = gd.SANGER_MODEL_ID.map(sm).fillna(gd.COSMIC_ID.map(cm))
    gd = gd[gd.ModelID.isin(cohort_ids)].copy()

    # PRISM secondary-screen dose-response curve parameters, cohort lines only
    pparts = []
    for p in pd.read_csv(RAW / 'secondary-screen-dose-response-curve-parameters.csv',
                         chunksize=100000, low_memory=False):
        p = p[p.depmap_id.isin(cohort_ids)].copy()
        p['row_id'] = p.index
        pparts.append(p)
    pr = pd.concat(pparts)
    chosen = select(pr)

    # DepMap portal CTRPv2 AUC matrix (documented custom export; SHA256 in
    # data/raw/download_log.csv and input_manifest.csv)
    ct = pd.read_csv(RAW / 'Drug_sensitivity_AUC_(CTD^2)_subsetted.csv').set_index('depmap_id')

    # CTRPv2 original 2015 release: curve aggregation per line-compound
    with zipfile.ZipFile(RAW / 'CTRPv2.0_2015_ctd2_ExpandedDataset.zip') as z:
        def read(name):
            return pd.read_csv(z.open(next(a for a in z.namelist() if a.endswith(name))), sep='\t')
        curves = read('v20.data.curves_post_qc.txt')
        exp = read('v20.meta.per_experiment.txt')
        cell = read('v20.meta.per_cell_line.txt')
        cpd = read('v20.meta.per_compound.txt')

    names = {}
    def add(n, mid):
        if pd.notna(n):
            names.setdefault(norm(n), set()).add(mid)
    for r in model.itertuples():
        for k in ['CellLineName', 'StrippedCellLineName']:
            add(getattr(r, k), r.ModelID)
    for mid, r in ct.iterrows():
        add(r.get('cell_line_display_name'), mid)
    mapping = []
    for r in cell.itertuples():
        hits = names.get(norm(r.ccl_name), set())
        mapping.append(dict(master_ccl_id=r.master_ccl_id, cell_name=r.ccl_name,
                            ModelID=next(iter(hits)) if len(hits) == 1 else None,
                            match_status='matched' if len(hits) == 1 else 'ambiguous' if hits else 'unmatched',
                            candidate_ids=';'.join(sorted(hits))))
    mapping = pd.DataFrame(mapping)
    assert exp.groupby('experiment_id').master_ccl_id.nunique().max() == 1, 'conflicting experiment-cell assignment'
    expmap = exp[['experiment_id', 'master_ccl_id']].drop_duplicates()
    cur = curves[['experiment_id', 'master_cpd_id', 'area_under_curve']].merge(
        expmap, on='experiment_id', validate='many_to_one')
    cur = cur.merge(mapping[['master_ccl_id', 'ModelID']], on='master_ccl_id', validate='many_to_one')
    agg = cur.dropna(subset=['ModelID']).groupby(['ModelID', 'master_cpd_id']).area_under_curve.agg(
        ['mean', 'size', 'min', 'max']).reset_index()
    original = agg.pivot(index='ModelID', columns='master_cpd_id', values='mean')

    # Analytic cohort: stage-02 table (lineage as Pancreas/Bowel) recoded 0/1
    # (Bowel=0, Pancreas=1) + DepMap CTRP AUC
    d = cohort_table.set_index('ModelID').copy()
    d['lineage'] = d['lineage'].map({'Bowel': 0, 'Pancreas': 1})
    assert d['lineage'].notna().all()
    ox_cols = [c for c in ct.columns if 'OXALIPLATIN' in str(c).upper()]
    assert len(ox_cols) == 1, ox_cols
    d['CTRP_AUC'] = ct[ox_cols[0]].reindex(d.index)
    d['CTRP_ORIGINAL'] = original.reindex(d.index).get(375582, pd.Series(dtype=float))

    for a, name in [(d, 'cohort_enriched'), (model, 'model'), (gd, 'gdsc'),
                    (pr, 'prism_raw'), (chosen, 'prism_selected'), (ct, 'ctrp_depmap'),
                    (cpd, 'compounds'), (original, 'ctrp_original')]:
        a.to_pickle(OUTDIR / f'{name}.pkl')
    mapping.to_csv(OUTDIR / 'A_cell_mapping.csv', index=False)
    agg.to_csv(OUTDIR / 'A_curve_aggregation.csv', index=False)
    exp.merge(mapping, on='master_ccl_id', validate='many_to_one').to_csv(
        OUTDIR / 'A_experiment_mapping.csv', index=False)
    summary = {'raw_curves': len(curves), 'unique_experiments': len(expmap),
               'master_cell_lines': len(cell),
               'cell_mapping': mapping.match_status.value_counts().to_dict(),
               'original_mat_shape': list(original.shape),
               'cohort_original_ox_n': int(d['CTRP_ORIGINAL'].notna().sum()),
               'cohort_depmap_ox_n': int(d['CTRP_AUC'].notna().sum())}
    (OUTDIR / 'prep_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
