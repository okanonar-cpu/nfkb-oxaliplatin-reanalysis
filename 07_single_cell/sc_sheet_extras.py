"""SingleCell_dissociation and SingleCell_decomposition sheets.

Every block is computed from the single-cell pipeline outputs (work/out)
and the author signature sources (data/sources).
"""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
SRC = ROOT / 'data' / 'sources'
OUT = ROOT / 'work' / 'out'
RESULTS = ROOT / 'work' / 'results'
import sys
sys.path.insert(0, str(ROOT / 'lib'))

import numpy as np
import pandas as pd


def write_block(s, row, title, df):
    """Title row, header row, data rows; two blank rows before each block."""
    s.row(row, [title])
    s.row(row + 1, [str(c) for c in df.columns])
    for i, r in enumerate(df.itertuples(index=False, name=None), start=row + 2):
        vals = []
        for v in r:
            if v is None or (isinstance(v, float) and not np.isfinite(v)):
                vals.append(None)
            elif isinstance(v, (np.integer,)):
                vals.append(int(v))
            elif isinstance(v, (np.floating,)):
                vals.append(float(v))
            elif isinstance(v, (np.bool_,)):
                vals.append(bool(v))
            else:
                vals.append(v)
        s.row(i, vals)
    return row + 2 + len(df) + 2


def f1_overlap():
    gm = pd.read_csv(SRC / 'signature_gene_mapping.csv')
    genes = set(np.load(OUT / 'sc_genes.npy', allow_pickle=True))
    rows = []
    for label, flag in [('original', None), ('van den Brink removed', 'van_den_Brink_remove'),
                        ("O'Flanagan removed", 'OFlanagan_remove')]:
        use = np.ones(len(gm), bool) if flag is None else ~gm[flag].to_numpy(bool)
        gs = gm.loc[use, 'signature_gene']
        rows.append(dict(analysis='F1 signature overlap', signature=label,
                         input_genes=200, removed_genes=int((~use).sum()),
                         retained_genes=int(use.sum()),
                         observed_genes=int(gs.isin(genes).sum()),
                         removed_gene_list=';'.join(gm.loc[~use, 'signature_gene']),
                         retained_gene_list=';'.join(gs)))
    return pd.DataFrame(rows)


def f_type_delivery():
    typ = pd.read_csv(OUT / 'F_type_summaries.csv')
    ref = typ[typ.signature.eq('original')].set_index('cell_type')
    for key in ['mean_aucell', 'median_aucell', 'patient_mean_aucell',
                'signature_count_share']:
        typ['original_signature_' + key] = typ.cell_type.map(ref[key])
    return typ


def f_patient_comparison():
    wide = None
    for sig in ['original', 'van den Brink removed', "O'Flanagan removed"]:
        name = {'original': 'F_patient_values_original.csv',
                'van den Brink removed': 'F_patient_values_van_den_Brink_removed.csv',
                "O'Flanagan removed": 'F_patient_values_OFlanagan_removed.csv'}[sig]
        f = pd.read_csv(OUT / name).rename(columns={'index': 'patient'}).set_index('patient')
        f = f.rename(columns={c: sig + ' ' + c for c in f})
        wide = f if wide is None else wide.join(f)
    return wide.reset_index()


def f_statistics_delivery():
    ff = pd.read_csv(OUT / 'F_statistics.csv')
    ref = ff[ff.signature.eq('original') & ff.comparison.notna()].set_index('comparison')
    for key in ['rho', 'p', 'p_BH', 'ci_low', 'ci_high', 'rho_difference',
                'bootstrap_low', 'bootstrap_high']:
        if key in ff:
            ff['original_signature_' + key] = ff.comparison.map(ref[key])
    return ff


def main():
    from sheet_output import Sheet

    # ---- SingleCell_dissociation ----
    s = Sheet('SingleCell_dissociation')
    row = 0
    vm = pd.read_csv(SRC / 'van_den_Brink_orthology_mapping.csv')
    row = write_block(s, row, 'van den Brink 2017 primary signature: complete mouse '
                              'list and one-to-one human mapping', vm)
    secondary = pd.read_csv(SRC / 'OFlanagan_coregene.csv').drop(
        columns=['cellranger_version', 'pseudobulk'])
    assert len(secondary) == 512
    row = write_block(s, row, "O'Flanagan 2019: complete author-defined 512-core list",
                      secondary)
    gm = pd.read_csv(SRC / 'signature_gene_mapping.csv')
    row = write_block(s, row, 'NF-kB genes retained and removed under each signature', gm)
    row = write_block(s, row, 'Signature overlap and observed genes', f1_overlap())
    row = write_block(s, row, 'Cell-type scores: original and removed signatures',
                      f_type_delivery())
    row = write_block(s, row, 'Patient scores side by side', f_patient_comparison())
    prov = pd.DataFrame([
        dict(source='van den Brink 2017, Nature Methods, DOI 10.1038/nmeth.4437; '
                    'Supplementary Table 5',
             method='Mouse author list; one-to-one Ensembl/HGNC human orthologs; '
                    'not an uppercase conversion'),
        dict(source="O'Flanagan 2019, Genome Biology, DOI 10.1186/s13059-019-1830-0; "
                    'author 512-core list',
             method='Secondary signature, not a replacement; unnamed identifiers retained'),
        dict(source='GSE132465 tumor atlas',
             method='AUCell decoupler 2.2.0; fixed 27485-gene background; '
                    'removed-gene scores alter signature content')])
    row = write_block(s, row, 'Provenance and score interpretation', prov)
    s.save()

    # ---- SingleCell_decomposition ----
    s = Sheet('SingleCell_decomposition')
    row = 0
    row = write_block(s, row,
                      'F3-F5: counterfactual fits, uncertainty and dependent differences',
                      f_statistics_delivery())
    sh = pd.read_csv(OUT / 'F3_shapley.csv')
    row = write_block(s, row,
                      'Exact Shapley covariance allocation; 22 complete and 23 '
                      'imputed patients', sh)
    chk = pd.read_csv(OUT / 'F3_shapley_checks.csv').drop(columns=['seconds'])
    row = write_block(s, row, 'Shapley additivity checks', chk)
    pv = pd.read_csv(OUT / 'F3_shapley_patient_values.csv')
    row = write_block(s, row, 'Patient-level Shapley contributions', pv)
    interp = pd.DataFrame([dict(
        method='Primary: 22 complete patients. Secondary: 23 patients; only SMC21 '
               'endothelial profile imputed from equal-patient observed mean.',
        limitation='Counterfactual R-squared values are not additive causal fractions. '
                   'Shapley allocates covariance and interactions, not causal cellular '
                   'production.',
        CI='Bootstrap 10000; seed 20261030; cohort-reference-conditional intervals. '
           'F4/F5 use 23 patients.')])
    row = write_block(s, row, 'Counterfactual interpretation', interp)
    s.save()
    print('SingleCell sheets written')


if __name__ == '__main__':
    main()
