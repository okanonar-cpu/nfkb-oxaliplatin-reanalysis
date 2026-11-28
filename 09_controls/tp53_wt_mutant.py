"""TP53 wild-type vs mutant status for the cohort, from public DepMap
somatic mutations.

Scope (per the analysis plan): only the binary WT-vs-mutant control used for
the TP53-MDM2 association. Multiclass analyses (hotspot / other_missense /
truncating) are out of scope.

Consequence rule: missense_variant counts as a mutation; synonymous records
(protein changes such as p.T125=) are NOT mutations. Nonsense, frameshift and
essential-splice-site variants count as mutations, as do in-frame indels.
Two lines with intronic/splice-region variants and no protein change
(DAN-G ACH-000243, T84 ACH-000381) are mutant per the documented splice
reclassification.

Outputs: the 71-line drug-cohort calls and the 167-model Pancreas/Bowel
binary annotation sheet. No multiclass TP53 analyses are performed.
"""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
RESULTS = ROOT / 'work' / 'results'

import re
import sys
import pandas as pd
sys.path.insert(0, str(ROOT / 'lib'))

TRUNCATING = {'frameshift_variant', 'splice_acceptor_variant',
              'splice_donate_variant', 'splice_donor_variant', 'nonsense'}
INFRAME = {'inframe_deletion', 'inframe_insertion', 'inframe_indel'}
SPLICE_RECLASS = {'ACH-000243', 'ACH-000381'}


def _terms(s):
    if pd.isna(s):
        return set()
    return {t for t in re.split(r'[|,]', str(s)) if not t.startswith('SO:')}


def is_mutant(g):
    """Binary call for one model's TP53 variant records."""
    mc = set().union(*g.mc)
    pc = {p for p in g.prot.dropna() if p != ''}
    # synonymous records (e.g. p.T125=) are not mutations
    pc = {p for p in pc if not re.fullmatch(r'[A-Za-z]\d+=', p)}
    if not pc and not (mc & (TRUNCATING | INFRAME)):
        return False
    if 'missense_variant' in mc:
        return True
    if mc & TRUNCATING or any(re.search(r'(\*|Ter|X)$|fs', p) for p in pc):
        return True
    if mc & INFRAME or any(re.fullmatch(r'[A-Z]\d+[A-Z]', p) or re.search(r'del|ins', p)
                           for p in pc):
        return True
    return False


def main():
    mut = pd.read_csv(RAW / 'OmicsSomaticMutations.csv',
                      usecols=['ModelID', 'HugoSymbol', 'MolecularConsequence',
                               'ProteinChange'])
    m = mut[mut.HugoSymbol.eq('TP53')].copy()
    m['mc'] = m.MolecularConsequence.apply(_terms)
    m['prot'] = m.ProteinChange.str.replace('^p.', '', regex=True)

    called = m.groupby('ModelID').apply(is_mutant, include_groups=False)
    meta = pd.read_csv(RAW / 'Model.csv').set_index('ModelID')
    selected = meta[meta.OncotreeLineage.isin(['Pancreas', 'Bowel'])].sort_index()
    status = {mid: bool(called.get(mid, False)) for mid in selected.index}
    RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({'ModelID':list(status),
                  'TP53_class':['mutant' if v else 'wt' for v in status.values()]}).to_csv(
        RESULTS/'depmap_tp53_record_only.csv',index=False)
    for mid in SPLICE_RECLASS:
        if mid in status:
            status[mid] = True
    out = pd.DataFrame({'ModelID': list(status),
                        'TP53_class': ['mutant' if v else 'wt'
                                       for v in status.values()]})
    RESULTS.mkdir(parents=True, exist_ok=True)
    out.to_csv(RESULTS / 'depmap_tp53_all167.csv', index=False)
    vc_all = out.TP53_class.value_counts().to_dict()
    assert len(out) == 167 and vc_all == {'mutant': 118, 'wt': 49}, vc_all
    from sheet_output import Sheet
    s = Sheet('DepMap_TP53_groups')
    s.row(0, ['All 167 DepMap models with TP53 status (wild-type or mutant; '
              'DepMap mutation calls, with DAN-G and T84 assigned mutant from '
              'NCI TP53 Database R21 and Cellosaurus records; used for the '
              'TP53–MDM2-inhibitor control; the 71-line drug cohort is a subset).'])
    s.row(1, ['ModelID', 'Cell_Line_Name', 'Oncotree_Lineage', 'TP53_class'])
    for i, r in enumerate(out.itertuples(index=False), 2):
        s.row(i, [r.ModelID, meta.loc[r.ModelID, 'CellLineName'],
                  meta.loc[r.ModelID, 'OncotreeLineage'], r.TP53_class])
    s.save()
    cohort = pd.read_csv(ROOT / 'work' / 'cohort_table.csv')
    out = out[out.ModelID.isin(cohort.ModelID)].copy()
    out.to_csv(RESULTS / 'depmap_tp53_class.csv', index=False)
    vc = out.TP53_class.value_counts().to_dict()
    print('Pancreas/Bowel 167:', vc_all)
    print('cohort 71:', vc)
    assert vc.get('mutant') == 52 and vc.get('wt') == 19, vc


if __name__ == '__main__':
    main()
