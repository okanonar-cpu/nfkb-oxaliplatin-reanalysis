"""Shared public-response accessors using this-run build_cohort outputs."""
import sys, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'lib'))
from ah_common import corr, cliff_ci, norm  # verified helpers: identical methods

ROOT = __import__('pathlib').Path(__file__).resolve().parents[1] / 'work'
OUT = __import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'out'
RESULTS = __import__('pathlib').Path(__file__).resolve().parents[1] / 'work' / 'results'
RAW = __import__('pathlib').Path(__file__).resolve().parents[1] / 'data' / 'raw'
# TP53 classes are derived from public DepMap mutation data by
# 09_controls/tp53_wt_mutant.py.
TP53_CLASSES = RESULTS / 'depmap_tp53_class.csv'
RECLASS = ['ACH-000243', 'ACH-000381']
PRISM_TOP = 10.2704
CTRP_TOP = 66.0

def sha(p):
    import hashlib
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def cohort():
    """This-run 71-line cohort, with this-run TP53 classification."""
    d = pd.read_pickle(OUT/'cohort_enriched.pkl')
    original = pd.read_csv(ROOT / 'cohort_table.csv')
    order = original['ModelID']
    assert set(order) == set(d.index) and len(order) == 71
    d = d.reindex(order)
    tp = pd.read_csv(TP53_CLASSES).set_index('ModelID')['TP53_class'].to_dict()
    groups = tp
    for mid in RECLASS:
        groups[mid] = 'splice'
    d['TP53_mutant'] = pd.Series({i: np.nan if i not in groups else 0 if groups[i] == 'wt' else 1
                                  for i in d.index})
    return d

def screens():
    """Per-line response matrices exactly as the stored control rows were built."""
    d_model = pd.read_pickle(OUT/'model.pkl')
    gd = pd.read_pickle(OUT/'gdsc.pkl')
    chosen = pd.read_pickle(OUT/'prism_selected.pkl')
    ct = pd.read_pickle(OUT/'ctrp_depmap.pkl')
    cpd = pd.read_pickle(OUT/'compounds.pkl')
    original = pd.read_pickle(OUT/'ctrp_original.pkl')
    out = {}
    for ep in ['LN_IC50', 'AUC']:
        a = gd.pivot_table(index='ModelID', columns='DRUG_NAME', values=ep, aggfunc='mean')
        a['MDM2_PRIMARY'] = gd[gd.DRUG_ID.eq(1047)].groupby('ModelID')[ep].mean()
        out['GDSC2 '+ep] = a
    pr = chosen.pivot_table(index='depmap_id', columns='name', values='auc')
    out['PRISM'] = pr
    out['PRISM']['MDM2_PRIMARY'] = pr.get('idasanutlin', pd.Series(dtype=float))
    cmap = {c: c.split(' (CTRP:')[0] for c in ct if '(CTRP:' in c}
    ct2 = ct[list(cmap)].rename(columns=cmap)
    nut = [c for c in ct if '(CTRP:411722)' in c]
    assert len(nut) == 1
    ct2['MDM2_PRIMARY'] = ct[nut[0]]
    out['CTRP DepMap'] = ct2
    cpnames = cpd.set_index('master_cpd_id').cpd_name
    out['CTRP original'] = original.rename(columns=cpnames.to_dict())
    out['CTRP original']['MDM2_PRIMARY'] = original.get(411722, pd.Series(dtype=float))
    assert d_model is not None
    return out

def prism_oxali_curves():
    """Fitted oxaliplatin curve parameters for cohort lines (selected records)."""
    chosen = pd.read_pickle(OUT/'prism_selected.pkl')
    ox = chosen[chosen.name.astype(str).str.fullmatch('oxaliplatin', case=False)].copy()
    return ox

def ctrp_oxali_curves():
    """Original-release oxaliplatin per-experiment fits mapped to cohort ModelIDs."""
    expmap = pd.read_csv(OUT/'A_experiment_mapping.csv')
    parts = []
    with zipfile.ZipFile(__import__('pathlib').Path(__file__).resolve().parents[1] / 'data' / 'raw' / 'CTRPv2.0_2015_ctd2_ExpandedDataset.zip') as z:
        name = next(a for a in z.namelist() if a.endswith('v20.data.curves_post_qc.txt'))
        with z.open(name) as f:
            for chunk in pd.read_csv(f, sep='\t', chunksize=200000):
                parts.append(chunk[chunk.master_cpd_id.eq(375582)])
    curves = pd.concat(parts)
    curves = curves.merge(expmap[['experiment_id', 'ModelID']].drop_duplicates('experiment_id'),
                          on='experiment_id', validate='many_to_one')
    return curves

def assay_doses():
    """Observed PRISM secondary-screen oxaliplatin dose series (public metadata).

    Derived from the PRISM Repurposing 19Q4 release treatment-info file
    (figshare 9393293 v4, file 20237763), not from the published workbook.
    """
    t = pd.read_csv(RAW / 'secondary-screen-replicate-collapsed-treatment-info.csv',
                    low_memory=False)
    ox = t[t.broad_id == 'BRD-K78960041-001-05-7']
    assert ox.name.eq('oxaliplatin').all() and ox.screen_id.eq('HTS002').all()
    doses = np.array(sorted(set(ox.dose.astype(float))))
    assert len(doses) == 8 and doses[0] < doses[-1]
    assert abs(doses[-1] - PRISM_TOP) < 1e-6
    return doses

