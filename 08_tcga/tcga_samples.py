#!/usr/bin/env python3
"""TCGA step 1: cohort sample sets under pre-specified definitions.

- Expression samples: EB++ columns, primary tumors (sample type 01), one per patient
  (lexicographically lowest barcode suffix = lowest vial/portion).
- COADREAD: GDC project TCGA-COAD + TCGA-READ participants.
- PAAD: TCGA-CDR histological_type; include ductal-type adenocarcinoma
  (Ductal Type + Colloid (mucinous non-cystic) = ductal-lineage variant);
  exclude Other Subtype, Undifferentiated, [Discrepancy]. No purity exclusion.
"""
import json, time
import pandas as pd
import requests
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W = ROOT / 'work'
W.mkdir(parents=True, exist_ok=True)
W.mkdir(parents=True, exist_ok=True)
EBPP = str(ROOT / 'data' / 'raw' / 'EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv')
CDR = str(ROOT / 'data' / 'raw' / 'TCGA-CDR-SupplementalTableS1.xlsx')

# ---- GDC project assignment (COAD / READ) ----------------------------------
def gdc_projects():
    filters = {"op": "in", "content": {"field": "project.project_id",
                                       "value": ["TCGA-COAD", "TCGA-READ"]}}
    params = dict(filters=json.dumps(filters), fields='submitter_id,project.project_id',
                  format='JSON', size=2000)
    out = {}
    for _ in range(3):
        try:
            r = requests.get('https://api.gdc.cancer.gov/cases', params=params, timeout=120)
            r.raise_for_status()
            for h in r.json()['data']['hits']:
                out[h['submitter_id']] = h['project']['project_id']
            return out
        except Exception as e:
            print('GDC retry:', e); time.sleep(10)
    raise RuntimeError('GDC cases query failed')

proj = gdc_projects()
print('GDC cases:', len(proj), pd.Series(proj).value_counts().to_dict())

# ---- TCGA-CDR PAAD histology ------------------------------------------------
cdr = pd.read_excel(CDR, sheet_name='TCGA-CDR')
paad_cdr = cdr[cdr['type'].eq('PAAD')]
hist = paad_cdr.set_index('bcr_patient_barcode')['histological_type']
print('TCGA-CDR PAAD patients:', len(hist))
print(hist.value_counts(dropna=False).to_string())

DUCTAL_INCLUDE = {'Pancreas-Adenocarcinoma Ductal Type',
                  'Pancreas-Colloid (mucinous non-cystic) Carcinoma'}
hist_cat = hist.to_dict()
paad_include = {p for p, h in hist_cat.items() if h in DUCTAL_INCLUDE}
paad_exclude = {p: ('no histology record' if not isinstance(hist_cat.get(p), str)
                    else hist_cat.get(p)) for p in hist.index if p not in paad_include}

# ---- EB++ sample columns -----------------------------------------------------
hdr = pd.read_csv(EBPP, sep='\t', nrows=1)
samples = list(hdr.columns)[1:]
def parts(s):
    return s[:12], s[13:15], s.replace('-', '')  # patient (dashed), sample type, full no-dash
prim = [s for s in samples if parts(s)[1] == '01']
nonprim = len(samples) - len(prim)
# one per patient: lexicographically lowest full barcode
byp = {}
for s in prim:
    p = parts(s)[0]
    if p not in byp or s < byp[p]:
        byp[p] = s
print(f'EB++ columns: {len(samples)}; primary(01): {len(prim)}; non-primary: {nonprim}; '
      f'patients with >=1 primary: {len(byp)}')

# ---- cohort assignment -------------------------------------------------------
flow = []
coadread, paad_primary, paad_all = [], [], []
for p, s in sorted(byp.items()):
    pr = proj.get(p)
    if pr == 'TCGA-COAD' or pr == 'TCGA-READ':
        coadread.append(s)
    elif p in hist.index:
        paad_all.append(s)
        if p in paad_include:
            paad_primary.append(s)
    else:
        flow.append(dict(patient=p, reason='not COAD/READ/PAAD in GDC projects or TCGA-CDR'))

# split COADREAD for sensitivity (c)
coad = [s for s in coadread if proj.get(s[:12]) == 'TCGA-COAD']
read = [s for s in coadread if proj.get(s[:12]) == 'TCGA-READ']
# The GDC project lists are queried live; stop if they no longer give the
# published selection (611 COADREAD patients: 451 COAD, 160 READ).
if (len(coadread), len(coad), len(read)) != (611, 451, 160):
    raise SystemExit(f'GDC project assignment changed: COADREAD {len(coadread)}, '
                     f'COAD {len(coad)}, READ {len(read)} (expected 611, 451, 160)')

# histology category counts among PAAD patients with an EB++ primary sample
paad_patients_with_sample = {s[:12] for s in paad_all}
cat_counts = pd.Series([hist_cat.get(p, 'no record') for p in sorted(paad_patients_with_sample)]).value_counts()
print('\nPAAD histology categories among EB++ primary-sample patients:')
print(cat_counts.to_string())

pd.Series({'ebpp_columns_total': len(samples), 'ebpp_primary_01': len(prim),
           'ebpp_non_primary': nonprim, 'ebpp_patients_primary': len(byp),
           'coadread_selected': len(coadread), 'coad_selected': len(coad),
           'read_selected': len(read), 'paad_all_primary_selected': len(paad_all),
           'paad_ductal_selected': len(paad_primary)}).to_csv(W / 'sample_flow_counts.csv')
pd.Series(coadread).to_csv(W / 'samples_ebpp_coadread.csv', index=False, header=['barcode'])
pd.Series(coad).to_csv(W / 'samples_ebpp_coad.csv', index=False, header=['barcode'])
pd.Series(read).to_csv(W / 'samples_ebpp_read.csv', index=False, header=['barcode'])
pd.Series(paad_primary).to_csv(W / 'samples_ebpp_paad_primary.csv', index=False, header=['barcode'])
pd.Series(paad_all).to_csv(W / 'samples_ebpp_paad_all.csv', index=False, header=['barcode'])
cat_counts.rename_axis('histological_type').rename('n_patients').to_csv(W / 'paad_histology_counts.csv')
pd.Series(paad_exclude).rename_axis('patient').rename('exclusion_reason').to_csv(W / 'paad_exclusions.csv')
pd.DataFrame(flow).to_csv(W / 'patients_not_assigned.csv', index=False)
print('\nSelected: COADREAD', len(coadread), '(COAD', len(coad), '/ READ', len(read), ')',
      'PAAD ductal', len(paad_primary), 'PAAD all', len(paad_all))
