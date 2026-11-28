#!/usr/bin/env python3
"""TCGA step 2: PAAD analysis sets from the Raphael 2017 pathology review (Table S1).

Primary PAAD = the 150 FreezeSamples (pathology-reviewed PDAC), matched by patient (first 12
barcode characters) to EB++ primary-tumor samples. P1 = 150 + the 11 samples with <1% neoplastic
cellularity (2 in ExcludedSamples: US-A77J, H8-A6C1; 9 PseudoNormals). P2 = TCGA-CDR ductal
filter (n = 151). P3 = all primary tumors (n = 178).
"""
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W = ROOT / 'work'
W.mkdir(parents=True, exist_ok=True)
MMC = str(ROOT / 'data' / 'raw' / '1-s2.0-S1535610817302994-mmc2.xlsx')

xl = pd.ExcelFile(MMC)
fs = xl.parse('FreezeSamples', skiprows=1)
ex = xl.parse('ExcludedSamples', skiprows=1)
pn = xl.parse('PseudoNormals (low purity)', skiprows=1)

freeze = fs['Tumor Sample ID'].str[:12].tolist()
p1_extra = ['TCGA-US-A77J', 'TCGA-H8-A6C1'] + pn['Patient'].tolist()  # the 11 <1% samples
excluded = ex['Patient'].tolist()

# EB++ primary patients (from v1 sample selection)
eb_samples = pd.read_csv(W / 'samples_ebpp_paad_all.csv')['barcode'].tolist()
eb_patients = {s[:12] for s in eb_samples}
byp = {}
for s in eb_samples:
    byp[s[:12]] = s  # one per patient already

paad_freeze = sorted(byp[p] for p in freeze if p in eb_patients)
paad_p1 = sorted(byp[p] for p in set(freeze) | set(p1_extra) if p in eb_patients)
print('FreezeSamples:', len(freeze), '| in EB++:', len(paad_freeze))
print('P1 pool (150+11):', len(set(freeze) | set(p1_extra)), '| in EB++:', len(paad_p1))
missing_freeze = [p for p in freeze if p not in eb_patients]
print('FreezeSamples without EB++ primary sample:', missing_freeze)

pd.Series(paad_freeze).to_csv(W / 'samples_ebpp_paad_freeze.csv', index=False, header=['barcode'])
pd.Series(paad_p1).to_csv(W / 'samples_ebpp_paad_p1.csv', index=False, header=['barcode'])

# TCGA-CDR category distribution across the three groups
cdr = pd.read_excel(ROOT / 'data' / 'raw' / 'TCGA-CDR-SupplementalTableS1.xlsx', sheet_name='TCGA-CDR')
cdr = cdr[cdr['type'].eq('PAAD')].set_index('bcr_patient_barcode')['histological_type']
rows = []
for label, pats in (('FreezeSamples (150)', freeze), ('ExcludedSamples (19)', excluded),
                    ('PseudoNormals (9)', p1_extra[2:])):
    vc = pd.Series([cdr.get(p, 'no CDR record') for p in pats]).value_counts()
    for cat, n in vc.items():
        rows.append(dict(group=label, histological_type_CDR=cat, n_patients=n))
pd.DataFrame(rows).to_csv(W / 'paad_pathology_review_cdr_cross.csv', index=False)
print(pd.DataFrame(rows).to_string(index=False))

# exclusion reasons from the Pathology Exclusion column
reason = ex['Pathology Exclusion'].fillna(ex['Notes']).fillna('unspecified')
print(ex.groupby(reason).size().sort_values(ascending=False).to_string())
ex.assign(reason=reason.values).to_csv(W / 'paad_excluded_samples_review.csv', index=False)
