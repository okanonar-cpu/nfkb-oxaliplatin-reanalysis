#!/usr/bin/env python3
"""TCGA step 3: expression matrices with per-cohort gene exclusion for missing values.

Genes with any missing value in a cohort's samples are excluded within that cohort (no
zero-filling), then log2(x + 1). Same symbol processing: part before '|', drop '?',
duplicate symbols -> highest mean.
"""
import pandas as pd
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W = ROOT / 'work'
W.mkdir(parents=True, exist_ok=True)
RAW = ROOT / 'data' / 'raw'
EBPP = str(ROOT / 'data' / 'raw' / 'EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv')

tags = ['coadread', 'coad', 'read', 'paad_freeze', 'paad_p1', 'paad_all']
sel = {t: pd.read_csv(W / f'samples_ebpp_{t}.csv')['barcode'].tolist() for t in tags}
# P2 = TCGA-CDR ductal filter = the v1 primary PAAD cohort (n = 151)
sel['paad_ductal'] = pd.read_csv(W / 'samples_ebpp_paad_primary.csv')['barcode'].tolist()
union = sorted(set(sum(sel.values(), [])))
print('union EB++ samples:', len(union))

def process(df, sample_cols, label):
    d = df.copy()
    d['Hugo_Symbol'] = d['gene_id'].astype(str).str.split('|').str[0]
    d = d[d['Hugo_Symbol'].notna() & d['Hugo_Symbol'].ne('?') & d['Hugo_Symbol'].ne('')]
    stat = d[sample_cols].mean(axis=1)
    d = d.loc[stat.sort_values(ascending=False).index]
    d = d[~d['Hugo_Symbol'].duplicated()]
    x = d[sample_cols].astype(float)
    x.index = d['Hugo_Symbol'].values
    x = x.sort_index()
    n_before = x.shape[0]
    n_nan_genes = int(x.isna().any(axis=1).sum())
    x = x.dropna(axis=0, how='any')  # exclude genes with any missing value in this cohort
    x = np.log2(x + 1.0)
    print(f'{label}: genes {n_before} -> {x.shape[0]} (excluded {n_nan_genes} with any NaN)')
    return x

hdr = pd.read_csv(EBPP, sep='\t', nrows=1)
use = ['gene_id'] + union
eb = pd.read_csv(EBPP, sep='\t', usecols=use)
for tag, cols in sel.items():
    x = process(eb, cols, f'ebpp_{tag}')
    x.to_csv(W / f'matrix_ebpp_{tag}.csv')
del eb

# datahub (sensitivity b): primary cohort definitions, same pipeline
for tag, cohort in (('coadread', 'coadread'), ('paad_freeze', 'paad')):
    sel_samples = sel[tag]
    patients = {s[:12] for s in sel_samples}
    f = RAW / f'{cohort}_tcga_pan_can_atlas_2018_rsem.txt'
    hdr = pd.read_csv(f, sep='\t', nrows=1)
    dh_cols = [c for c in hdr.columns[2:] if c[:12] in patients and c[13:15] == '01']
    byp = {}
    for c in dh_cols:
        p = c[:12]
        if p not in byp or c < byp[p]:
            byp[p] = c
    dh_sel = [byp[p] for p in sorted(byp)]
    dh = pd.read_csv(f, sep='\t', usecols=['Hugo_Symbol'] + dh_sel)
    dh = dh[dh['Hugo_Symbol'].notna() & dh['Hugo_Symbol'].ne('?') & dh['Hugo_Symbol'].ne('')]
    stat = dh[dh_sel].mean(axis=1)
    dh = dh.loc[stat.sort_values(ascending=False).index]
    dh = dh[~dh['Hugo_Symbol'].duplicated()]
    x = dh[dh_sel].astype(float)
    x.index = dh['Hugo_Symbol'].values
    x = x.sort_index()
    n_before = x.shape[0]
    n_nan_genes = int(x.isna().any(axis=1).sum())
    x = x.dropna(axis=0, how='any')
    x = np.log2(x + 1.0)
    print(f'dh_{tag}: genes {n_before} -> {x.shape[0]} (excluded {n_nan_genes} with any NaN); '
          f'patients matched {len(byp)}/{len(patients)}')
    x.to_csv(W / f'matrix_dh_{tag}.csv')
