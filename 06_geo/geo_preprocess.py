"""GEO cohort preprocessing from raw series matrices.

Definitions (fixed):
- GSE28702, GSE69657 (GPL570): ADF (A-AFFY-44) / HGNC mapping, first assignment
  per probe, highest-mean collapse on the LINEAR scale. The collapsed matrix
  stays linear; log2(x + 1) is applied only for the RELA ULM input.
- GSE83129 (GPL6244): ADF (A-AFFY-141) / HGNC mapping, first assignment, MEAN
  collapse, supplied scale (no transformation).
- Response labels from the series-matrix characteristics; GSE83129 scores are
  averaged per patient downstream.

Outputs: work/geo/{cohort}_expression.csv, _metadata.csv, _selected_probes.csv
"""
from pathlib import Path
import csv, gzip, io, json, re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
PUB = ROOT / 'data' / 'sources'
OUT = ROOT / 'work' / 'geo'
OUT.mkdir(parents=True, exist_ok=True)


def matrix(g):
    metadata = {}; rows = []
    with gzip.open(RAW / f'GSE{g}_series_matrix.txt.gz', 'rt') as h:
        for line in h:
            if line.startswith('!series_matrix_table_begin'):
                break
            if line.startswith('!Sample_'):
                v = next(csv.reader([line], delimiter='\t'))
                metadata.setdefault(v[0], []).append(v[1:])
        for line in h:
            if line.startswith('!series_matrix_table_end'):
                break
            rows.append(line)
    x = pd.read_csv(io.StringIO(''.join(rows)), sep='\t', index_col=0)
    x.index = x.index.astype(str)
    m = pd.DataFrame(index=x.columns)
    for k, vs in metadata.items():
        if k == '!Sample_characteristics_ch1':
            for vals in vs:
                field = vals[0].split(':', 1)[0]
                m[field] = [v.split(':', 1)[1].strip() if ':' in v else v for v in vals]
        else:
            m[k.replace('!Sample_', '')] = vs[0]
    return x, m


def adf(filename):
    with open(PUB / filename) as h:
        n = next(i for i, l in enumerate(h) if l.startswith('Composite Element Name\t'))
    return pd.read_csv(PUB / filename, skiprows=n, sep='\t', dtype=str).fillna('')


def main():
    hgnc = pd.read_csv(PUB / 'hgnc_complete_set.txt', sep='\t', dtype=str).fillna('')
    ensembl = hgnc.loc[hgnc.ensembl_gene_id.ne('')].set_index('ensembl_gene_id').symbol.to_dict()
    # GPL570 (A-AFFY-44): probe -> first HGNC symbol via Ensembl IDs
    a = adf('A-AFFY-44.adf.txt')
    mapping = {}
    for _, r in a.iterrows():
        ids = re.findall(r'ENSG\d+', r['Composite Element Database Entry[ensembl]'])
        symbols = [ensembl[i] for i in ids if i in ensembl]
        if symbols:
            mapping[r['Composite Element Name']] = symbols[0]
    # GPL6244 (A-AFFY-141): first assignment from the gene_assignment comment
    b = adf('A-AFFY-141.adf.txt')
    m2 = {}
    for _, r in b.iterrows():
        fields = r['Comment[gene_assignment]'].split(' /// ')[0].split(' // ')
        if len(fields) > 1 and fields[1] not in ['', '---']:
            m2[r.iloc[0]] = fields[1]
    receipt = []
    for g in ['28702', '69657', '83129']:
        x, m = matrix(g)
        if g == '83129':
            ok = m['1st line treatment'].str.lower().eq('oxa') & \
                 m['1st line best response'].str.lower().isin(
                     ['responder', 'nonresponder', 'non-responder'])
            m = m.loc[ok]; x = x.loc[:, ok]
            m['R'] = m['1st line best response'].str.lower().eq('responder').astype(int)
            m['patient'] = m['patient no']
        else:
            field = 'mfolfox6' if g == '28702' else 'chemoresponse'
            m['R'] = m[field].str.lower().eq('responder').astype(int)
            m['patient'] = m.index
        mp = m2 if g == '83129' else mapping
        sel = pd.DataFrame({'probe': x.index,
                            'gene': [mp.get(p) for p in x.index],
                            'mean': x.mean(axis=1).values})
        sel = sel.dropna()
        if g == '83129':
            # mean collapse: average all probes assigned to a gene (supplied scale)
            gg = sel.set_index('probe')['gene']
            gene = x.loc[sel.probe].groupby(gg).mean().sort_index()
        else:
            # highest-mean collapse on the linear scale
            sel = sel.sort_values('mean', ascending=False, kind='stable').drop_duplicates('gene')
            gene = x.loc[sel.probe].copy()
            gene.index = sel.gene.values
            gene = gene.sort_index()
        gene.to_csv(OUT / f'{g}_expression.csv')
        m.to_csv(OUT / f'{g}_metadata.csv')
        sel.to_csv(OUT / f'{g}_selected_probes.csv', index=False)
        receipt.append(dict(cohort=g, raw_probes=len(x), genes=len(gene), samples=len(m),
                            R=int(m.R.sum()), NR=int((1 - m.R).sum()),
                            patients=m.patient.nunique()))
    (OUT / 'preprocessing.json').write_text(json.dumps(receipt, indent=2))
    print(receipt)


if __name__ == '__main__':
    main()
