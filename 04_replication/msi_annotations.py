"""Line_annotations and Histology_MSI sheets: MSI calls and source concordance,
POLE inspection, official TP53 evidence (SM S4/P28)."""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
SRC = ROOT / 'data' / 'sources'
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'
import sys
sys.path.insert(0, str(ROOT / 'lib'))

import re
import numpy as np
import pandas as pd
from ah_common import norm
from cellosaurus import msi_call


def cellosaurus_msi(cvcl_id):
    f = SRC / f'{cvcl_id}.txt'
    if not f.exists():
        return 'unknown', ''
    return msi_call(f.read_text())


def main():
    from sheet_output import Sheet
    from ah_common import corr, bh_fixed
    meta = pd.read_csv(RAW / 'Model.csv').set_index('ModelID')
    cohort = pd.read_csv(OUT / 'cohort_table.csv', index_col=0)
    bowel = meta[meta.OncotreeLineage.eq('Bowel')]
    cohort_bowel = meta[meta.index.isin(cohort.index) & meta.OncotreeLineage.eq('Bowel')].sort_index()
    muts = pd.read_csv(RAW / 'OmicsSomaticMutations.csv', usecols=['ModelID'],
                       low_memory=False)
    counts = muts.ModelID.value_counts()
    t7 = pd.read_excel(SRC / 'Ghandi_Table7.xlsx', sheet_name='MSI calls')
    t7 = t7.set_index('depMapID')
    gdsc_msi = t7['GDSC.msi.call']

    rows = []
    for mid in cohort_bowel.index:
        name = meta.loc[mid, 'CellLineName']
        rrid = re.search(r'CVCL_[A-Za-z0-9]+', str(meta.loc[mid, 'RRID']))
        cvcl = rrid.group(0) if rrid else ''
        cnt = int(counts.get(mid, 0))
        proxy = 'MSI-H' if cnt > 2000 else 'MSS'
        ghandi_raw = t7['CCLE.MSI.call'].get(mid, 'unknown')
        ghandi = {'inferred-MSI': 'MSI-H', 'inferred-MSS': 'MSS'}.get(
            str(ghandi_raw), 'unknown')
        gd_raw = gdsc_msi.get(mid, np.nan)
        cel, celraw = cellosaurus_msi(cvcl) if isinstance(cvcl, str) and cvcl else ('unknown','')
        rows.append(dict(ModelID=mid, analysis='G1 MSI annotation', cell_line=name,
                         Cellosaurus_ID=cvcl, mutation_count=cnt, proxy=proxy,
                         Ghandi_raw=ghandi_raw, Ghandi=ghandi,
                         GDSC_raw=gd_raw, Cellosaurus=cel, Cellosaurus_raw=celraw))
    ann = pd.DataFrame(rows)
    ann.to_csv(OUT/'msi_calls.csv',index=False)
    # Histology sheet is the 71-line drug cohort, not all DepMap bowel models.
    rows_all = []
    for mid in cohort.index:
        cnt = int(counts.get(mid, 0))
        ghandi_raw = t7['CCLE.MSI.call'].get(mid, 'unknown')
        ghandi = {'inferred-MSI': 'MSI-H', 'inferred-MSS': 'MSS'}.get(str(ghandi_raw), 'unknown')
        rows_all.append(dict(ModelID=mid, cell_line=meta.loc[mid, 'CellLineName'],
                             mutation_count=cnt, proxy='MSI-H' if cnt > 2000 else 'MSS',
                             Ghandi_raw=ghandi_raw, Ghandi=ghandi))
    ann_all = pd.DataFrame(rows_all)

    # concordance summary vs the mutation-burden proxy
    def concord(src):
        sub = ann[ann[src].isin(['MSI-H', 'MSS']) & ann.proxy.isin(['MSI-H', 'MSS'])]
        n = len(sub)
        agree = (sub[src] == sub.proxy).mean()
        po = agree; pe = ((sub.proxy == 'MSI-H').mean() * (sub[src] == 'MSI-H').mean()
                          + (sub.proxy == 'MSS').mean() * (sub[src] == 'MSS').mean())
        kappa = (po - pe) / (1 - pe) if pe < 1 else np.nan
        disc = sub.loc[sub[src] != sub.proxy, 'ModelID'].tolist()
        unk = ann.loc[~ann[src].isin(['MSI-H', 'MSS']), 'ModelID'].tolist()
        return dict(analysis='G1 MSI concordance', source=src, n=n,
                    n_unknown=len(unk), agreement=agree, kappa=kappa,
                    n_discordant=len(disc), discordant_ids=';'.join(disc),
                    unknown_ids=';'.join(unk), used_lines=';'.join(sub.ModelID))

    # POLE variants in high-burden MSS lines
    high_mss = ann.loc[(ann.mutation_count > 2000) &
                      (ann.Ghandi.eq('MSS') | ann.Cellosaurus.eq('MSS')), 'ModelID']
    pole_rows = []
    if len(high_mss):
        it = pd.read_csv(RAW / 'OmicsSomaticMutations.csv', chunksize=200000,
                         low_memory=False)
        for ch in it:
            sel = ch[ch.ModelID.isin(high_mss) & ch.HugoSymbol.eq('POLE')]
            pole_rows.append(sel)
        pole = pd.concat(pole_rows) if pole_rows else pd.DataFrame()
    else:
        pole = pd.DataFrame()
    pole_rows_out = []
    pole_columns = ['Chrom','Pos','Ref','Alt','DNAChange','ProteinChange','HugoSymbol',
                    'MolecularConsequence','VepManeSelect','Sift','Polyphen','VepClinSig','LikelyLoF']
    for r in pole.to_dict('records'):
        a = ann.set_index('ModelID').loc[r['ModelID']]
        pole_rows_out.append(['G2 POLE inspection'] + [r.get(c,np.nan) for c in pole_columns] +
                             [r['ModelID'],a.cell_line,a.mutation_count,a.Ghandi,
                              a.Cellosaurus,'variant presence alone does not establish proofreading deficiency'])

    # official TP53 evidence for DAN-G and T84
    t53 = pd.read_csv(SRC / 'TP53_CellLineDownload_r21.csv', low_memory=False)
    t53_rows = []
    for nm in ['T84', 'dang']:
        sub = t53[t53.Sample_Name.astype(str).str.lower().eq(nm.lower())]
        for r in sub.head(8).itertuples(index=False):
            t53_rows.append(dict(analysis='G4 official TP53 evidence',
                                 Sample_ID=r.Sample_ID, Sample_Name=r.Sample_Name,
                                 TP53status=r.TP53status, MUT_ID=r.MUT_ID,
                                 c_description=r.c_description, Description=r.Description,
                                 Type=r.Type, Effect=r.Effect, PubMed=r.PubMed))

    # ---- sheets ----
    s = Sheet('Line_annotations')
    s.row(0, ['MSI calls and source concordance (primary: Ghandi 2019 CCLE MSI, Supplementary Table 7)'])
    s.row(1, ['ModelID', 'analysis', 'cell_line', 'Cellosaurus_ID', 'mutation_count',
              'proxy', 'Ghandi_raw', 'Ghandi', 'GDSC_raw', 'Cellosaurus', 'Cellosaurus_raw'])
    rn = 2
    for r in ann.itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    rn += 2
    s.row(rn, ['MSI concordance summary']); rn += 1
    s.row(rn, ['analysis', 'source', 'n', 'n_unknown', 'agreement', 'kappa',
               'n_discordant', 'discordant_ids', 'unknown_ids', 'used_lines']); rn += 1
    for src in ['Ghandi', 'Cellosaurus']:
        s.row(rn, list(concord(src).values())); rn += 1
    rn += 2
    s.row(rn, ['High-burden MSS lines: POLE variant review']); rn += 1
    s.row(rn, ['analysis'] + pole_columns + ['ModelID','cell_line','mutation_count',
                                           'Ghandi','Cellosaurus','interpretation']); rn += 1
    for r in pole_rows_out:
        s.row(rn, r); rn += 1
    rn += 2
    s.row(rn, ['DAN-G and T84: NCI TP53 Database (R21) records']); rn += 1
    s.row(rn, ['analysis', 'Sample_ID', 'Sample_Name', 'TP53status', 'MUT_ID',
               'c_description', 'Description', 'Type', 'Effect', 'PubMed']); rn += 1
    for r in sorted(t53_rows, key=lambda v: v['Sample_ID']):
        s.row(rn, list(r.values())); rn += 1
    rn += 2
    s.row(rn, ['TP53 primary assignment evidence (NCI TP53 Database R21 and Cellosaurus, recorded separately)']); rn += 1
    s.row(rn, ['line', 'primary', 'Cellosaurus', 'NCI_TP53_Database_R21', 'note']); rn += 1
    s.row(rn, ['DAN-G', 'mutant', 'Homozygous c.972_993+16del38',
               'Sample 30030; MUT 6811; deletion/frameshift',
               'Mutant status concordant; exact transcript differences recorded']); rn += 1
    s.row(rn, ['T84', 'mutant', 'Homozygous c.560-1G>T splice acceptor',
               'Sample 21756/MUT 5152 splice; sample 23495/MUT 577 missense',
               'Mutant status concordant; variant descriptions differ between sources']); rn += 1
    s.save()

    s = Sheet('Histology_MSI')
    s.row(0, ['ModelID', 'CellLineName', 'OncotreeLineage', 'OncotreePrimaryDisease',
              'OncotreeSubtype', 'OncotreeCode', 'somatic_mutation_count_24Q4',
              'MSI_proxy', 'CCLE_MSI_raw', 'CCLE_MSI_primary', 'Cellosaurus_MSI_sensitivity'])
    rn = 1
    order = meta.loc[cohort.index].sort_values(['OncotreeLineage','OncotreeSubtype','CellLineName']).index
    for r in ann_all.set_index('ModelID').loc[order].reset_index().itertuples(index=False):
        m = meta.loc[r.ModelID]
        a = ann.set_index('ModelID').reindex([r.ModelID]).iloc[0]
        ib = m.OncotreeLineage == 'Bowel'
        s.row(rn, [r.ModelID, r.cell_line, m.OncotreeLineage, m.OncotreePrimaryDisease,
                   m.OncotreeSubtype, m.OncotreeCode, r.mutation_count, r.proxy if ib else 'NA',
                   r.Ghandi_raw if ib else None, r.Ghandi if ib else None,
                   a.Cellosaurus if ib else None]); rn += 1
    b = cohort.loc[cohort.index.intersection(ann.ModelID)].sort_index().copy()
    calls = ann.set_index('ModelID')
    statrows = []
    rn = 74
    s.row(rn,['Bowel MSI-adjusted correlations; published CCLE calls primary']);rn += 1
    s.row(rn,['source','endpoint','readout','n','k','df','rho','p','ci_low','ci_high',
              'used_lines','status','p_BH','role']);rn += 1
    for source in ['Ghandi','Cellosaurus','proxy']:
        b['published_MSI'] = calls[source].map({'MSS':0.,'MSI-H':1.}).reindex(b.index)
        for endpoint in ['LN_IC50','AUC']:
            rr = [corr(b,x,endpoint,['published_MSI']) for x in ['sig','RELA','antia']]
            for rd,r,qval in zip(['TNFA','RELA ULM','ANTIAPOP'],rr,bh_fixed([r['p'] for r in rr])):
                label = 'burden proxy' if source=='proxy' else source
                role = 'primary' if source=='Ghandi' else 'sensitivity'
                s.row(rn,[label,endpoint,rd]+[r[c] for c in
                       ['n','k','df','rho','p','ci_low','ci_high','used_lines','status']]+[qval,role]);rn += 1
                statrows.append(dict(source=label,endpoint=endpoint,readout=rd,**r,p_BH=qval,role=role))
    rn += 2
    s.row(rn,['MSI definitions and missing calls']);rn += 1
    s.row(rn,['source','definition','n','role']);rn += 1
    for source,definition,role in [
            ('Ghandi','inferred-MSI = MSI-H; inferred-MSS = MSS; unknown not imputed','primary'),
            ('Cellosaurus','Only explicit MSI-high or MSS; unknown not imputed','sensitivity'),
            ('proxy','More than 2000 mutations = proxy positive','sensitivity')]:
        n = int(ann[source].isin(['MSS','MSI-H']).sum())
        label = 'Ghandi 2019 CCLE MSI (Supplementary Table 7)' if source == 'Ghandi' else source
        s.row(rn,[label,definition,n,role]);rn += 1
    s.row(rn,['MSI_proxy = NA: not applicable (the proxy is defined for bowel lines only).']);rn += 1
    s.save()
    pd.DataFrame(statrows).to_csv(OUT/'msi_adjusted_statistics.csv',index=False)
    print('Line_annotations + Histology_MSI written;', len(ann), 'bowel lines')


if __name__ == '__main__':
    main()
