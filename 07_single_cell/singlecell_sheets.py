"""Single-cell sheets: AUCell and pseudobulk summaries and raw-count expression shares.

Raw counts are streamed for library sizes and signature-expression shares.
Requires the score files written by singlecell_scores.py.
"""
from pathlib import Path
import sys, gzip
import numpy as np
import pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from sheet_output import Sheet
W=ROOT/'work/sc_out'; RAW=ROOT/'data/raw'
TYPES=['Epithelial (tumor)','Fibroblasts/mesenchymal','Endothelial','Myeloid/Mast','T/NK','B/Plasma']
ANTI=['BIRC2','BIRC3','XIAP','BCL2L1','CFLAR','TNFAIP3','NFKBIA','CXCL8','IL6']

def annotation():
    a=pd.read_csv(RAW/'GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz',sep='\t')
    a=a.loc[a.Class.eq('Tumor')].set_index('Index')
    def major(r):
        c=r.Cell_type
        if c=='Epithelial cells': return TYPES[0]
        if c=='Stromal cells':
            return 'Endothelial' if 'EC' in r.Cell_subtype else 'Fibroblasts/mesenchymal'
        return {'Myeloids':'Myeloid/Mast','Mast cells':'Myeloid/Mast','T cells':'T/NK','B cells':'B/Plasma'}[c]
    a['major']=a.apply(major,axis=1)
    return a

def gene_sets():
    tnfa=pd.read_csv(ROOT/'data/tnfa_genes_msigdbr.csv').iloc[:,0].tolist()
    net=pd.read_csv(ROOT/'data/dorothea_RELA_NFKB1_frozen.csv')
    rela=net.loc[net.source.eq('RELA')&net.weight.gt(0),'target'].unique().tolist()
    sys.path.insert(0,str(ROOT/'lib'))
    from stress_definitions import sets as stress_sets
    stress=stress_sets()
    return {'TNFA':tnfa,'ANTIAPOP':ANTI,'RELA_pos':rela,
            **{k+'_removed':sorted(set(tnfa)-v) for k,v in stress.items()}}

def main():
    a=annotation()
    auc=pd.read_csv(W/'aucell_per_cell.csv',index_col=0)
    assert set(a.index)==set(auc.index), 'This-run AUCell cell universe differs from raw annotation'
    a=a.loc[auc.index]
    ss=pd.read_csv(W/'pseudobulk_ss.csv').set_index('patient').iloc[:,0]
    sets=gene_sets(); desired=set().union(*map(set,sets.values()))
    lib=np.zeros(len(a)); sums={s:np.zeros(len(a)) for s in sets};found=set()
    path=RAW/'GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz'
    with gzip.open(path,'rt') as fh:
        names=fh.readline().rstrip().split('\t')[1:]
        positions=pd.Index(names).get_indexer(a.index)
        assert positions.min()>=0
        for line in fh:
            gene,values=line.rstrip().split('\t',1)
            v=np.fromstring(values,sep='\t',dtype=float)[positions]
            lib+=v
            if gene in desired:
                found.add(gene)
                for s,gs in sets.items():
                    if gene in gs:sums[s]+=v
    fractions=pd.crosstab(a.Patient,a.major).reindex(columns=TYPES,fill_value=0)
    nonepi=1-fractions[TYPES[0]]/fractions.sum(axis=1)
    ep=auc.loc[a.major.eq(TYPES[0]),'TNFA'].groupby(a.Patient).mean()
    source=Sheet('SourceData_SingleCell')
    source.add(0,1,'Per-patient single-cell pseudobulk scores and cell counts')
    source.add(1,1,'Tumor samples only; one row per patient. Blank cell count means no observed cells of that type.')
    source.row(3,['Patient','pseudobulk_GSVA_ssGSEA_TNFA','nonepithelial_fraction',
                  'mean_epithelial_TNFA_AUCell']+
                 ['n_cells_'+t for t in [TYPES[0],TYPES[1],TYPES[4],TYPES[5],TYPES[3],TYPES[2]]])
    patient=pd.DataFrame({'ss':ss,'nonepi':nonepi,'ep_auc':ep}).join(fractions).sort_index()
    for i,(p,r) in enumerate(patient.iterrows(),4):
        source.row(i,[p,r.ss,r.nonepi,r.ep_auc]+[int(r[t]) if r[t]>0 else None for t in [TYPES[0],TYPES[1],TYPES[4],TYPES[5],TYPES[3],TYPES[2]]])
    source.save()
    sh=Sheet('SingleCell_GSE132465')
    sh.row(0,['comparison','n_patients','spearman_rho','ci95_low','ci95_high','p',
              'signature','n_cells','mean','sd','median','cell_type_fraction',
              'n_sig_genes_in_matrix','sig_count_sum','share_of_sig_expression',
              'mean_log1pCP10K_sigexpr'])
    sh.add(4,1,'--- AUCell by cell type (pooled)')
    sh.add(23,1,'--- cell-type proportions, expression shares, mean per-cell expression (pooled)')
    comparisons=[('pseudobulk GSVA ssGSEA vs non-epithelial fraction','ss','nonepi'),
                 ('pseudobulk GSVA ssGSEA vs epithelial mean TNFA AUCell','ss','ep_auc'),
                 ('epithelial mean TNFA AUCell vs non-epithelial fraction','ep_auc','nonepi')]
    for rn,(label,x,y) in enumerate(comparisons,1):
        z=patient[[x,y]].dropna();r=stats.spearmanr(z[x],z[y])
        ci=np.tanh(np.arctanh(r.statistic)+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(len(z)-3))
        sh.row(rn,[label,len(z),r.statistic,*ci,r.pvalue])
    metrics=[]
    for i,t in enumerate(TYPES):
        ix=np.flatnonzero(a.major.eq(t))
        for j,s in enumerate(['TNFA','ANTIAPOP','RELA_pos']):
            rn=5+i*3+j;v=auc.iloc[ix][s]
            sh.add(rn,1,t);sh.row(rn,[s,len(ix),v.mean(),v.std(ddof=1),v.median()],7)
            rn=24+i*3+j
            sh.add(rn,1,t);sh.add(rn,7,s);sh.add(rn,8,len(ix))
            share=sums[s][ix].sum()/sums[s].sum()
            meanexpr=np.log1p(1e4*sums[s][ix]/lib[ix]).mean()
            sh.row(rn,[len(ix)/len(a),len(set(sets[s])&found),sums[s][ix].sum(),share,meanexpr],12)
            metrics.append(dict(cell_type=t,signature=s,n=len(ix),fraction=len(ix)/len(a),
                                n_genes=len(set(sets[s])&found),signature_counts=sums[s][ix].sum(),
                                share=share,mean_log1pCP10K=meanexpr))
    sh.save()
    # AUCell settings block, appended after the last data row of SingleCell_GSE132465.
    univ = pd.read_csv(W / 'aucell_universe.csv').set_index('parameter')['value'].astype(int)
    au_row = 24 + len(TYPES) * 3 + 1  # first free row after the per-type blocks
    sh.row(au_row, ['parameter', 'value'])
    sh.row(au_row + 1, ['genes_detected_in_tumor_cells', univ['genes_detected_in_tumor_cells']])
    sh.row(au_row + 2, ['genes_in_matrix', univ['genes_in_matrix']])
    sh.row(au_row + 3, ['n_up_top_5_percent', univ['n_up_top_5_percent']])
    sh.row(au_row + 4, ['AUCell_implementation',
                        'decoupler 2.2.0 mt.aucell (tmin=0); ties ranked in count-matrix gene order'])
    sh.save()
    patient.to_csv(W/'patient_summary.csv')
    pd.DataFrame(metrics).to_csv(W/'celltype_summary.csv',index=False)
    print('Raw-count universe:',len(a),'tumor cells;',len(patient),'patients')

if __name__=='__main__':main()
