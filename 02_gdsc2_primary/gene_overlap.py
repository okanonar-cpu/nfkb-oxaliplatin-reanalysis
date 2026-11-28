"""Full GeneSet_overlap sheet, rescored from expression and ESTIMATE definitions."""
from pathlib import Path
import sys,subprocess
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from sheet_output import Sheet
from ah_common import corr


def r2(y,cov):
    X=np.column_stack([np.ones(len(y)),np.asarray(cov)])
    return float(1-np.sum((y-X@np.linalg.lstsq(X,y,rcond=None)[0])**2)/np.sum((y-np.mean(y))**2))


def partition(d):
    d=d[['score','stromal','immune']].dropna()
    full=r2(d.score,d[['stromal','immune']])
    without_s=r2(d.score,d[['immune']])
    without_i=r2(d.score,d[['stromal']])
    return [len(d),full,(full-without_s)/(1-without_s),(full-without_i)/(1-without_i)]


def main():
    subprocess.run(['Rscript',str(ROOT/'02_gdsc2_primary/overlap_scores.R')],cwd=ROOT,check=True)
    definitions=pd.read_csv(ROOT/'data/hallmark_gene_definitions.csv')
    tnfa=set(definitions.loc[definitions['set'].eq('HALLMARK_TNFA_SIGNALING_VIA_NFKB'),'gene'])
    emt=set(definitions.loc[definitions['set'].eq('HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION'),'gene'])
    est=pd.read_csv(ROOT/'work/estimate_gene_sets.csv')
    anti={'BIRC2','BIRC3','XIAP','BCL2L1','CFLAR','TNFAIP3','NFKBIA','CXCL8','IL6'}
    removed=set(est.stack().dropna())
    s=Sheet('GeneSet_overlap')
    s.row(0,['set','n_shared','shared_genes','rho_or_R2','p','ci95_low','ci95_high','n',
             'R2_stromal_immune','partial_R2_stromal','partial_R2_immune','unit',
             'n_patients','main_text_reference','n_genes_scored'])
    for rn,label,genes in [(1,'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',emt),
                           (2,'ESTIMATE stromal signature',set(est.stromal_signature)),
                           (3,'ESTIMATE immune signature',set(est.immune_signature)),
                           (4,'Anti-apoptotic 9-gene set',anti)]:
        shared=sorted(tnfa&genes);s.row(rn,[label,len(shared),', '.join(shared)])
    d=pd.read_csv(ROOT/'work/cohort_table.csv',index_col=0).sort_index()
    cols=pd.read_csv(ROOT/'data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv',nrows=0).columns[1:]
    genes={c.split(' (')[0] for c in cols}
    for rn,x,label,covs in [(5,'sig','TNFA (full)',()),(6,'sig','TNFA (full)',('emt',)),
                            (7,'sig178','TNFA (overlap-removed)',()),(8,'sig178','TNFA (overlap-removed)',('emt',))]:
        r=corr(d,x,'LN_IC50',covs)
        s.row(rn,[label,'EMT-adjusted' if covs else 'marginal',r['n'],r['rho'],r['p'],r['ci_low'],r['ci_high']])
        s.add(rn,15,len((tnfa if x=='sig' else tnfa-emt)&genes))
    audit=[]
    for i,g in enumerate(['28702','69657','83129']):
        sc=pd.read_csv(ROOT/f'work/geo/{g}_overlap_scores.csv',index_col=0)
        e=pd.read_csv(ROOT/f'work/geo/{g}_estimate.csv').set_index('sample')
        e.index=e.index.str.replace('.','-',regex=False)
        counts=pd.read_csv(ROOT/f'work/geo/{g}_overlap_counts.csv').set_index('signature').n_genes_scored
        for j,name in enumerate(['full','overlap_removed']):
            z=e[['stromal','immune']].join(sc[name].rename('score'))
            n,full,ps,pi=partition(z)
            rn=9+2*i+j
            s.row(rn,[f'GSE{g}','TNFA (full)' if j==0 else 'TNFA (overlap-removed)'])
            s.row(rn,[n,full,ps,pi,'sample level'],8);s.add(rn,15,int(counts[name]))
            audit.append(dict(cohort=g,signature=name,unit='sample',n=n,R2=full,partial_R2_stromal=ps,partial_R2_immune=pi))
            if g=='83129':
                md=pd.read_csv(ROOT/f'work/geo/{g}_metadata.csv',index_col=0)
                z['patient']=md.patient
                p=z.groupby('patient').mean(numeric_only=True)
                n,full,ps,pi=partition(p)
                rn=15+j
                s.row(rn,['TNFA (full)' if j==0 else 'TNFA (overlap-removed)'])
                s.row(rn,[full,ps,pi,'patient-level (per-patient means)',n],9)
                s.add(rn,15,int(counts[name]))
                audit.append(dict(cohort=g,signature=name,unit='patient',n=n,R2=full,partial_R2_stromal=ps,partial_R2_immune=pi))
    s.row(17,['NOTE'])
    s.row(18,['DepMap: GSVA 2.0.0 ssGSEA alpha=.25; remove the EMT-shared genes.'])
    s.row(19,['GEO: remove TNFA genes shared with either ESTIMATE signature; OLS variance partitioning.'])
    s.row(20,['Partial R2 = (R2_full - R2_without_component)/(1 - R2_without_component).'])
    s.row(21,['Removed DepMap genes: '+', '.join(sorted(tnfa&emt))])
    s.row(22,['Removed GEO genes: '+', '.join(sorted(tnfa&removed))])
    s.row(23,['GSE83129 patient-level scores and ESTIMATE covariates are per-patient means. The overlap-removed set is the same TNFA-minus-ESTIMATE set as at sample level; no additional EMT exclusion.'])
    s.save()
    pd.DataFrame(audit).to_csv(ROOT/'work/gene_overlap_variance_statistics.csv',index=False)
    print(pd.DataFrame(audit).to_string(index=False))


if __name__=='__main__':
    main()
