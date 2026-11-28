"""Complete PCA/median GLDS diagnostics and imputation sensitivities.

All matrices are derived from the public input data. The original 2015
CTRP release has its own GLDS (it must not borrow the DepMap-release vector).
"""
from pathlib import Path
import sys
import itertools
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from ah_common import pca,corr,adjust
from sheet_output import Sheet
W=ROOT/'work'


def main():
    d=pd.read_pickle(W/'out/cohort_enriched.pkl').sort_index()
    gd=pd.read_pickle(W/'out/gdsc.pkl')
    chosen=pd.read_pickle(W/'out/prism_selected.pkl')
    ct=pd.read_pickle(W/'out/ctrp_depmap.pkl')
    original=pd.read_pickle(W/'out/ctrp_original.pkl')
    d['CTRP_ORIGINAL']=original[375582].reindex(d.index)
    d['PRISM_AUC']=chosen[chosen.name.eq('oxaliplatin')].set_index('depmap_id').auc.reindex(d.index)
    ox=next(c for c in ct if '(CTRP:' in c and c.upper().startswith('OXALIPLATIN '))
    d['CTRP_AUC']=ct[ox].reindex(d.index)
    matrices=[]
    for ep in ['LN_IC50','AUC']:
        a=gd.pivot_table(index='ModelID',columns='DRUG_ID',values=ep,aggfunc='mean').reindex(d.index)
        keep=[c for c in a if c not in [1089,1806] and a[c].notna().mean()>=.8]
        matrices.append((f'GDSC2 {ep}',a[keep],'standard',ep))
    a=chosen.pivot_table(index='depmap_id',columns='name',values='auc')
    matrices.append(('PRISM',a[[c for c in a if c.lower()!='oxaliplatin' and a[c].notna().mean()>=.8]],'rank','PRISM_AUC'))
    a=ct.reindex(d.index.intersection(ct.index))
    keep=[c for c in a if '(CTRP:' in c and 'OXALIPLATIN' not in c.upper() and a[c].notna().mean()>=.8]
    matrices.append(('CTRP DepMap',a[keep],'rank','CTRP_AUC'))
    a=original.reindex(ct.index.intersection(d.index))
    a=a.loc[a.notna().any(axis=1)]
    keep=[c for c in a if c!=375582 and a[c].notna().mean()>=.8]
    matrices.append(('CTRP original',a[keep],'rank','CTRP_ORIGINAL'))
    rows=[];gl={}
    reads={'TNFA':'sig','DO_RELA_allDepMap':'RELA','ANTIAPOP':'antia'}
    with threadpool_limits(limits=1):
        for screen,a,trans,ep in matrices:
            pc,median,diag,meanpc=pca(a,trans)
            rows.append(dict(analysis='C1-C3 C6 GLDS diagnostics',screen=screen,metric=ep,**diag,
                             equivalence_at_1e12=diag['maximum_imputation_difference']<=1e-12,
                             used_lines=';'.join(a.index),drug_ids=';'.join(map(str,a.columns)),status='complete'))
            gl[screen]={'PCA':pc,'Median':median,'PCA mean-imputed':meanpc}
            for typ,v in gl[screen].items():
                if typ=='PCA mean-imputed':
                    for rd,x in reads.items():
                        v0=corr(d.assign(glds=pc),x,ep,['glds','lineage'])
                        v1=corr(d.assign(glds=v),x,ep,['glds','lineage'])
                        rows.append(dict(analysis='C6 endpoint imputation sensitivity',screen=screen,
                                         readout=rd,metric=ep,rho_primary_imputation=v0['rho'],rho_alternative_imputation=v1['rho'],
                                         rho_difference=v1['rho']-v0['rho'],n=v0['n'],used_lines=v0['used_lines']))
                    continue
                for target in [ep]+(['AUC'] if screen=='GDSC2 LN_IC50' else []):
                    for rd,x in reads.items():
                        rows.append(dict(analysis='C5 GLDS + lineage',screen=screen,definition=typ,
                                         metric=target,readout=rd,family=f'C5:{screen}:{typ}:{target}',
                                         **corr(d.assign(glds=v),x,target,['glds','lineage'])))
        for screen,vs in gl.items():
            for a,b in [('PCA','Median'),('PCA','PCA mean-imputed')]:
                z=pd.concat([vs[a].rename('a'),vs[b].rename('b')],axis=1)
                rows.append(dict(analysis='C4 GLDS definition correlation',screen=screen,
                                 definition=a+' versus '+b,**corr(z,'a','b')))
        for a,b in itertools.combinations(gl,2):
            z=pd.concat([gl[a]['PCA'].rename('a'),gl[b]['PCA'].rename('b')],axis=1)
            rows.append(dict(analysis='C4 cross-screen GLDS correlation',screen=a,
                             comparison=b,**corr(z,'a','b')))
    out=adjust(rows)
    out.to_csv(W/'glds_sensitivity_statistics.csv',index=False)
    sh=Sheet('GLDS_sensitivity')
    sh.row(0,['PCA and median GLDS diagnostics; zero versus mean imputation'])
    sh.row(1,list(out.columns))
    for rn,r in enumerate(out.itertuples(index=False),2):sh.row(rn,list(r))
    sh.save()
    assert len(out)==76, len(out)
    print(out.analysis.value_counts().to_string())
    print(out.loc[out.analysis.eq('C1-C3 C6 GLDS diagnostics'),
                  ['screen','n_lines','n_drugs','pc1_variance','pc1_pc2_ratio']].to_string(index=False))


if __name__=='__main__':
    main()
