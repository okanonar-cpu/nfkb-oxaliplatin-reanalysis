"""AUC drug panel, test-range and capped-endpoint sensitivity from public fits."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'lib'),str(ROOT/'04_replication')]
from ah_common import corr,bh_fixed,norm
from sheet_output import Sheet
from phenotype_data import screens

def main():
    d=pd.read_csv(ROOT/'work/cohort_table.csv',index_col=0).sort_index()
    mats=screens()
    s=Sheet('AUC_sensitivity')
    labels={'sig':'TNFA/NF-kB ssGSEA','antia':'Anti-apoptotic (9-gene)','RELA':'RELA ulm (univariate LM)'}
    for rn,drug,top in [(9,1089,10),(10,1806,20)]:
        y=d['LN'+str(drug)].dropna()
        s.row(rn,[drug,top,f'{top/1000:g}-{top}',len(y),int((y>np.log(top)).sum()),(y>np.log(top)).mean()])
    extrap=int((d.LN_IC50>np.log(10)).sum())
    s.row(11,['Averaged primary LN_IC50 (all DRUG_ID 1089 + 1806 curves per line; primary analysis endpoint)',
              '10 / 20','both thresholds',len(d),extrap,extrap/len(d)])
    for ei,y in enumerate(['LN_IC50','AUC']):
        for j,x in enumerate(['sig','antia','RELA']):
            r=corr(d,x,y);a=corr(d,x,y,('pancreas',))
            s.row(15+ei*3+j,['LN_IC50 (primary endpoint)' if ei==0 else 'GDSC2 AUC (in-range)',
                            labels[x],r['n'],r['rho'],r['p'],a['rho'],a['p']])
    for li,lineage in enumerate(['Bowel','Pancreas']):
        z=d.loc[d.lineage.eq(lineage)]
        for j,x in enumerate(['sig','antia','RELA']):
            r=corr(z,x,'AUC')
            s.row(23+li*3+j,[lineage,r['n'],labels[x],r['rho'],r['p']])
    agents=['Oxaliplatin','Cisplatin','5-Fluorouracil','Irinotecan','SN-38','Gemcitabine',
            'Paclitaxel','Docetaxel','Trametinib','Palbociclib','Erlotinib']
    m=mats['GDSC2 AUC']; results=[]
    for drug in agents:
        cols=[c for c in m if norm(c)==norm(drug)]
        assert len(cols)==1,(drug,cols)
        z=d.assign(y=m[cols[0]].reindex(d.index))
        for x in ['sig','antia']:
            results.append((drug,x,corr(z,x,'y'),corr(z,x,'y',('pancreas',))))
    q=bh_fixed([r['p'] for _,_,r,_ in results]);qa=bh_fixed([a['p'] for _,_,_,a in results])
    for i,(drug,x,r,a) in enumerate(results):
        s.row(32+i,[drug,{'sig':'TNFA_NFKB','antia':'ANTIAPOP'}[x],r['n'],r['rho'],r['p'],q[i],a['rho'],a['p'],qa[i]])
        if drug=='Oxaliplatin':s.row(32+i,[a['ci_low'],a['ci_high']],10)
    # Capping the averaged endpoint is deliberately descriptive, not a GR metric.
    for ci,top in enumerate([10,20]):
        z=d.assign(capped=d.LN_IC50.clip(upper=np.log(top)))
        for j,x in enumerate(['sig','antia','RELA']):
            r=corr(z,x,'capped');a=corr(z,x,'capped',('pancreas',))
            s.row(59+ci*3+j,[f'ln({top} uM)',[1089,1806][ci],int((d.LN_IC50>=np.log(top)).sum()),
                            labels[x],r['rho'],r['p'],a['rho'],a['p']])
    s.save()
    pd.DataFrame([dict(agent=drug,readout=x,**r,p_BH=q[i],lineage_rho=a['rho'],lineage_p=a['p'],
                            lineage_p_BH=qa[i]) for i,(drug,x,r,a) in enumerate(results)]).to_csv(
        ROOT/'work/auc_panel_statistics.csv',index=False)
    # Definition-overlap and cell-line subset only; tissue partitions unfilled.
    scores=pd.read_csv(ROOT/'work/ssgsea_scores_141.csv',index_col=0)
    tnfa=set(pd.read_csv(ROOT/'data/tnfa_genes_msigdbr.csv').iloc[:,0])
    # The EMT target list is exported from the same msigdbr release in stage 01.
    emtpath=ROOT/'work/emt_genes.csv'
    g=Sheet('GeneSet_overlap')
    anti=['BIRC2','BIRC3','XIAP','BCL2L1','CFLAR','TNFAIP3','NFKBIA','CXCL8','IL6']
    shared=sorted(tnfa&set(anti))
    g.row(5,['Anti-apoptotic 9-gene set',len(shared),', '.join(shared)])
    if emtpath.exists():
        emt=set(pd.read_csv(emtpath).iloc[:,0]);shared=sorted(tnfa&emt)
        g.row(2,['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',len(shared),', '.join(shared)])
    cols=pd.read_csv(ROOT/'data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv',nrows=0).columns[1:]
    genes={c.split(' (')[0] for c in cols}
    for rn,x,label,covs in [(6,'sig','TNFA (full)',()),(7,'sig','TNFA (full)',('emt',)),
                             (8,'sig178','TNFA (overlap-removed)',()),(9,'sig178','TNFA (overlap-removed)',('emt',))]:
        r=corr(d,x,'LN_IC50',covs)
        g.row(rn,[label,'EMT-adjusted' if covs else 'marginal',r['n'],r['rho'],r['p'],r['ci_low'],r['ci_high']])
        if x=='sig':g.add(rn,15,len(tnfa&genes))
        elif emtpath.exists():g.add(rn,15,len((tnfa-emt)&genes))
    g.save()

if __name__=='__main__':main()
