"""CCLE TMT protein groups averaged per gene; duplicate cell columns last.

Full public GDSC2 oxaliplatin response pool is used for protein comparisons,
including expression-unprofiled lines, not merely the 71-line RNA subset.
"""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from ah_common import corr,bh_fixed,norm
from sheet_output import Sheet

def main():
    raw=ROOT/'data/raw';w=ROOT/'work'
    model=pd.read_csv(raw/'Model.csv').set_index('ModelID')
    sub=model.loc[model.OncotreeLineage.isin(['Bowel','Pancreas'])]
    names={}
    for mid,r in sub.iterrows():
        for field in ['CellLineName','StrippedCellLineName']:
            names.setdefault(norm(r[field]),set()).add(mid)
    prot=pd.read_csv(raw/'protein_quant_current_normalized.csv.gz',low_memory=False)
    cols=[c for c in prot if '_TenPx' in c]
    q=prot.groupby('Gene_Symbol')[cols].mean()
    proteins={}
    for c in cols:
        hits=names.get(norm(c.split('_')[0]),set())
        if len(hits)==1: proteins[next(iter(hits))]=q[c]
    pp=pd.DataFrame(proteins).T
    gd=pd.read_excel(raw/'GDSC2_fitted_dose_response_27Oct23.xlsx')
    smap=model.reset_index().dropna(subset=['SangerModelID']).drop_duplicates('SangerModelID').set_index('SangerModelID').ModelID
    cmap=model.reset_index().dropna(subset=['COSMICID']).drop_duplicates('COSMICID').set_index('COSMICID').ModelID
    gd['ModelID']=gd.SANGER_MODEL_ID.map(smap).fillna(gd.COSMIC_ID.map(cmap))
    response=gd.loc[gd.DRUG_ID.isin([1089,1806])].groupby('ModelID').LN_IC50.mean()
    cohort=pd.read_csv(w/'cohort_table.csv',index_col=0)
    hdr=pd.read_csv(raw/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',nrows=0).columns
    genes=['RELA','NFKB1','RELB','NFKB2','NFKBIA','BIRC2','XIAP','BCL2L1','CFLAR','TNFAIP3']
    ecols=[c for c in hdr if c.split(' (')[0] in genes]
    e=pd.read_csv(raw/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=[hdr[0]]+ecols,index_col=0)
    e.index=e.index.str.split(' ').str[0];e.columns=e.columns.str.split(' (',regex=False).str[0]
    e=e.reindex(sub.index).dropna(how='all')
    s=Sheet('TableS2');results=[]
    for rn,g in enumerate(genes,3):
        z=pd.DataFrame({'protein':pp[g],'LN_IC50':response.reindex(pp.index),
                        'pancreas':sub.OncotreeLineage.eq('Pancreas').astype(int).reindex(pp.index)})
        r=corr(z,'protein','LN_IC50');a=corr(z,'protein','LN_IC50',('pancreas',))
        m=pd.DataFrame({'protein':pp[g].reindex(e.index),'mrna':e[g]})
        c=corr(m,'protein','mrna')
        s.row(rn,[g,r['n'],r['rho'],r['p'],c['n'],c['rho'],c['p']])
        if r['status']=='estimable':
            s.add(rn,9,a['rho']);s.add(rn,10,a['p']);results.append((rn,r,a))
    for (rn,r,a),qv,qa in zip(results,bh_fixed([r['p'] for _,r,_ in results]),bh_fixed([a['p'] for _,_,a in results])):
        s.add(rn,8,qv);s.add(rn,11,qa)
    subset=cohort.index.intersection(pp.RELA.dropna().index)
    remain=cohort.index.difference(subset)
    f=cohort.copy()
    for g in genes:f[g+'_mRNA']=e[g].reindex(f.index);f[g+'_protein']=pp[g].reindex(f.index)
    spec=[
        (17,'RELA mRNA','RELA_mRNA',False),(18,'NFKB1 mRNA','NFKB1_mRNA',False),
        (19,'RELA ulm activity','RELA',False),(20,'NFKB1 ulm activity','NFKB1',False),
        (21,'TNFA/NF-kB ssGSEA (GSVA, primary)','sig',False),
        (22,'RELA protein','RELA_protein',True),(23,'NFKB1 protein','NFKB1_protein',True)]
    for i,g in enumerate(['BIRC2','XIAP','BCL2L1','TNFAIP3']):
        spec.extend([(24+i*2,g+' mRNA',g+'_mRNA',False),
                     (25+i*2,g+' protein (39-line subset)',g+'_protein',True)])
    zscores={}
    for rn,label,x,isprotein in spec:
        z=f.reindex(subset)
        # Protein-only rows 22-23 include the expression-unprofiled response line.
        if rn in [22,23]:
            g=x.split('_')[0]
            z=pd.DataFrame({x:pp[g],'LN_IC50':response.reindex(pp.index)})
        r=corr(z,x,'LN_IC50')
        if isprotein:s.row(rn,[label,r['n'],r['rho'],r['p'],'not tested','n/a','n/a'])
        else:
            a=corr(f.reindex(remain),x,'LN_IC50')
            s.row(rn,[label,r['n'],r['rho'],r['p'],a['n'],a['rho'],a['p']])
            zz=(np.arctanh(r['rho'])-np.arctanh(a['rho']))/np.sqrt(1/(r['n']-3)+1/(a['n']-3))
            zscores[label]=(float(zz),float(2*stats.norm.sf(abs(zz))))
    pd.DataFrame([dict(readout=label,z=z,p=p) for label,(z,p) in zscores.items()]).to_csv(
        w/'table_s2_fisher_z.csv',index=False)
    for rn,label in [(35,'RELA mRNA'),(36,'NFKB1 mRNA'),(37,'RELA ulm activity'),(38,'NFKB1 ulm activity'),
                     (39,'TNFA/NF-kB ssGSEA (GSVA, primary)')]:
        z,p=zscores[label];s.add(rn,1,f'  Fisher z, {label}: z = {z:.2f}, p = {p:.3f}')
    s.save()
    pp.to_csv(w/'ccle_protein_pancbowel.csv')
    print('Protein response pool:',pp.RELA.reindex(response.index.intersection(sub.index)).notna().sum(),
          'expression cohort protein subset:',len(subset),'remaining:',len(remain))
if __name__=='__main__':main()
