"""Specified GLDS definition comparisons from this-run public-data matrices."""
from pathlib import Path
import hashlib,json,sys
import numpy as np,pandas as pd
from threadpoolctl import threadpool_limits
from reproduce import scores
from verify_scores import estimate
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'lib'))
from ah_common import bh_fixed
from sheet_output import Sheet
READS={'TNFA_NFKB_ssGSEA':'TNFA/NF-κB ssGSEA','RELA_ulm':'RELA ULM activity','ANTIAPOP':'Anti-apoptotic 9-gene ssGSEA'}
DEFS=[('GDSC2','PCA_lnIC50','GDSC2 LN_IC50','PCA'),('GDSC2','PCA_AUC','GDSC2 AUC','PCA'),
      ('GDSC2','Median_lnIC50','GDSC2 LN_IC50','Median'),('GDSC2','Median_AUC','GDSC2 AUC','Median'),
      ('PRISM','PCA','PRISM','PCA'),('PRISM','Median','PRISM','Median'),
      ('CTRPv2 DepMap','PCA','CTRP DepMap','PCA'),('CTRPv2 DepMap','Median','CTRP DepMap','Median')]

def frozen():
    """Load the GLDS inputs after checking them against the checksums written in this run."""
    manifest=json.loads((ROOT/'frozen_inputs.json').read_text())
    for fn,m in manifest.items():assert hashlib.sha256((ROOT/fn).read_bytes()).hexdigest()==m['sha256'],fn
    d=pd.read_pickle(ROOT/'accepted_scores.pkl')
    matrices={f:pd.read_pickle(ROOT/(f.replace(' ','_')+'_eligible.pkl'))
              for f in ['GDSC2 LN_IC50','GDSC2 AUC','PRISM','CTRP DepMap']}
    assert d[list(READS)].notna().all().all()
    return d,matrices

def run():
    d,matrices=frozen();vectors={};diagnostics=[]
    with threadpool_limits(limits=1):
        for f,a in matrices.items():
            pc,median,pv,ratio=scores(a,'standard' if f.startswith('GDSC2') else 'rank')
            vectors[f]={'PCA':pc,'Median':median}
            diagnostics.append(dict(matrix=f,n_used_lines=len(a),eligible_compounds=a.shape[1],
                                    pc1_variance_explained=pv,pc1_pc2_eigenvalue_ratio=ratio))
    A=[]
    for screen,definition,family,method in DEFS:
        for adjustment,covs in [('marginal',[]),('lineage',[d.lineage])]:
            rows=[dict(screen=screen,definition=definition,readout=label,adjustment=adjustment,
                       eligible_compounds=matrices[family].shape[1],**estimate(d[key],vectors[family][method],covs))
                  for key,label in READS.items()]
            for r,q in zip(rows,bh_fixed([r['p'] for r in rows])):r['p_BH_3_readouts']=float(q)
            A.extend(rows)
    B=[]
    for first,second in [('GDSC2','PRISM'),('GDSC2','CTRPv2 DepMap'),('PRISM','CTRPv2 DepMap')]:
        for s1,d1,f1,m1 in DEFS:
            if s1!=first:continue
            for s2,d2,f2,m2 in DEFS:
                if s2!=second:continue
                B.append(dict(screen_1=s1,definition_1=d1,screen_2=s2,definition_2=d2,
                              **estimate(vectors[f1][m1],vectors[f2][m2])))
    D=[]
    for endpoint,col in [('AUC','GDSC2_AUC_oxaliplatin'),('lnIC50','LN_IC50_averaged_primary')]:
        for screen,definition,family,method in DEFS[:2]:
            for key,label in READS.items():
                D.append(dict(endpoint=endpoint,definition=definition,readout=label,adjustment='GLDS + lineage',
                              **estimate(d[key],d[col],[vectors[family][method],d.lineage])))
    result=dict(A=A,B=B,D=D,diagnostics=diagnostics)
    (ROOT/'comparisons.json').write_text(json.dumps(result,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    s=Sheet('GLDS_definitions')
    for rn,r in enumerate(A,10):
        s.row(rn,[r[k] for k in ['screen','definition','readout','adjustment','eligible_compounds','n','k','df','rho','ci_low','ci_high','p','p_BH_3_readouts']])
    for rn,r in enumerate(B,62):
        s.row(rn,[r[k] for k in ['screen_1','definition_1','screen_2','definition_2','n','k','df','rho','ci_low','ci_high','p']])
    stability=ROOT/'stability.json'
    if stability.exists():
        st=json.loads(stability.read_text())
        fields=['screen','definition','n_used_lines','eligible_compounds','seed','bootstrap_requested','bootstrap_valid',
                'bootstrap_rho_median','bootstrap_rho_p025','bootstrap_rho_p975','bootstrap_pca_sign_alignments',
                'distinct_bootstrap_lines_median','distinct_bootstrap_lines_p025','distinct_bootstrap_lines_p975',
                'bootstrap_resamples_with_zero_columns','bootstrap_zero_columns_max','split_requested','split_valid',
                'half_1_compounds','half_2_compounds','split_rho_median','split_rho_p025','split_rho_p975','spearman_brown_of_median',
                'split_fits_with_zero_columns']
        for rn,r in enumerate(st['summaries'],90):s.row(rn,[r[k] for k in fields])
    for rn,r in enumerate(diagnostics,102):
        s.row(rn,[r[k] for k in ['matrix','n_used_lines','eligible_compounds','pc1_variance_explained','pc1_pc2_eigenvalue_ratio']])
    for rn,r in enumerate(D,110):
        s.row(rn,[r[k] for k in ['endpoint','definition','readout','adjustment','n','k','df','rho','ci_low','ci_high','p']])
    for rn,(mid,r) in enumerate(d.sort_index().iterrows(),126):s.row(rn,[mid,r.Cell_line_name,r.OncotreeLineage,r.ANTIAPOP])
    s.save()
    return result

if __name__=='__main__':
    r=run();print('GLDS comparisons:',len(r['A']),len(r['B']),len(r['D']))
