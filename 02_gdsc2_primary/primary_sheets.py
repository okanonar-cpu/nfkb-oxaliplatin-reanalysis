"""Primary GDSC2 association and sensitivity tables.

Layout coordinates and model definitions are explicit. Published CCLE MSI calls are primary; burden is a sensitivity.
The deterministic random-set benchmark is appended by benchmark_null.py.
"""
from pathlib import Path
import sys,json
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from threadpoolctl import threadpool_limits
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from ah_common import corr,bh_fixed,norm
from sheet_output import Sheet
W=ROOT/'work';RAW=ROOT/'data/raw'

def values(r):return [r[k] for k in ['n','rho','ci_low','ci_high','p']]

def main():
    threadpool_limits(2)
    d=pd.read_csv(W/'cohort_table.csv',index_col=0,float_precision='round_trip').sort_index()
    sc=pd.read_csv(W/'ssgsea_scores_141.csv',index_col=0,float_precision='round_trip')
    acc=pd.read_pickle(ROOT/'03_specificity_glds/accepted_scores.pkl')
    model=pd.read_csv(RAW/'Model.csv').set_index('ModelID')
    d['MYC']=sc.HALLMARK_MYC_TARGETS_V1.reindex(d.index)
    d['PRISM']=acc.PRISM_AUC_oxaliplatin.reindex(d.index)
    d['CTRP']=acc.CTRPv2_AUC_oxaliplatin.reindex(d.index)
    labels={'sig':'TNFA/NF-κB ssGSEA','RELA':'RELA ulm activity','antia':'anti-apoptotic set'}
    sigs=list(labels)
    names=model.CellLineName.reindex(d.index).map(norm)
    adeno=d.loc[~names.isin([norm('KP-3'),norm('QGP-1')])]
    bowel=d.loc[d.lineage.eq('Bowel')]
    calls=pd.read_csv(W/'msi_calls.csv').set_index('ModelID')
    bowel=bowel.copy()
    bowel['published_MSI']=calls.Ghandi.map({'MSS':0.,'MSI-H':1.}).reindex(bowel.index)
    # Model specifications for the MSI-adjusted and subset analyses.
    specs={}
    blocks=[
        (4,'marginal','—',(),d),
        (7,'growth rate (58-line subset)','growth rate',('growth',),d),
        (10,'marginal (same 58-line subset)','—',(),d.dropna(subset=['growth'])),
        (13,'EMT-adjusted','EMT',('emt',),d),
        (16,'growth rate + EMT','growth rate + EMT',('growth','emt'),d),
        (19,'lineage-adjusted','lineage',('pancreas',),d),
        (22,'EMT + lineage','EMT + lineage',('emt','pancreas'),d),
        (25,'growth rate + lineage','growth rate + lineage',('growth','pancreas'),d),
        (28,'growth rate + EMT + lineage','growth rate + EMT + lineage',('growth','emt','pancreas'),d)]
    for start,analysis,covlabel,covs,z in blocks:
        for i,x in enumerate(sigs):
            specs[start+i]=(x,labels[x],analysis,covlabel,covs,z,'LN_IC50','Confounder_partials','all')
    specs[31]=('sig178',labels['sig'],'EMT-adjusted (22 overlapping genes removed)',
               'EMT (overlap-removed signature)',('emt',),d,'LN_IC50','GeneSet_overlap','all')
    for i,x in enumerate(sigs):
        for k,covs in enumerate([(),('pancreas',)]):
            specs[34+2*i+k]=(x,labels[x],f"excluding KP-3 and QGP-1 ({'lineage' if k else 'marginal'})",
                            'lineage' if k else '—',covs,adeno,'LN_IC50','Histology_MSI','adeno')
        specs[40+2*i]=(x,labels[x],'bowel-line marginal','—',(),bowel,'LN_IC50',
                      'Fig2a_3_SourceData (43 bowel adenocarcinoma lines)','bowel')
        specs[41+2*i]=(x,labels[x],'bowel-line, published CCLE MSI adjusted',
                      'published CCLE MSI',('published_MSI',),bowel,'LN_IC50',
                      'Histology_MSI','bowel')
    for k,covs in enumerate([(),('pancreas',)]):
        specs[46+k]=('RELA_CT','CollecTRI RELA (RELA only)',f"CollecTRI regulons, {'lineage' if k else 'marginal'}",
                     'lineage' if k else '—',covs,d,'LN_IC50','CollecTRI_sensitivity','all')
    for si,scr in enumerate(['1089','1806']):
        for i,x in enumerate(sigs):
            for k,covs in enumerate([(),('pancreas',)]):
                specs[48+si*6+2*i+k]=(x,labels[x],f"DRUG_ID {scr} ({'lineage' if k else 'marginal'})",
                    'lineage' if k else '—',covs,d,'LN'+scr,'Dual_GDSC2_screens','all')
    s=Sheet('TableS1');auc=Sheet('TableS1_AUC');metrics=[]
    for rn,(x,label,analysis,covlabel,covs,z,y,source,pop) in sorted(specs.items()):
        ar=rn-1 if rn<32 else rn-3  # two explicitly n/a models are absent from AUC
        r=corr(z,x,y,covs)
        s.row(rn,[label,analysis,covlabel,r['k'],r['n'],r['rho'],r['ci_low'],r['ci_high'],r['p'],source])
        ay={'LN_IC50':'AUC','LN1089':'AUC1089','LN1806':'AUC1806'}[y]
        a=corr(z,x,ay,covs)
        adj='+'.join({'growth':'growth','emt':'EMT','pancreas':'lineage',
                     'published_MSI':'MSI'}[c] for c in covs) or 'marginal'
        if rn in range(7,13):pop='growth'
        readout={'sig':'TNFA','RELA':'RELA ULM (cohort background)','antia':'ANTIAPOP','sig178':'TNFA178','RELA_CT':'CollecTRI RELA'}[x]
        auc.row(ar,['D Table S1 AUC',f'Table S1 row {rn}',f'{label} / {analysis} / {covlabel} / {r["k"]}',
             readout,ay,pop,adj,r['n'],r['rho'],r['p'],r['ci_low'],r['ci_high'],
             a['n'],a['k'],a['df'],a['rho'],a['p'],a['ci_low'],a['ci_high'],a['used_lines'],a['status']])
        auc.add(ar,25,'LN_IC50')
        auc.add(ar,26,'Table S1 ln IC50 versus AUC; no BH family defined')
        metrics.extend([dict(table='TableS1',row=rn,x=x,y=y,adjustment=adj,**r),
                        dict(table='TableS1_AUC',row=ar,x=x,y=ay,adjustment=adj,**a)])
        # AUC source rows are computed here, not read from a workbook.
        if rn in [4,5,6]:
            auc.add(ar,27,f'Replication_platforms row {rn+1}')
            for cn,val in zip([28,29,30,31,32],[a['n'],a['rho'],a['ci_low'],a['ci_high'],a['p']]):
                auc.add(ar,cn,val)
        elif rn >= 48:
            auc.add(ar,27,'Dual_GDSC2_screens: same model and endpoint')
            for cn,val in zip([28,29,32],[a['n'],a['rho'],a['p']]):auc.add(ar,cn,val)
    for rn,x in [(32,'RELA'),(33,'antia')]:
        s.row(rn,[labels[x],'EMT-adjusted (22 overlapping genes removed)','EMT (overlap-removed signature)']+
              ['n/a']*6+['not computed (TNFA set only)'])
    # Burden MSI is a separately labelled sensitivity, never a substitute.
    for i,x in enumerate(sigs):
        r=corr(bowel,x,'LN_IC50',('msi',));a=corr(bowel,x,'AUC',('msi',))
        auc.row(61+i,['D Table S1 AUC; burden-proxy sensitivity',f'Table S1 row {41+2*i}',
             f'{labels[x]} / bowel-line, MSI-proxy adjusted / MSI proxy (hypermutated class, mut burden > 2000) / 1',
             ['TNFA','RELA ULM','ANTIAPOP'][i],'AUC','bowel','MSI',r['n'],r['rho'],r['p'],r['ci_low'],r['ci_high'],
             a['n'],a['k'],a['df'],a['rho'],a['p'],a['ci_low'],a['ci_high'],a['used_lines'],a['status']])
        auc.add(61+i,25,'LN_IC50');auc.add(61+i,26,'Table S1 ln IC50 versus AUC; no BH family defined')
    for ei,y in enumerate(['LN_IC50','AUC']):
        results=[]
        for i,x in enumerate(sigs):
            r=corr(d,x,y);a=corr(d.drop(index='ACH-000538'),x,y)
            rn=68+ei*3+i
            for cn,v in {1:'D duodenal exclusion',4:['TNFA','RELA ULM','ANTIAPOP'][i],5:y,8:r['n'],9:r['rho'],10:r['p'],
                         13:a['n'],14:a['k'],15:a['df'],16:a['rho'],17:a['p'],18:a['ci_low'],19:a['ci_high'],
                         20:a['used_lines'],21:a['status'],22:'ACH-000538',23:'Dduodenal:'+y,25:y,
                         26:'full cohort versus duodenal exclusion; same endpoint'}.items():auc.add(rn,cn,v)
            results.append(a)
        for i,q in enumerate(bh_fixed([r['p'] for r in results])):auc.add(68+ei*3+i,24,q)
    for si,(source,label) in enumerate([('Ghandi','Ghandi'),('Cellosaurus','Cellosaurus'),('proxy','burden proxy')]):
        z=bowel.copy()
        z['source_MSI']=calls[source].map({'MSS':0.,'MSI-H':1.}).reindex(z.index)
        rlist=[corr(z,x,'AUC',('source_MSI',)) for x in sigs]
        for i,(x,r,qval) in enumerate(zip(sigs,rlist,bh_fixed([r['p'] for r in rlist]))):
            auc.row(78+3*si+i,[label,'AUC',['TNFA','RELA ULM','ANTIAPOP'][i],r['n'],r['k'],r['df'],r['rho'],r['p'],
                          r['ci_low'],r['ci_high'],r['used_lines'],r['status'],qval])
        if source=='Ghandi':
            ln=[corr(z,x,'LN_IC50',('source_MSI',)) for x in sigs]
            for i,qval in enumerate(bh_fixed([r['p'] for r in ln])):s.add(41+2*i,11,qval)
    # Registry coordinates above are worksheet row numbers.
    s.cells={(r-1,c):v for (r,c),v in s.cells.items()}
    auc.cells={(r-1,c):v for (r,c),v in auc.cells.items()}
    s.row(0,['Supplementary Table S1. Robustness of the GDSC2 oxaliplatin association; partial-correlation t tests, df=n-2-k; Fisher-z CI.'])
    s.row(2,['readout','analysis','covariates','k','n','rho','ci95_low','ci95_high','p_df_n2_k','source',
             'p_BH (published MSI; three readouts)'])
    auc_hdr=['analysis','row_identity','context','readout','metric','population','adjustment',
             'reference_n','reference_rho','reference_p','reference_ci_low','reference_ci_high',
             'n','k','df','rho','p','ci_low','ci_high','used_lines','status','excluded_lines',
             'family','p_BH','reference_endpoint','comparison_note','AUC_source_row',
             'AUC_source_n','AUC_source_rho','AUC_source_ci_low','AUC_source_ci_high','AUC_source_p']
    for rn,title in [(0,'All 54 Table S1 AUC models; published CCLE MSI primary'),
                     (58,'Mutation-burden proxy MSI sensitivity'),
                     (65,'HUTU80 exclusion sensitivity; retained in primary cohort')]:
        auc.row(rn,[title]);auc.row(rn+1,auc_hdr)
    auc.row(75,['MSI-source AUC sensitivity'])
    auc.row(76,['source','endpoint','readout','n','k','df','rho','p','ci_low','ci_high','used_lines','status','p_BH'])
    s.save();auc.save()
    s=Sheet('Confounder_partials')
    for i,x in enumerate(['sig','antia','RELA']):
        for j,(adj,covs) in enumerate([('marginal',()),('+growth rate',('growth',)),('+EMT',('emt',)),
                                      ('+growth rate +EMT (joint)',('growth','emt'))]):
            r=corr(d,x,'LN_IC50',covs);s.row(2+i*4+j,[labels[x],adj,r['n'],r['rho'],r['p']])
        r=corr(d.dropna(subset=['growth']),x,'LN_IC50')
        s.row(14+i,[labels[x],'marginal (same 58-line subset)',r['n'],r['rho'],r['p']])
    for i,x in enumerate(sigs+['MYC']):
        r=corr(d,x,'LN_IC50',('pancreas',))
        s.row(20+i,[{'sig':'TNFA/NF-kB ssGSEA','MYC':'MYC_TARGETS_V1 (control)'}.get(x,labels.get(x)), 'lineage',r['n'],r['rho'],r['p']])
    for i,x in enumerate(sigs):
        for j,(adj,covs) in enumerate([('(a) EMT + lineage',('emt','pancreas')),
                 ('(b) growth rate + lineage',('growth','pancreas')),('(c) growth rate + EMT + lineage',('growth','emt','pancreas'))]):
            r=corr(d,x,'LN_IC50',covs)
            s.row(27+i*3+j,[labels[x].replace('κ','k'),adj,r['n'],r['rho'],r['p']])
    s.cells={(r-1,c):v for (r,c),v in s.cells.items()}
    s.row(0,['signature','adjustment','n','ρ','p'])
    s.row(17,['Lineage-adjusted partial Spearman; df=n-2-k'])
    s.row(18,['signature','covariate','n','rho','p'])
    s.row(24,['Joint adjustment: lineage and listed covariates'])
    s.row(25,['signature','adjustment','n','rho','p'])
    s.row(35,['All p values use the partial-correlation t distribution with df=n-2-k, from unrounded rho.'])
    s.save()
    s=Sheet('Fig2a_3_SourceData')
    columns=['Cell_line_name','OncotreeLineage','TNFA_NFKB_ssGSEA','RELA_ulm','LN_IC50_averaged_primary',
             'LN_IC50_DRUG_ID_1089','LN_IC50_DRUG_ID_1806','GDSC2_AUC_oxaliplatin','PRISM_AUC_oxaliplatin',
             'CTRPv2_AUC_oxaliplatin','GLDS_GDSC2','GLDS_PRISM','GLDS_CTRPv2','growth_rate','EMT_score']
    for i,(mid,row) in enumerate(acc.sort_index().iterrows()):s.row(5+i,[mid]+[row[c] for c in columns])
    for i,x in enumerate(sigs):
        r=corr(d,x,'LN_IC50',('pancreas',))
        s.row(80+i,[f'GDSC2 LN_IC50 — Pooled, lineage-adjusted (n = {r["n"]})',labels[x],
                   r['n'],r['k'],r['df'],r['rho'],r['ci_low'],r['ci_high'],r['p']])
    s.save()
    s=Sheet('EMT_model_comparison')
    full=sm.OLS(d.LN_IC50,sm.add_constant(d[['sig','emt','pancreas']])).fit()
    reduced=sm.OLS(d.LN_IC50,sm.add_constant(d[['emt','pancreas']])).fit()
    for rn,label,fit in [(5,'LN_IC50 ~ NFkB + EMT + lineage',full),(6,'LN_IC50 ~ EMT + lineage',reduced)]:
        s.row(rn,[label,fit.rsquared_adj,fit.aic,int(fit.nobs)])
    for rn,x,label in [(10,'sig','NFkB beta'),(11,'emt','EMT beta')]:
        s.row(rn,[label,full.params[x],full.bse[x],full.pvalues[x]])
    s.cells={(r-1,c):v for (r,c),v in s.cells.items()}
    s.row(0,['EMT model comparison: NF-kB + EMT + lineage versus EMT + lineage; 71-line cohort.'])
    s.row(1,['Supports Supplementary Methods S3-S4.'])
    s.row(3,['model','adj_R2','AIC','n','estimate','se','p'])
    s.row(7,['full model coefficients'])
    s.row(8,['term','estimate','se','p'])
    s.save()
    # Additional TF activities, all-expression background (same public definitions).
    import decoupler as dc
    expr=pd.read_csv(RAW/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',index_col=0)
    expr.index=expr.index.str.split(' ').str[0]
    expr.columns=expr.columns.str.split(' (',regex=False).str[0]
    net=pd.read_csv(ROOT/'data/dorothea_decoupler22_AC.csv')
    net=net.loc[net.source.isin(['RELA','NFKB1','RELB','NFKB2']),['source','target','weight']]
    acts=dc.mt.ulm(expr,net,verbose=False)[0]
    cnet=pd.read_csv(ROOT/'data/collectri_RELA_frozen.csv')
    cacts=dc.mt.ulm(expr,cnet[['source','target','weight']],verbose=False)[0]
    acts.to_csv(W/'nfkb_tf_all.csv');cacts.to_csv(W/'collectri_all.csv')
    d=d.join(acts[['RELB','NFKB2']])
    s=Sheet('CollecTRI_sensitivity')
    cd=d.copy()
    cd['CT_NFKB1']=cacts.NFKB1.reindex(d.index)
    for rn,label,x,y,covs in [
        (4,'CollecTRI RELA vs DoRothEA RELA ulm','RELA_CT','RELA',()),
        (5,'CollecTRI RELA vs oxaliplatin LN_IC50 (marginal)','RELA_CT','LN_IC50',()),
        (6,'CollecTRI RELA vs oxaliplatin LN_IC50 (lineage)','RELA_CT','LN_IC50',('pancreas',)),
        (7,'CollecTRI NFKB1 vs DoRothEA RELA ulm','CT_NFKB1','RELA',()),
        (8,'CollecTRI NFKB1 vs oxaliplatin LN_IC50 (marginal)','CT_NFKB1','LN_IC50',()),
        (9,'CollecTRI NFKB1 vs oxaliplatin LN_IC50 (lineage)','CT_NFKB1','LN_IC50',('pancreas',)),
        (10,'CollecTRI RELA vs TNFA/NF-kB ssGSEA','RELA_CT','sig',()),
        (11,'DoRothEA RELA ulm vs TNFA/NF-kB ssGSEA','RELA','sig',())]:
        r=corr(cd,x,y,covs);s.row(rn,[label,r['n'],r['rho'],r['p']])
    s.save()
    hdr=pd.read_csv(RAW/'CRISPRGeneEffect.csv',nrows=0).columns
    cols=[next(c for c in hdr if c.startswith(tf+' (')) for tf in ['RELA','NFKB1']]
    ce=pd.read_csv(RAW/'CRISPRGeneEffect.csv',usecols=[hdr[0]]+cols,index_col=0)
    ce.index=ce.index.str.split(' ').str[0]
    for tf,c in zip(['RELA','NFKB1'],cols):d[tf+'_dep']=ce[c].reindex(d.index)
    s=Sheet('TF_activity_statistics')
    for start,features,covs,label,suffix in [
        (5,['RELA','NFKB1','RELB','NFKB2'],(),'DoRothEA_activity_vs_LN_IC50',''),
        (12,['RELA','NFKB1'],(),'CRISPR_dependency_vs_LN_IC50','_dep'),
        (17,['RELA','NFKB1','RELB','NFKB2'],('pancreas',),'DoRothEA_activity_vs_LN_IC50_lineage_adjusted',''),
        (24,['RELA','NFKB1'],('pancreas',),'CRISPR_dependency_vs_LN_IC50_lineage_adjusted','_dep')]:
        rr=[corr(d,x+suffix,'LN_IC50',covs) for x in features]
        for i,(x,r,q) in enumerate(zip(features,rr,bh_fixed([r['p'] for r in rr]))):
            s.row(start+i,[x,r['n'],r['rho'],r['p'],q,label])
    for start,covs,lab in [(29,(),'signature_activity_vs_RELA_dependency'),
                          (33,('pancreas',),'signature_activity_vs_RELA_dependency_lineage_adjusted')]:
        for i,x in enumerate(['sig','RELA']):
            r=corr(d,x,'RELA_dep',covs)
            s.row(start+i,[['TNFA_NFKB_ssGSEA','RELA_ulm_activity'][i],r['n'],r['rho'],r['p'],lab])
    s.save()
    s=Sheet('Regulons');rn=5
    for resource,path in [('DoRothEA A–C','dorothea_RELA_NFKB1_frozen.csv'),('CollecTRI','collectri_RELA_frozen.csv')]:
        for r in pd.read_csv(ROOT/'data'/path).itertuples(index=False):
            s.row(rn,[resource,r.source,r.target,r.sign,r.weight,getattr(r,'confidence','not provided')]);rn+=1
    s.save()
    s=Sheet('Replication_platforms')
    def rep(rn,endpoint,scope,x,y,covs=(),z=None,label=None):
        r=corr(d if z is None else z,x,y,covs)
        s.row(rn,[endpoint,scope,label or {'sig':'TNFA/NF-kB ssGSEA','RELA':'RELA ulm activity','antia':'Anti-apoptotic (9-gene)'}[x],
                  'lineage' if covs else 'marginal']+values(r))
    for y,start in [('LN_IC50',2),('AUC',5)]:
        for i,x in enumerate(sigs):rep(start+i,f'{y} (GDSC2 rel. 8.5, 27Oct23)','All',x,y)
    for y,base in [('LN_IC50',8),('AUC',14)]:
        for li,lineage in enumerate(['Bowel','Pancreas']):
            for i,x in enumerate(sigs):rep(base+li*3+i,f'GDSC2 {y} (rel. 8.5, 27Oct23)',lineage,x,y,z=d.loc[d.lineage.eq(lineage)])
    for y,base,endpoint in [('PRISM',20,'PRISM 19Q4 secondary screen (oxaliplatin AUC)'),
                           ('CTRP',32,'CTRPv2 CTD^2 (oxaliplatin AUC; DepMap download)')]:
        for i,x in enumerate(sigs):
            for j,covs in enumerate([(),('pancreas',)]):rep(base+i*2+j,endpoint,'All (Pancreas+Bowel)',x,y,covs)
        for li,lineage in enumerate(['Bowel','Pancreas']):
            for i,x in enumerate(sigs):rep(base+6+li*3+i,endpoint,lineage,x,y,z=d.loc[d.lineage.eq(lineage)])
    for rn,y in [(44,'LN_IC50'),(45,'AUC')]:
        r=corr(d,'CTRP',y);s.row(rn,['CTRPv2 vs GDSC2 oxaliplatin (same lines)','All','CTRP AUC vs GDSC2 '+y,'marginal']+values(r))
    s.row(50,['BETWEEN-LINEAGE DIFFERENCE: independent Fisher-z comparison of bowel and pancreas Spearman correlations; no multiple-test adjustment.'])
    s.row(51,['endpoint','signature','n_bowel','rho_bowel','n_pancreas','rho_pancreas','z','p'])
    for ei,y in enumerate(['LN_IC50','AUC']):
        for i,x in enumerate(sigs):
            a=corr(d.loc[d.lineage.eq('Bowel')],x,y)
            b=corr(d.loc[d.lineage.eq('Pancreas')],x,y)
            z=(np.arctanh(a['rho'])-np.arctanh(b['rho']))/np.sqrt(1/(a['n']-3)+1/(b['n']-3))
            s.row(52+ei*3+i,['GDSC2 '+y,labels[x],a['n'],a['rho'],b['n'],b['rho'],
                             z,2*stats.norm.sf(abs(z))])
    s.save()
    s=Sheet('Hallmark_benchmark');profiles={}
    s.row(0,['Hallmark benchmark: 50 MSigDB Hallmark signatures versus oxaliplatin response'])
    s.row(1,['GSVA 2.0.0 alpha=.25; Spearman and lineage-adjusted partial Spearman'])
    s.row(3,['A. Correlations with oxaliplatin response; rank of absolute rho within screen'])
    s.row(4,['Screen','Signature','n','rho','p (marginal)','partial rho (lineage-adj)',
             'p (lineage-adj)','Rank (|rho| within screen)'])
    hallmarks=sorted(c for c in sc if c.startswith('HALLMARK_'))
    for si,(y,label) in enumerate([('LN_IC50','GDSC2 (LN_IC50)'),('PRISM','PRISM (AUC)'),('CTRP','CTRPv2 (AUC)')]):
        z=d.join(sc[hallmarks]);rr=[corr(z,x,y) for x in hallmarks]
        ranks=stats.rankdata(-np.abs([r['rho'] for r in rr]),method='min')
        for i,(x,r,rank) in enumerate(zip(hallmarks,rr,ranks)):
            a=corr(z,x,y,('pancreas',))
            s.row(5+si*50+i,[label,x,r['n'],r['rho'],r['p'],a['rho'],a['p'],int(rank)])
        profiles[label]=[r['rho'] for r in rr]
    s.row(156,['B. Between-screen profile correlations (50-signature rho profiles)'])
    s.row(157,['Pair','n signatures','Pearson r','Pearson p','Spearman rho','Spearman p'])
    for rn,(a,b) in enumerate([('GDSC2 (LN_IC50)','PRISM (AUC)'),('GDSC2 (LN_IC50)','CTRPv2 (AUC)'),('PRISM (AUC)','CTRPv2 (AUC)')],158):
        pr=stats.pearsonr(profiles[a],profiles[b]);sp=stats.spearmanr(profiles[a],profiles[b])
        s.row(rn,[a+' vs '+b,len(hallmarks),pr.statistic,pr.pvalue,sp.statistic,sp.pvalue])
    s.save()
    pd.DataFrame(metrics).to_csv(W/'primary_model_statistics.csv',index=False)
    print('Primary and published-MSI models written; random null is appended by benchmark_null.py.')

if __name__=='__main__':main()
