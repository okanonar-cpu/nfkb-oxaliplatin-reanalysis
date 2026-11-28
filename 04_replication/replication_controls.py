"""Public-data TP53–MDM2, ABCB1–taxane controls and descriptive heterogeneity.

Uses fixed markers/agents, canonical ModelID order and seed 20261030.
No target values or published results are inputs. Shared-screen heterogeneity
is descriptive, not a test based on independent cohorts.
"""
from pathlib import Path
import sys
import numpy as np,pandas as pd
from scipy import stats
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from ah_common import corr,bh_fixed,cliff_ci
from sheet_output import Sheet
from phenotype_data import cohort,screens

def main():
    d=cohort().sort_index();ss=screens()
    hdr=pd.read_csv(ROOT/'data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv',nrows=0).columns
    col=next(c for c in hdr if c.startswith('ABCB1 ('))
    e=pd.read_csv(ROOT/'data/raw/OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=[hdr[0],col],index_col=0)[col]
    e.index=e.index.str.split(' ').str[0];d['ABCB1']=e.reindex(d.index)
    definitions=[('GDSC2 LN_IC50','LN_IC50','Nutlin-3a (-)'),('GDSC2 AUC','AUC','Nutlin-3a (-)'),
                 ('PRISM','AUC','idasanutlin'),('CTRP DepMap','AUC','nutlin-3'),('CTRP original','AUC','nutlin-3')]
    vectors={}
    for screen,metric,agent in definitions:
        vectors[(screen,'TP53_mutant','MDM2 inhibitors')]=ss[screen].MDM2_PRIMARY.reindex(d.index)
        for taxane in ['paclitaxel','docetaxel']:
            hits=[c for c in ss[screen] if c.lower()==taxane]
            vectors[(screen,'ABCB1',taxane)]=ss[screen][hits[0]].reindex(d.index) if hits else pd.Series(np.nan,index=d.index)
        ox='Oxaliplatin' if screen.startswith('GDSC2') else 'oxaliplatin' if screen=='PRISM' else 'OXALIPLATIN' if screen=='CTRP DepMap' else 'oxaliplatin'
        hits=[c for c in ss[screen] if c.lower()=='oxaliplatin']
        assert len(hits)==1,(screen,hits)
        for biomarker in ['TNFA','RELA ULM','ANTIAPOP']:vectors[(screen,biomarker,'oxaliplatin')]=ss[screen][hits[0]].reindex(d.index)
    xcols={'TP53_mutant':'TP53_mutant','ABCB1':'ABCB1','TNFA':'sig','RELA ULM':'RELA','ANTIAPOP':'antia'}
    forest=[];lookup={}
    for group in ['controls','nfkb']:
        for screen,metric,agent in definitions:
            for biomarker,aclass,display in ([('TP53_mutant','MDM2 inhibitors',agent),('ABCB1','paclitaxel','paclitaxel'),('ABCB1','docetaxel','docetaxel')] if group=='controls'
                                            else [(x,'oxaliplatin','oxaliplatin') for x in ['TNFA','RELA ULM','ANTIAPOP']]):
                z=d.copy();z['response']=vectors[(screen,biomarker,aclass)]
                for adjustment,covs in [('marginal',()),('lineage',('lineage',))]:
                    r=corr(z,xcols[biomarker],'response',covs)
                    row=dict(analysis='B4 forest source',biomarker=biomarker,screen=screen,agent=display,metric=metric,adjustment=adjustment,
                             agent_class=aclass,**r)
                    forest.append(row);lookup[(screen,biomarker,aclass,adjustment)]=row
    s=Sheet('Replication_summary')
    fields=['analysis','biomarker','screen','agent','metric','adjustment','n','k','df','rho','p','ci_low','ci_high','used_lines','status','agent_class']
    for rn,r in enumerate(forest,3):s.row(rn,[r[k] for k in fields])
    hetero=[]
    pairs=[('ABCB1','docetaxel'),('ABCB1','paclitaxel'),('ANTIAPOP','oxaliplatin'),
           ('RELA ULM','oxaliplatin'),('TNFA','oxaliplatin'),('TP53_mutant','MDM2 inhibitors')]
    for biomarker,agentclass in pairs:
        for adjustment in ['lineage','marginal']:
            for gdsc in ['GDSC2 LN_IC50','GDSC2 AUC']:
                for ctrp in ['CTRP DepMap','CTRP original']:
                    rr=[lookup[(sc,biomarker,agentclass,adjustment)] for sc in [gdsc,'PRISM',ctrp]]
                    z=np.arctanh([r['rho'] for r in rr]);weight=np.array([r['n']-r['k']-3 for r in rr])
                    mean=np.average(z,weights=weight);Q=float(np.sum(weight*(z-mean)**2));df=len(rr)-1
                    row=dict(biomarker=biomarker,agent=agentclass,adjustment=adjustment,gdsc_endpoint=gdsc,ctrp_source=ctrp,
                             n_screens=len(rr),Q=Q,df=df,p_Q=float(stats.chi2.sf(Q,df)),I_squared=max(0,(Q-df)/Q) if Q else 0,
                             note='descriptive; overlapping cell lines; no independence assumed')
                    hetero.append(row);s.row(67+len(hetero)-1,list(row.values()))
    s.save()
    records=[];s=Sheet('Replication_controls')
    for si,(screen,metric,agent) in enumerate(definitions):
        base=3+si*8
        family='primary' if screen in ['GDSC2 LN_IC50','PRISM','CTRP DepMap'] else screen
        z=d.copy();z['response']=vectors[(screen,'TP53_mutant','MDM2 inhibitors')]
        for i,pop in enumerate(['all','bowel','pancreas']):
            zz=z if pop=='all' else z.loc[z.lineage.eq(0 if pop=='bowel' else 1)]
            zz=zz[['TP53_mutant','response']].dropna();xm=zz.loc[zz.TP53_mutant.eq(1),'response'];xw=zz.loc[zz.TP53_mutant.eq(0),'response']
            ties=zz.response.duplicated().any();method='exact' if min(len(xm),len(xw))<=8 and not ties else 'asymptotic'
            p=float(stats.mannwhitneyu(xm,xw,alternative='two-sided',method=method,use_continuity=True).pvalue)
            delta,lo,hi=cliff_ci(xm.values,xw.values)
            r=dict(row=base+i,analysis='B1 TP53 MDM2',screen=screen,agent=agent,metric=metric,population=pop,adjustment='MWU',
                   n=len(zz),n_mut=len(xm),n_wt=len(xw),p=p,cliff_delta=delta,ci_low=lo,ci_high=hi,expected_direction=1,
                   family='B1MWU:'+family,used_lines=';'.join(zz.index),status='complete',TP53_classification='DAN-G and T84 mutant (NCI TP53 Database R21; Cellosaurus)',
                   median_mut=float(xm.median()),median_wt=float(xw.median()),mwu_method='exact' if method=='exact' else 'asymptotic, ties corrected, continuity',
                   ties=bool(ties),role='primary: verified mutant')
            records.append(r)
        r=lookup[(screen,'TP53_mutant','MDM2 inhibitors','lineage')].copy()
        records.append(dict(row=base+3,analysis='B1 TP53 MDM2',screen=screen,agent=agent,metric=metric,population='all',adjustment='lineage',
                            expected_direction=1,family='B1rho:'+family,TP53_classification='DAN-G and T84 mutant (NCI TP53 Database R21; Cellosaurus)',role='primary: verified mutant',
                            **{k:r[k] for k in ['n','p','ci_low','ci_high','used_lines','status','k','df','rho']}))
        for ti,tax in enumerate(['paclitaxel','docetaxel']):
            for j,adj in enumerate(['marginal','lineage']):
                r=lookup[(screen,'ABCB1',tax,adj)]
                records.append(dict(row=base+4+ti*2+j,analysis='B2 ABCB1 taxane',screen=screen,agent=tax,metric=metric,population='all',
                                    adjustment=adj,expected_direction=1,family='B2:'+family,role='primary: verified mutant',
                                    **{k:r[k] for k in ['n','p','ci_low','ci_high','used_lines','status','k','df','rho']}))
    record_calls=pd.read_csv(ROOT/'work/results/depmap_tp53_record_only.csv').set_index('ModelID').TP53_class
    for si,(screen,metric,agent) in enumerate(definitions):
        z=d.copy()
        z['TP53_mutant']=record_calls.map({'wt':0.,'mutant':1.}).reindex(z.index)
        z['response']=vectors[(screen,'TP53_mutant','MDM2 inhibitors')]
        family='primary' if screen in ['GDSC2 LN_IC50','PRISM','CTRP DepMap'] else screen
        for i,pop in enumerate(['all','bowel','pancreas']):
            zz=z if pop=='all' else z.loc[z.lineage.eq(0 if pop=='bowel' else 1)]
            zz=zz.dropna(subset=['TP53_mutant','response'])
            xm=zz.loc[zz.TP53_mutant.eq(1),'response'];xw=zz.loc[zz.TP53_mutant.eq(0),'response']
            ties=zz.response.duplicated().any()
            u=stats.mannwhitneyu(xm,xw,alternative='two-sided')
            delta,lo,hi=cliff_ci(xm.values,xw.values)
            records.append(dict(row=43+4*si+i,analysis='B1 TP53 MDM2',screen=screen,agent=agent,
                   metric=metric,population=pop,adjustment='MWU',n=len(zz),n_mut=len(xm),n_wt=len(xw),
                   p=float(u.pvalue),cliff_delta=delta,ci_low=lo,ci_high=hi,expected_direction=1,
                   family='B1MWU:'+family,used_lines=';'.join(zz.index),status='complete',
                   TP53_classification='DepMap mutation calls only',median_mut=xm.median(),median_wt=xw.median(),
                   mwu_method='exact' if min(len(xm),len(xw))<=8 and not ties else
                   'asymptotic, ties corrected, continuity',ties=bool(ties),
                   role='sensitivity: record-only classification'))
        r=corr(z,'TP53_mutant','response',('lineage',))
        records.append(dict(row=46+4*si,analysis='B1 TP53 MDM2',screen=screen,agent=agent,
                            metric=metric,population='all',adjustment='lineage',expected_direction=1,
                            family='B1rho:'+family,TP53_classification='DepMap mutation calls only',
                            role='sensitivity: record-only classification',**r))
    rec=pd.DataFrame(records)
    for family,g in rec.groupby(['role','family']):
        rec.loc[g.index,'p_BH']=bh_fixed(g.p)
    for tax in ['paclitaxel','docetaxel']:
        for adj in ['marginal','lineage']:
            good=rec.loc[rec.analysis.eq('B2 ABCB1 taxane') & rec.agent.eq(tax)&rec.adjustment.eq(adj)&
                         rec.screen.isin(['GDSC2 LN_IC50','PRISM','CTRP DepMap'])]
            positive=int(((good.rho>0)&(good.p<.05)).sum())
            rec.loc[good.index,'replication_screens_positive']=positive
            rec.loc[good.index,'replication_pass']=str(positive>=2)
    for adjustment in ['MWU','lineage']:
        for role in ['primary: verified mutant','sensitivity: record-only classification']:
            good=rec.loc[rec.analysis.eq('B1 TP53 MDM2')&rec.population.eq('all')&rec.adjustment.eq(adjustment)&
                         rec.role.eq(role)&rec.screen.isin(['GDSC2 LN_IC50','PRISM','CTRP DepMap'])]
            direction=good.cliff_delta if adjustment=='MWU' else good.rho
            positive=int(((direction>0)&(good.p<.05)).sum())
            rec.loc[good.index,'replication_screens_positive']=positive
            rec.loc[good.index,'replication_pass']=str(positive>=2)
    fields=['analysis','screen','agent','metric','population','adjustment','n','n_mut','n_wt','p','cliff_delta','ci_low','ci_high',
            'expected_direction','family','used_lines','status','TP53_classification','median_mut','median_wt','mwu_method','ties',
            'k','df','rho','p_BH','replication_screens_positive','replication_pass','role']
    s.row(0,['TP53–MDM2 and ABCB1–taxane controls: primary verified-mutant calls, then record-only sensitivity'])
    s.row(1,fields)
    for r in rec.to_dict('records'):s.row(int(r['row'])-1,[r.get(k) for k in fields])
    # Available agents are enumerated from release target annotations, not a result template.
    gd=pd.read_pickle(ROOT/'work/out/gdsc.pkl')
    pr=pd.read_csv(ROOT/'data/raw/secondary-screen-dose-response-curve-parameters.csv',low_memory=False)
    cpd=pd.read_pickle(ROOT/'work/out/compounds.pkl')
    agents=[]
    for r in gd[gd.PUTATIVE_TARGET.astype(str).str.contains('MDM2',case=False,na=False)].drop_duplicates('DRUG_ID').itertuples():
        agents.append(['B1 available MDM2 agents','GDSC2',r.DRUG_NAME,r.DRUG_ID,r.PUTATIVE_TARGET,r.DRUG_ID==1047,None])
    for r in pr[pr.target.astype(str).str.contains('MDM2',case=False,na=False)].drop_duplicates('name').itertuples():
        agents.append(['B1 available MDM2 agents','PRISM',r.name,r.broad_id,r.target,r.name=='idasanutlin',r.moa])
    for r in cpd[cpd.gene_symbol_of_protein_target.astype(str).str.contains('MDM2',case=False,na=False)].itertuples():
        agents.append(['B1 available MDM2 agents','CTRPv2',r.cpd_name,r.master_cpd_id,r.gene_symbol_of_protein_target,r.master_cpd_id==411722,None])
    s.row(65,['Available MDM2-targeted agents'])
    s.row(66,['analysis','screen','agent','agent_id','target','selected','moa'])
    for rn,row in enumerate(agents,67):s.row(rn,row)
    s.save()
    rec.to_csv(ROOT/'work/replication_control_statistics.csv',index=False)
    pd.DataFrame(hetero).to_csv(ROOT/'work/replication_heterogeneity.csv',index=False)
    print(rec.loc[rec.analysis.eq('B1 TP53 MDM2')&rec.population.eq('all'),['screen','adjustment','n','p','cliff_delta']].to_string(index=False))
if __name__=='__main__':main()
