"""Emit release-specific oxaliplatin screening conditions from public sources.

Numeric fields are computed from the raw public files:
- GDSC2 minimum/maximum concentrations from MIN_CONC/MAX_CONC in the fitted
  dose-response metadata (release 8.5, 27 October 2023) for DRUG_ID 1089/1806;
- PRISM observed dose series from the 19Q4 treatment-info file;
- CTRPv2 observed dose series, per-experiment unique-dose-count distribution,
  compound count and unique experiment identifiers from the expanded 2015
  CTRPv2 release.

Documentation-level annotations (duration, assay readout, stock-solvent
status) are taken from the cited public sources; they are not computed
quantities.
"""
from pathlib import Path
import sys, json, zipfile
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from sheet_output import Sheet
from phenotype_data import assay_doses, RAW

GDSC_SRC=('Sanger Institute, Drug Sensitivity documentation (accessed 2026); '
          'GDSC2 and Normalisation sections')
PRISM_SRC=('PRISM Repurposing 19Q4 release, DOI 10.6084/m9.figshare.9393293; '
           'treatment metadata and release description')
PRISM_PUB=('Corsello 2020, Nature Cancer, DOI 10.1038/s43018-019-0018-6; '
           'PRISM screening and Figure 1')
CTRP_SRC=('NCI CTD2 Broad Institute, expanded CTRP release; '
          'Small-Molecule Sensitivity Profiling')
CTRP_PUB=('Seashore-Ludlow 2015, Cancer Discovery, '
          'DOI 10.1158/2159-8290.CD-15-0235; Methods, Small-molecule profiling')

def gdsc2_conc_ranges():
    """Unique MIN_CONC/MAX_CONC values per oxaliplatin DRUG_ID (fitted metadata)."""
    gd = pd.read_excel(RAW/'GDSC2_fitted_dose_response_27Oct23.xlsx',
                       usecols=['DRUG_ID','DRUG_NAME','MIN_CONC','MAX_CONC'])
    gd = gd[gd.DRUG_NAME.eq('Oxaliplatin')]
    out={}
    for did in [1089,1806]:
        s=gd[gd.DRUG_ID.eq(did)]
        assert len(s)>0
        out[did]={'min':sorted(s.MIN_CONC.unique()),'max':sorted(s.MAX_CONC.unique())}
    return out

def ctrp_dose_records():
    """Oxaliplatin (master_cpd_id 375582) well-record doses, release-level counts."""
    rec=pd.read_csv(ROOT/'data'/'sources'/'CTRP_oxaliplatin_dose_records.csv')
    assert rec.master_cpd_id.eq(375582).all()
    with zipfile.ZipFile(RAW/'CTRPv2.0_2015_ctd2_ExpandedDataset.zip') as z:
        cpd=pd.read_csv(z.open('v20.meta.per_compound.txt'),sep='\t')
        it=pd.read_csv(z.open('v20.data.per_cpd_well.txt'),sep='\t',
                       chunksize=500000,usecols=['experiment_id'])
        ids=set()
        for c in it: ids.update(c.experiment_id.unique())
    return rec, len(cpd), len(ids)

if __name__=='__main__':
    s=Sheet('Assay_conditions')
    s.row(1,['Release-specific oxaliplatin screening conditions'])
    s.row(2,['analysis','screen','field','value','numeric_value','status',
             'evidence','source'])
    r=3
    H='H oxaliplatin screening conditions'
    ranges=gdsc2_conc_ranges()
    for did in [1089,1806]:
        rr=ranges[did]
        s.row(r,[H,f'GDSC2 {did}','screen release',
                 '8.5; fitted-data release 27 October 2023','','verified',
                 'Analysed release and compound identifiers',GDSC_SRC]); r+=1
        for m in rr['min']:
            s.row(r,[H,f'GDSC2 {did}','minimum concentration','µM',m,'verified',
                     'MIN_CONC in fitted response metadata',GDSC_SRC]); r+=1
        for m in rr['max']:
            s.row(r,[H,f'GDSC2 {did}','maximum concentration','µM',m,'verified',
                     'MAX_CONC in fitted response metadata',GDSC_SRC]); r+=1
        s.row(r,[H,f'GDSC2 {did}','dose count','7',7,
                 'documented protocol; curve-level count unavailable',
                 'Two documented GDSC2 seven-point designs; curve-level dose '
                 'count and exact design not provided in fitted metadata',
                 GDSC_SRC]); r+=1
        s.row(r,[H,f'GDSC2 {did}','duration','72 hours',72,'verified',
                 'Drug incubation; treatment 24 h after seeding',GDSC_SRC]); r+=1
        s.row(r,[H,f'GDSC2 {did}','assay',
                 'CellTiter-Glo; ATP-associated metabolic viability','','verified',
                 'GDSC2 assay, not GDSC1 resazurin/Syto60',GDSC_SRC]); r+=1
        s.row(r,[H,f'GDSC2 {did}','oxaliplatin stock solvent','not documented','',
                 'unresolved',
                 'DMSO described as vehicle in most cases; oxaliplatin-specific '
                 'stock solvent not established',GDSC_SRC]); r+=1
    doses_prism=assay_doses()
    s.row(r,[H,'PRISM','screen release','19Q4; HTS002 for analysed oxaliplatin','',
             'verified','No oxaliplatin MTS010 record in selected response data',
             PRISM_SRC]); r+=1
    s.row(r,[H,'PRISM','minimum concentration','µM',float(doses_prism[0]),
             'verified','Actual treatment metadata, not rounded paper range',
             PRISM_SRC]); r+=1
    s.row(r,[H,'PRISM','maximum concentration','µM',float(doses_prism[-1]),
             'verified','Actual treatment metadata; generic protocol says '
             'approximately 10 µM',PRISM_SRC]); r+=1
    s.row(r,[H,'PRISM','dose count','8; four-fold serial dilution',len(doses_prism),
             'verified','Eight unique actual doses',PRISM_SRC]); r+=1
    s.row(r,[H,'PRISM','duration','5 days / 120 hours',120,'verified',
             'Time from perturbation to lysis',PRISM_PUB]); r+=1
    s.row(r,[H,'PRISM','assay',
             'Lentiviral mRNA barcode abundance; Luminex fluorescence','',
             'verified','Pooled-cell viability readout; not the CellTiter-Glo '
             'follow-up assay',PRISM_PUB]); r+=1
    s.row(r,[H,'PRISM','oxaliplatin stock solvent','not documented','',
             'unresolved','DMSO negative-control normalization does not identify '
             'compound stock solvent',PRISM_PUB]); r+=1
    rec,n_cpd,n_exp=ctrp_dose_records()
    doses_ctrp=np.array(sorted(rec.cpd_conc_umol.unique()))
    per_exp=rec.groupby('experiment_id').cpd_conc_umol.nunique()
    dist={str(k):int(v) for k,v in
          per_exp.value_counts().sort_index().items()}
    s.row(r,[H,'CTRPv2','screen release',
             f'2015 expanded release; {n_cpd} compounds; '
             f'{n_exp} unique experiment identifiers','','verified',
             'Original expanded data; not only the earlier 481-compound paper '
             'snapshot',CTRP_SRC]); r+=1
    s.row(r,[H,'CTRPv2','minimum concentration','µM',float(doses_ctrp[0]),
             'verified','Observed compound-well dose records',CTRP_SRC]); r+=1
    s.row(r,[H,'CTRPv2','maximum concentration','µM',float(doses_ctrp[-1]),
             'verified','Observed dose records and top-test-concentration '
             'metadata',CTRP_SRC]); r+=1
    s.row(r,[H,'CTRPv2','dose count',
             f'{len(doses_ctrp)} planned; raw well-record dose availability varies',
             len(doses_ctrp),'verified',
             'Raw well-record unique-dose counts per experiment; not post-QC '
             'curve-point counts: '+json.dumps(dist,separators=(',',': ')),
             CTRP_SRC]); r+=1
    s.row(r,[H,'CTRPv2','duration','72 hours',72,'verified',
             'Incubation after compound addition',CTRP_PUB]); r+=1
    s.row(r,[H,'CTRPv2','assay',
             'CellTiter-Glo; ATP surrogate for cell number and growth','',
             'verified','1536-well CTRPv2 profiling',CTRP_SRC]); r+=1
    s.row(r,[H,'CTRPv2','oxaliplatin stock solvent','not documented','',
             'unresolved','DMSO-normalized viability does not establish '
             'oxaliplatin stock solvent',CTRP_SRC]); r+=1
    assert r<=32, f'conditions block overran fixed layout: {r}'
    s.row(34,['Observed dose series'])
    s.row(35,['analysis','screen','dose_order','concentration_uM'])
    for i,dose in enumerate(doses_prism,1):
        s.row(35+i,[H,'PRISM',i,dose])
    for i,dose in enumerate(doses_ctrp,1):
        s.row(35+len(doses_prism)+i,[H,'CTRPv2',i,dose])
    s.save()
