#!/usr/bin/env python3
"""Build the data file for Supplementary Tables S1-S6 from Supplementary_Data.xlsx.

Usage: python3 build_si_data.py Supplementary_Data.xlsx si_text.json si_data.json
Formats every table value from the Supplementary Data workbook (half-up rounding of the
displayed values follows Python formatting of the stored values; p values as in the manuscript).
Prose (title, figure legend) comes from si_text.json.
"""
import sys, json, math, openpyxl
F, TXT, OUTJ = sys.argv[1:4]
wb = openpyxl.load_workbook(F, read_only=True, data_only=True)
rows = lambda s: [list(r) for r in wb[s].iter_rows(values_only=True)]
M = '−'
SUP = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
def fp(p):
    if p is None or isinstance(p, str): return '—'
    if p < 0.001:
        e = math.floor(math.log10(p)); m = p / 10 ** e
        if round(m, 1) >= 10: m /= 10; e += 1
        return f'{m:.1f} × 10{str(e).translate(SUP)}'
    if p < 0.01: return f'{p:.3f}'
    d = 2 - 1 - math.floor(math.log10(p)); return f'{p:.{d}f}'
def fn(x, d=2):
    s = f'{x:.{d}f}'; return s.replace('-', M) if not s.strip('-0.') == '' else s.lstrip('-')
def fb(x, d=2): return fn(x, 3) if (x != 0 and abs(x) < 0.005) else fn(x, d)
def rci(r, lo, hi): return f'{fn(r)} [{fb(lo)}, {fb(hi)}]'

# ===================== Tables S1-S4 =====================
out={}
# ---- S1
R=rows('TableS1')[3:59]
R=[r for r in R if r[0] and r[3]!='n/a']
key={'TNFA/NF-κB ssGSEA':0,'RELA ulm activity':1,'anti-apoptotic set':2,'CollecTRI RELA (RELA only)':1}
lab={
 'marginal':('All 71 lines','Marginal'),
 'marginal (same 58-line subset)':('58 lines with growth-rate data','Marginal'),
 'growth rate (58-line subset)':('58 lines with growth-rate data','Growth rate'),
 'growth rate + EMT':('58 lines with growth-rate data','Growth rate + EMT'),
 'growth rate + lineage':('58 lines with growth-rate data','Growth rate + lineage'),
 'growth rate + EMT + lineage':('58 lines with growth-rate data','Growth rate + EMT + lineage'),
 'EMT-adjusted':('All 71 lines','EMT'),
 'lineage-adjusted':('All 71 lines','Lineage'),
 'EMT + lineage':('All 71 lines','EMT + lineage'),
 'EMT-adjusted (22 overlapping genes removed)':('All 71 lines','EMT, 22 shared genes removed from the signature'),
 'excluding KP-3 and QGP-1 (marginal)':('Adenocarcinoma lines only (KP-3 and QGP-1 excluded)','Marginal'),
 'excluding KP-3 and QGP-1 (lineage)':('Adenocarcinoma lines only (KP-3 and QGP-1 excluded)','Lineage'),
 'bowel-line marginal':('Bowel adenocarcinoma lines','Marginal'),
 'bowel-line, MSI-proxy adjusted':('Bowel adenocarcinoma lines','MSI proxy'),
 'bowel-line, published CCLE MSI adjusted':('Bowel adenocarcinoma lines','Published MSI status'),
 'CollecTRI regulons, marginal':('RELA activity from CollecTRI regulons (71 lines)','Marginal'),
 'CollecTRI regulons, lineage':('RELA activity from CollecTRI regulons (71 lines)','Lineage'),
 'DRUG_ID 1089 (marginal)':('GDSC2 10 µM screen only (drug identifier 1089)','Marginal'),
 'DRUG_ID 1089 (lineage)':('GDSC2 10 µM screen only (drug identifier 1089)','Lineage'),
 'DRUG_ID 1806 (marginal)':('GDSC2 20 µM screen only (drug identifier 1806)','Marginal'),
 'DRUG_ID 1806 (lineage)':('GDSC2 20 µM screen only (drug identifier 1806)','Lineage')}
order=['All 71 lines','58 lines with growth-rate data','Adenocarcinoma lines only (KP-3 and QGP-1 excluded)','Bowel adenocarcinoma lines','RELA activity from CollecTRI regulons (71 lines)','GDSC2 10 µM screen only (drug identifier 1089)','GDSC2 20 µM screen only (drug identifier 1806)']
G={}
for r in R:
    g,a=lab[r[1]]; d=G.setdefault(g,{}).setdefault(a,{'k':r[3],'n':r[4],'v':[None]*3})
    assert d['k']==r[3] and d['n']==r[4]
    d['v'][key[r[0]]]=(rci(r[5],r[6],r[7]),fp(r[8]))
s1=[]
for g in order:
    s1.append({'sec':g})
    for a,d in G[g].items():
        s1.append({'row':[a,str(d['k']),str(d['n'])]+sum([[x[0],x[1]] if x else ['—','—'] for x in d['v']],[])})
def _swap(lst):
    for i in range(len(lst)-1):
        if lst[i].get('row',[''])[0]=='Growth rate' and lst[i+1].get('row',[''])[0]=='Marginal' and lst[i+1]['row'][2]=='58':
            lst[i],lst[i+1]=lst[i+1],lst[i]; return
_swap(s1)
out['S1']=s1

# ---- S1 AUC block (same row structure, AUC endpoint)
TS1=rows('TableS1')  # list of all rows; index = sheet row - 1
A=[list(r) for r in wb['TableS1_AUC'].iter_rows(values_only=True)]
hd=A[1]; ix={h:i for i,h in enumerate(hd)}
GA={}
for r in A[2:]:
    if r[0]!='D Table S1 AUC' or not r[1] or not str(r[1]).startswith('Table S1 row'): continue
    sr=int(str(r[1]).split()[-1]); base=TS1[sr-1]
    if base[3]=='n/a': continue
    g,a=lab[base[1]]; d=GA.setdefault(g,{}).setdefault(a,{'k':r[ix['k']],'n':r[ix['n']],'v':[None]*3})
    assert d['k']==r[ix['k']] and d['n']==r[ix['n']],(g,a)
    d['v'][key[base[0]]]=(rci(r[ix['rho']],r[ix['ci_low']],r[ix['ci_high']]),fp(r[ix['p']]))
s1b=[]
for g in order:
    if g not in GA: continue
    s1b.append({'sec':g})
    for a,d in G[g].items():
        if a not in GA[g]: continue
        dd=GA[g][a]
        s1b.append({'row':[a,str(dd['k']),str(dd['n'])]+sum([[x[0],x[1]] if x else ['—','—'] for x in dd['v']],[])})
_swap(s1b)
out['S1AUC']=s1b
# ---- S4
S=[list(r) for r in wb['TableS3'].iter_rows(values_only=True)]
MK={'RPPA_p65':'p65 S536 (RPPA)','RELA_Chronos':'RELA dependency (Chronos)'}
OC={'LN_IC50':'Oxaliplatin ln IC50','AUC':'Oxaliplatin AUC','TNFA':'NF-κB signature','RELA ULM':'RELA regulon activity'}
AD={'marginal':'Marginal','lineage':'Lineage'}
s4a=[]
for r in S[2:16]:
    s4a.append([MK[r[0]],OC[r[1]],AD[r[2]],str(r[3]),rci(r[6],r[8],r[9]),fp(r[7]),fp(r[12]) if isinstance(r[12],float) else '—'])
RD={'TNFA':'NF-κB signature','RELA_ULM':'RELA regulon activity','NFKBIA':'NFKBIA protein','TNFAIP3':'TNFAIP3 protein','RELA_CRISPR':'RELA dependency (Chronos)'}
AD2={'marginal':'Marginal','OncotreeLineage':'Lineage'}
s4b=[]
for r in S[20:30]:
    s4b.append([RD[r[1]],AD2[r[2]],str(r[5]),str(r[6]),rci(r[8],r[10],r[11]),fp(r[9]),fp(r[14])])
out['S4A']=s4a; out['S4B']=s4b
# ---- S2
R=rows('TableS2')
A=[]
for r in R[2:12]:
    if r[0]=='CFLAR': A.append(['CFLAR','2']+['—']*9); continue
    A.append([r[0],str(r[1]),fn(r[2]),fp(r[3]),fp(r[7]),fn(r[8]),fp(r[9]),fp(r[10]),str(r[4]),fn(r[5]),fp(r[6])])
B=[]
for r in R[16:31]:
    f=r[0].replace('TNFA/NF-kB ssGSEA (GSVA, primary)','NF-κB signature (ssGSEA)').replace('ulm activity','regulon activity').replace(' (39-line subset)','')
    rest=[str(r[4]),fn(r[5]),fp(r[6])] if r[4]!='not tested' else ['—','—','—']
    B.append([f,str(r[1]),fn(r[2]),fp(r[3])]+rest)
FZ={}
for r in R:
    if r and isinstance(r[0],str) and r[0].strip().startswith('Fisher z,') and 'p =' in r[0]:
        nm=r[0].strip()[len('Fisher z, '):].split(':')[0]
        FZ[nm.replace('TNFA/NF-kB ssGSEA (GSVA, primary)','NF-κB signature (ssGSEA)').replace('ulm activity','regulon activity')]=float(r[0].split('p =')[1])
B=[row+[fp(FZ[row[0]]) if row[0] in FZ else '—'] for row in B]
out['S2A']=A; out['S2B']=B
out['S2notes']=[r[0].strip() for r in R[34:43] if r and r[0]]

# ===================== Tables S5-S7 =====================
def fn(x, d=2):
    s = f'{x:.{d}f}'
    return s.lstrip('-') if s.strip('-0.') == '' else s.replace('-', M)
def fb(x, d=2): return fn(x, 3) if (x != 0 and abs(x) < 0.005) else fn(x, d)
def rci(r, lo, hi, d=2): return f'{fn(r, d)} [{fb(lo, d)}, {fb(hi, d)}]'
def ci(r, n, k=0):
    z = math.atanh(r); se = 1 / math.sqrt(n - k - 3)
    return math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se)
O = out
# ---------------- Table S5 ----------------
PC = rows('Positive_controls')
a = []
for r in PC:
    if r[0] and str(r[0]).split(' (')[0] in ('GDSC2', 'PRISM', 'CTRPv2') and isinstance(r[2], (int, float)) and isinstance(r[3], float):
        a.append([str(r[0]).split(' (')[0], r[1], str(r[2]), rci(r[3], r[4], r[5]), fp(r[6]), rci(r[7], r[9], r[10]), fp(r[8])])
kr = []
for r in PC:
    if r[0] and str(r[0]).split(' (')[0] in ('GDSC2', 'PRISM', 'CTRPv2') and r[1] in ('KRAS_hotspot', 'BRAF_hotspot'):
        mk = 'KRAS hotspot' if r[1] == 'KRAS_hotspot' else 'BRAF hotspot'
        if isinstance(r[7], float):
            kr.append([str(r[0]).split(' (')[0], mk, f'{r[2]}/{r[3]}', rci(r[7], r[8], r[9]), fp(r[6])])
        else:
            kr.append([str(r[0]).split(' (')[0], mk, f'{r[2]}/{r[3]}', 'not testable', '—'])
RC = rows('Replication_controls')
SCN = {'GDSC2 LN_IC50': 'GDSC2 ln IC50', 'GDSC2 AUC': 'GDSC2 AUC', 'PRISM': 'PRISM AUC', 'CTRP DepMap': 'CTRPv2 AUC'}
POP = {'all': 'All lines', 'bowel': 'Bowel', 'pancreas': 'Pancreas'}
tp = []; ab = []
for r in RC:
    if r[0] == 'B1 TP53 MDM2' and str(r[17]).startswith('DAN-G and T84 mutant') and r[1] in SCN:
        if r[5] == 'MWU':
            tp.append([SCN[r[1]], r[2].replace(' (-)', ''), POP[r[4]], f'{r[7]}/{r[8]}', rci(r[10], r[11], r[12]), fp(r[9])])
    if r[0] == 'B2 ABCB1 taxane' and r[1] in SCN:
        lo, hi = r[11], r[12]
        ab.append([SCN[r[1]], r[2], 'Marginal' if r[5] == 'marginal' else 'Lineage', str(r[6]), rci(r[24], lo, hi), fp(r[9])])
# common scale (B4 forest source) and heterogeneity
F4 = {}
for r in rows('Replication_summary'):
    if r[0] == 'B4 forest source' and r[2] in SCN and (r[1] == 'TP53_mutant' or (r[1] == 'TNFA' and r[3] == 'oxaliplatin')):
        F4[(SCN[r[2]], r[1], r[5])] = (r[9], r[11], r[12], r[6])
cs = []
for s in ['GDSC2 ln IC50', 'GDSC2 AUC', 'PRISM AUC', 'CTRPv2 AUC']:
    row = [s]
    for b in ('TNFA', 'TP53_mutant'):
        for adj in ('marginal', 'lineage'):
            r, lo, hi, n = F4[(s, b, adj)]; row.append(rci(r, lo, hi))
    row.insert(1, f"{F4[(s, 'TNFA', 'marginal')][3]}/{F4[(s, 'TP53_mutant', 'marginal')][3]}")
    cs.append(row)
het = []
on = False
for r in rows('Replication_summary'):
    if r[0] and str(r[0]).startswith('Descriptive Q'): on = True; continue
    if on and r[0] in ('TNFA', 'TP53_mutant') and r[4] in ('CTRP DepMap',) and r[2] in ('marginal', 'lineage'):
        het.append(['NF-κB signature – oxaliplatin' if r[0] == 'TNFA' else 'TP53 – MDM2 inhibitors',
                    'Marginal' if r[2] == 'marginal' else 'Lineage', 'ln IC50' if 'LN' in r[3] else 'AUC',
                    fn(r[6]), fp(r[8]), f'{r[9] * 100:.0f}%'])
# matched-line differences
md = []
for r in rows('Matched_line_comparison'):
    if r[0] == 'B3 matched rho difference' and r[5] == 'TNFA' and r[6] == 'marginal' and r[3] in ('PRISM', 'CTRP DepMap') and r[1] in ('PRISM42', 'CTRP64'):
        md.append(['PRISM (42 lines)' if r[3] == 'PRISM' else 'CTRPv2 (64 lines)', 'ln IC50' if r[4] == 'LN_IC50' else 'AUC',
                   fn(r[11]), fn(r[12]), rci(r[14], r[19], r[20]), f'{fn(r[16])}, {fn(r[17])}'])
# phenotype resolution and agreement
PA = rows('Phenotype_agreement')
res = []
for r in PA:
    if r[0] in ('GDSC2', 'PRISM', 'CTRPv2 original') and r[2] == 'Within-range resolution and top-dose viability':
        lab = {'LN_IC50 (DRUG_ID 1089)': 'GDSC2 10 µM screen', 'LN_IC50 (DRUG_ID 1806)': 'GDSC2 20 µM screen'}.get(r[1])
        if r[0] == 'GDSC2' and lab is None: continue
        name = lab or ('PRISM' if r[0] == 'PRISM' else 'CTRPv2 (original release)')
        crit = {'GDSC2 10 µM screen': 'ln IC50 ≤ ln 10 µM', 'GDSC2 20 µM screen': 'ln IC50 ≤ ln 20 µM',
                'PRISM': 'viability at 10.3 µM ≤ 0.5', 'CTRPv2 (original release)': 'viability at 66 µM ≤ 0.5'}[name]
        v = '—' if not isinstance(r[8], float) else f'{fn(r[8])} [{fn(r[9])}, {fn(r[10])}]'
        res.append([name, crit, f'{r[6]}/{r[5]} ({r[7] * 100:.0f}%)', v])
agr = []
PICK = [('GDSC2 1089 ln IC50', 'GDSC2 1806 ln IC50'), ('GDSC2 1089 AUC', 'GDSC2 1806 AUC'),
        ('GDSC2 ln IC50 (averaged)', 'PRISM AUC'), ('GDSC2 AUC (averaged)', 'PRISM AUC'),
        ('GDSC2 ln IC50 (averaged)', 'CTRPv2 DepMap AUC'), ('GDSC2 AUC (averaged)', 'CTRPv2 DepMap AUC'),
        ('PRISM AUC', 'CTRPv2 DepMap AUC')]
for r in PA:
    if r[0] == 'B' and (r[1], r[2]) in PICK and 'Triple' not in str(r[8]):
        agr.append(['Oxaliplatin', f'{r[1]} – {r[2]}', str(r[3]), rci(r[4], r[5], r[6]), fp(r[7])])
for r in PA:
    if r[0] == 'C' and r[1].split()[0] != r[2].split()[0]:
        agr.append(['MDM2 inhibitors', f'{r[1]} – {r[2]}', str(r[3]), rci(r[4], r[5], r[6]), fp(r[7])])
for x in agr:
    x[1] = x[1].replace('CTRPv2 DepMap', 'CTRPv2').replace('(averaged)', '').replace('  ', ' ')
O.update(S5A=a, S5K=kr, S5T=tp, S5B=ab, S5C=cs, S5H=het, S5D=md, S5R=res, S5G=agr)

# ---------------- Table S6 ----------------
G = rows('GLDS_definitions')
DEF = {'PCA_lnIC50': 'Principal component, ln IC50 (primary)', 'PCA_AUC': 'Principal component, AUC', 'Median_lnIC50': 'Median response, ln IC50',
       'Median_AUC': 'Median response, AUC', 'PCA': 'Principal component (primary)', 'Median': 'Median response'}
RD = ['TNFA/NF-κB ssGSEA', 'RELA ULM activity', 'Anti-apoptotic 9-gene ssGSEA']
A6 = {}
for r in G:
    if r[0] in ('GDSC2', 'PRISM', 'CTRPv2 DepMap') and r[2] in RD and r[3] in ('marginal', 'lineage') and isinstance(r[8], float):
        A6.setdefault((r[0], r[1], r[3]), {})[r[2]] = (rci(r[8], r[9], r[10]), fp(r[11]), r[5])
s6a = []
for scr in ('GDSC2', 'PRISM', 'CTRPv2 DepMap'):
    s6a.append({'sec': scr.replace(' DepMap', '')})
    for d in (['PCA_lnIC50', 'PCA_AUC', 'Median_lnIC50', 'Median_AUC'] if scr == 'GDSC2' else ['PCA', 'Median']):
        for adj in ('marginal', 'lineage'):
            v = A6[(scr, d, adj)]
            s6a.append({'row': [DEF[d], 'Marginal' if adj == 'marginal' else 'Lineage', str(v[RD[0]][2])] + sum([[v[x][0], v[x][1]] for x in RD], [])})
s6b = []
DS = {'PCA_lnIC50': 'PC, ln IC50', 'PCA_AUC': 'PC, AUC', 'Median_lnIC50': 'Median, ln IC50', 'Median_AUC': 'Median, AUC', 'PCA': 'PC', 'Median': 'Median'}
for r in G:
    if r[0] in ('GDSC2', 'PRISM') and r[2] in ('PRISM', 'CTRPv2 DepMap') and isinstance(r[7], float) and r[1] in DS and r[3] in DS:
        s6b.append([f"{r[0]} ({DS[r[1]]})", f"{r[2].replace(' DepMap', '')} ({DS[r[3]]})", str(r[4]), rci(r[7], r[8], r[9]), fp(r[10])])
s6c = []
pcd = {}
for r in G:
    if r[0] in ('GDSC2 LN_IC50', 'GDSC2 AUC', 'PRISM', 'CTRP DepMap') and isinstance(r[3], float) and r[3] < 1:
        pcd[r[0]] = (r[3], r[4])
PCK = {('GDSC2', 'PCA_lnIC50'): 'GDSC2 LN_IC50', ('GDSC2', 'PCA_AUC'): 'GDSC2 AUC', ('PRISM', 'PCA'): 'PRISM', ('CTRPv2 DepMap', 'PCA'): 'CTRP DepMap'}
for r in G:
    if r[0] in ('GDSC2', 'PRISM', 'CTRPv2 DepMap') and r[1] in DS and r[4] == 20261030 and isinstance(r[7], float):
        k = PCK.get((r[0], r[1]))
        pc = (f'{pcd[k][0] * 100:.0f}%', f'{pcd[k][1]:.1f}') if k else ('—', '—')
        s6c.append([r[0].replace(' DepMap', ''), DEF[r[1]].replace(' (primary)', ''), str(r[2]), f'{int(r[3]):,}',
                    f'{r[7]:.2f} [{r[8]:.2f}, {r[9]:.2f}]', str(r[10]), f'{r[20]:.2f} [{r[21]:.2f}, {r[22]:.2f}]', f'{r[23]:.2f}', pc[0], pc[1]])
s6d = {}
for r in G:
    if r[0] in ('AUC', 'lnIC50') and r[3] == 'GLDS + lineage' and r[2] in RD:
        s6d.setdefault((r[0], r[1]), {})[r[2]] = (rci(r[7], r[8], r[9]), fp(r[10]))
s6dd = []
for ep in ('lnIC50', 'AUC'):
    for d in ('PCA_lnIC50', 'PCA_AUC'):
        v = s6d[(ep, d)]
        s6dd.append(['ln IC50' if ep == 'lnIC50' else 'AUC', DEF[d].replace(' (primary)', ''), '71'] + sum([[v[x][0], v[x][1]] for x in RD], []))
O.update(S6A=s6a, S6B=s6b, S6C=s6c, S6D=s6dd)

# ---------------- Table S7 ----------------
PP = rows('Patient_pooled')
s7a = []
for r in PP[8:14]:
    if r[0] in ('GSE28702', 'GSE69657', 'GSE83129'):
        s7a.append([r[0], 'NF-κB signature' if r[1].startswith('TNFA') else 'RELA regulon activity', r[3].replace('; pooled', '').replace('; not pooled', ''),
                    f'{r[4]} ({r[5]}/{r[6]})', rci(r[7], r[9], r[10]), f'{r[16] * 100:.0f}%' if isinstance(r[16], float) else 'not pooled'])
for r in PP[2:4]:
    s7a.append(['Pooled (GSE28702 + GSE83129)', 'NF-κB signature' if r[0].startswith('TNFA') else 'RELA regulon activity', 'pre-treatment',
                str(r[3]), rci(r[4], r[6], r[7]), f'p = {fp(r[8])}; van Elteren p = {fp(r[10])}; I² = {r[14] * 100:.0f}%'])
dc = rows('SingleCell_decomposition')
hd = [r for r in dc if r[0] == 'analysis'][0]
cf = []
for r in dc:
    if r[0] == 'F3 counterfactual':
        d = dict(zip(hd, r))
        cf.append(['22 patients, all six cell types' if d['arm'] == 'complete22' else '23 patients, missing cell type imputed',
                   'Only proportions vary' if d['counterfactual'] == 'composition' else 'Only expression profiles vary',
                   f"{d['OLS_R_squared']:.2f} [{d['OLS_R_squared_bootstrap_low']:.2f}, {d['OLS_R_squared_bootstrap_high']:.2f}]",
                   f"{d['rho']:.2f} [{d['bootstrap_low']:.2f}, {d['bootstrap_high']:.2f}]"])
hs = [r for r in dc if r[0] == 'analysis' and r[1] == 'arm'][0]
sh = {}
for r in dc:
    if r[0] == 'F3 exact Shapley': sh.setdefault(r[2], {})[r[1]] = r[5]
NM = {'Epithelial (tumor)': 'Epithelial (tumor)', 'Myeloid/Mast': 'Myeloid / mast', 'Fibroblasts/mesenchymal': 'Fibroblasts', 'T/NK': 'T / NK', 'Endothelial': 'Endothelial', 'B/Plasma': 'B / plasma'}
s7s = [[NM[k], f"{sh[k]['complete22'] * 100:.1f}%", f"{sh[k]['imputed23'] * 100:.1f}%"] for k in NM]
O.update(S7A=s7a, S7C=cf, S7S=s7s)

T = json.load(open(TXT, encoding='utf-8'))
O['title'] = T['title']; O['leg'] = T['leg']
json.dump(O, open(OUTJ, 'w', encoding='utf-8'), ensure_ascii=False, indent=0)
print('written', OUTJ, len(O), 'keys')
