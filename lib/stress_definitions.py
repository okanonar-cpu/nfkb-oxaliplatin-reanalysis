"""Re-extract published dissociation lists and retained public orthology records."""
from pathlib import Path
import re,json
import pandas as pd
SRC=Path(__file__).resolve().parents[1] / 'data' / 'sources'
def sets():
    text=(SRC/'van_den_Brink_supplement.txt').read_text()
    block=text.split('Supplementary table 5.')[1].split('Supplementary table 6.')[0]
    mouse=[s.strip() for s in block.splitlines() if re.fullmatch(r'\s*[A-Za-z0-9-]+\s*',s) and s.strip() not in ['change']]
    assert len(mouse)==140,(len(mouse),mouse)
    ortho=pd.read_csv(SRC/'ensembl_human_mouse_orthology.tsv',sep='\t',dtype=str).fillna('')
    human=[]
    for g in mouse:
        z=ortho.loc[ortho['Mouse gene name'].eq(g)]
        if z.empty and (SRC/f'ensembl_alias_{g}.json').exists():
            aliases=json.loads((SRC/f'ensembl_alias_{g}.json').read_text())
            ids=[x['id'] for x in aliases if x.get('type')=='gene']
            if g=='Mt2':ids=['ENSMUSG00000031762']
            if len(ids)==1:z=ortho.loc[ortho['Mouse gene stable ID'].isin(ids)]
        human.extend(z.loc[z['Mouse homology type'].eq('ortholog_one2one'),'Gene name'])
    human=set(human);assert len(human)==129,len(human)
    of=pd.read_csv(SRC/'OFlanagan_coregene.csv')
    h=pd.read_csv(SRC/'hgnc_complete_set.txt',sep='\t',dtype=str).fillna('')
    current=set(h.symbol);aliases={}
    for _,r in h.iterrows():
        for a in (r.prev_symbol+'|'+r.alias_symbol).split('|'):
            if a:aliases.setdefault(a,set()).add(r.symbol)
    def canonical(g):
        if g in current:return g
        x=aliases.get(g,set());return next(iter(x)) if len(x)==1 else g
    return {'van_den_Brink':{canonical(g) for g in human},'OFlanagan':{canonical(g) for g in of.gene_symbol.dropna()}}
if __name__=='__main__':
    s=sets();tnfa=pd.read_csv(SRC.parent / 'tnfa_genes_msigdbr.csv').iloc[:,0]
    print({k:(len(v),len(set(tnfa)&v)) for k,v in s.items()})
