"""Raw GSE132465 tumor-count AUCell and log1p-CPM pseudobulk ssGSEA.

This is a raw-data producer, not a wrapper around published result values.
Sparse streaming and 512-cell AUCell batches avoid a full dense cell matrix.
"""
from pathlib import Path
import gzip, subprocess, time
import numpy as np
import pandas as pd
from scipy import sparse
import decoupler as dc
from anndata import AnnData
from threadpoolctl import threadpool_limits
from singlecell_sheets import annotation,gene_sets,ROOT,RAW,W

def main():
    threadpool_limits(2)
    W.mkdir(exist_ok=True,parents=True)
    a=annotation(); sets=gene_sets(); chunks=[];genes=[];pb=[]
    patients=sorted(a.Patient.unique());codes=pd.Categorical(a.Patient,categories=patients).codes
    start=time.time()
    with gzip.open(RAW/'GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz','rt') as fh:
        names=fh.readline().rstrip().split('\t')[1:]
        positions=pd.Index(names).get_indexer(a.index)
        assert positions.min()>=0
        for line in fh:
            gene,values=line.rstrip().split('\t',1)
            v=np.fromstring(values,sep='\t',dtype=np.float32)[positions]
            genes.append(gene);chunks.append(sparse.csr_matrix(v.reshape(1,-1)))
            pb.append(np.bincount(codes,weights=v,minlength=len(patients)))
    x=sparse.vstack(chunks,format='csc').T.tocsr()
    del chunks
    # AUCell ranking universe: decoupler drops globally empty features, so the
    # effective universe is the genes detected in >=1 tumor cell; n_up = ceil(5% of it).
    import math
    n_genes_matrix=x.shape[1]
    n_genes_detected=int(((x>0).sum(axis=0)>0).sum())
    n_up=math.ceil(0.05*n_genes_detected)
    pd.DataFrame({'parameter':['genes_in_matrix','genes_detected_in_tumor_cells','n_up_top_5_percent'],
                  'value':[n_genes_matrix,n_genes_detected,n_up]}).to_csv(W/'aucell_universe.csv',index=False)
    print('Sparse raw matrix',x.shape,'nonzeros',x.nnz,'seconds',round(time.time()-start,1),flush=True)
    net=pd.DataFrame([(s,g) for s,gs in sets.items() for g in gs],columns=['source','target'])
    net.to_csv(W/'fresh_gene_sets.csv',index=False)
    pd.DataFrame(pb,index=genes,columns=patients).to_csv(W/'pseudobulk_counts.csv')
    sparse.save_npz(W/'fresh_tumor_counts.npz',x)
    pd.Series(genes).to_csv(W/'fresh_genes.csv',index=False,header=False)
    pd.Series(a.index).to_csv(W/'fresh_cells.csv',index=False,header=False)
    adata=AnnData(x,obs=pd.DataFrame(index=a.index),var=pd.DataFrame(index=genes))
    repaired=dc.mt.aucell(adata,net,tmin=0,bsize=512,verbose=True)
    if repaired is not None:adata=repaired
    adata.obsm['score_aucell'].to_csv(W/'aucell_per_cell.csv')
    subprocess.run(['Rscript',str(Path(__file__).with_name('pseudobulk_ssgsea.R'))],cwd=ROOT,check=True)
    print('Raw single-cell scoring complete',round(time.time()-start,1),'seconds')

if __name__=='__main__':main()
