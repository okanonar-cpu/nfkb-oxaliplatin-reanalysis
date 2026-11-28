from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

from ah_common import *
import gzip,time,resource,subprocess,gc
from scipy import sparse
I=ROOT/'inputs'
def build_counts():
    t=time.perf_counter()
    ann=pd.read_csv(I/'GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz',sep='\t')
    tum=ann[ann.Class.eq('Tumor')].set_index('Index')
    def major(r):
        if r.Cell_type=='Epithelial cells':return 'Epithelial (tumor)'
        if r.Cell_type=='T cells':return 'T/NK'
        if r.Cell_type in ['Myeloids','Mast cells']:return 'Myeloid/Mast'
        if r.Cell_type=='B cells':return 'B/Plasma'
        if r.Cell_type=='Stromal cells':return 'Endothelial' if 'EC' in r.Cell_subtype else 'Fibroblasts/mesenchymal'
        raise ValueError(r.Cell_type)
    tum['major']=tum.apply(major,axis=1)
    blocks=[];genes=[];data=[];indices=[];indptr=[0];block_rows=0
    with gzip.open(I/'GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz','rt') as f:
        cells=f.readline().rstrip().split('\t')[1:]
        keep=np.flatnonzero(pd.Index(cells).isin(tum.index))
        cells=np.array(cells)[keep];tum=tum.loc[cells]
        assert len(tum)==47285 and tum.Patient.nunique()==23
        for j,line in enumerate(f):
            g,v=line.rstrip().split('\t',1);v=np.fromstring(v,sep='\t',dtype=np.int32)
            assert len(v)==len(ann)
            v=v[keep];nz=np.flatnonzero(v)
            genes.append(g);data.append(v[nz]);indices.append(nz.astype(np.int32));indptr.append(indptr[-1]+len(nz));block_rows+=1
            if block_rows==512:
                blocks.append(sparse.csr_matrix((np.concatenate(data),np.concatenate(indices),np.array(indptr)),shape=(block_rows,len(cells))))
                data=[];indices=[];indptr=[0];block_rows=0
        if block_rows:blocks.append(sparse.csr_matrix((np.concatenate(data),np.concatenate(indices),np.array(indptr)),shape=(block_rows,len(cells))))
    mat=sparse.vstack(blocks,format='csr');del blocks,data,indices;gc.collect()
    X=mat.T.tocsr();del mat;gc.collect()
    genes=np.array(genes);assert len(set(genes))==len(genes)
    sparse.save_npz(OUT/'sc_counts.npz',X,compressed=True)
    np.save(OUT/'sc_genes.npy',genes);tum.to_csv(OUT/'sc_tumour_annotation.csv')
    return build_profiles(X,genes,tum,time.perf_counter()-t)
def build_profiles(X=None,genes=None,tum=None,ingestion_seconds=0):
    t=time.perf_counter()
    if X is None:
        X=sparse.load_npz(OUT/'sc_counts.npz')
        genes=np.load(OUT/'sc_genes.npy')
        tum=pd.read_csv(OUT/'sc_tumour_annotation.csv',index_col=0)
    pats=sorted(tum.Patient.unique());types=sorted(tum.major.unique())
    groups=pd.Categorical(tum.Patient,categories=pats).codes.astype(np.int32)*len(types)+pd.Categorical(tum.major,categories=types).codes.astype(np.int32)
    grouping=sparse.csr_matrix((np.ones(len(tum)),(groups,np.arange(len(tum)))),shape=(len(pats)*len(types),len(tum)))
    sums=(grouping@X).toarray().reshape(len(pats),len(types),-1)
    counts=np.bincount(groups,minlength=len(pats)*len(types)).reshape(len(pats),len(types))
    np.savez(OUT/'sc_profiles.npz',sums=sums,ncells=counts,patients=np.array(pats),types=np.array(types),genes=genes)
    info=dict(shape=X.shape,nnz=X.nnz,patients=pats,types=types,counts=tum.major.value_counts().to_dict(),
              missing_pairs=[f'{pats[i]}:{types[j]}' for i,j in zip(*np.where(counts==0))],
              seconds=ingestion_seconds+time.perf_counter()-t,peak_rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
    (OUT/'sc_ingestion.json').write_text(json.dumps(info,indent=2));print(info)
    return info
def aucell():
    import decoupler as dc
    assert dc.__version__=='2.2.0'
    t=time.perf_counter();X=sparse.load_npz(OUT/'sc_counts.npz');genes=np.load(OUT/'sc_genes.npy')
    tum=pd.read_csv(OUT/'sc_tumour_annotation.csv',index_col=0)
    gmap=pd.read_csv(I/'signature_gene_mapping.csv')
    tnfa=(I/'msigdb_tnfa_genes.txt').read_text().split()
    sets={'original':tnfa,'van_den_Brink_removed':gmap.loc[~gmap.van_den_Brink_remove,'signature_gene'].tolist(),
          'OFlanagan_removed':gmap.loc[~gmap.OFlanagan_remove,'signature_gene'].tolist()}
    # Match the monolithic default empty=True universe once, globally; never
    # re-filter zero genes separately in each cell batch.
    detected=np.asarray(X.sum(axis=0)).ravel()>0;X=X[:,detected].tocsr();genes=genes[detected]
    net=pd.DataFrame([(k,g) for k,gs in sets.items() for g in gs],columns=['source','target'])
    cells=tum.index.to_numpy().astype(str)
    test=X[:32].toarray()
    full=dc.mt.aucell([test,cells[:32],genes],net,tmin=0,empty=False,verbose=False)[0]
    pieces=pd.concat([dc.mt.aucell([test[a:b],cells[a:b],genes],net,tmin=0,empty=False,verbose=False)[0] for a,b in [(0,16),(16,32)]])
    assert np.allclose(full.values,pieces.loc[full.index,full.columns].values,rtol=0,atol=1e-12)
    # Background/tie seed stability also checked against one signature alone.
    alone=dc.mt.aucell([test,cells[:32],genes],net[net.source.eq('original')],tmin=0,empty=False,verbose=False)[0]
    assert np.allclose(full.original,alone.original,rtol=0,atol=1e-12)
    results=[]
    pilot=time.perf_counter()
    for a in range(0,len(tum),2000):
        b=min(a+2000,len(tum))
        es=dc.mt.aucell([X[a:b].toarray(),cells[a:b],genes],net,tmin=0,empty=False,verbose=False)[0]
        results.append(es)
        if a==0:print('AUCell pilot cells',b,'seconds',time.perf_counter()-pilot,'estimated_minutes',(time.perf_counter()-pilot)*len(tum)/b/60,flush=True)
    es=pd.concat(results).reindex(tum.index);es.to_csv(OUT/'sc_aucell.csv')
    # Global count share and patient-level type summaries.
    profiles=np.load(OUT/'sc_profiles.npz');sums=profiles['sums'];gall=profiles['genes'];types=profiles['types']
    totals=sums.sum(axis=(0,1));rows=[]
    for key,gs in sets.items():
        ix=np.isin(gall,gs);total=sums[:,:,ix].sum()
        for ct in types:
            jj=list(types).index(ct);mask=tum.major.eq(ct);v=es.loc[mask,key]
            pats=es.loc[mask,key].groupby(tum.loc[mask,'Patient']).mean()
            rows.append(dict(analysis='F2 cell-type summary',signature=key,cell_type=ct,n_cells=int(mask.sum()),n_patients=len(pats),
                             mean_aucell=v.mean(),median_aucell=v.median(),sd_aucell=v.std(),
                             patient_mean_aucell=pats.mean(),patient_sd_aucell=pats.std(),cell_fraction=mask.mean(),
                             signature_count_share=sums[:,jj,ix].sum()/total,signature_umi_total=int(sums[:,jj,ix].sum()),
                             signature_input_genes=len(gs),signature_observed_genes=int(ix.sum()),used_patients=';'.join(pats.index)))
    save(pd.DataFrame(rows),'F_type_summaries')
    info={'decoupler':dc.__version__,'unfiltered_genes':int(len(gall)),'globally_nonzero_genes':len(genes),
          'batch_invariance_maximum_abs_difference':float(np.max(np.abs(full.values-pieces.loc[full.index,full.columns].values))),
          'seconds':time.perf_counter()-t,'peak_rss_MiB':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}
    (OUT/'sc_aucell_info.json').write_text(json.dumps(info,indent=2));print(info)
    return info
def write_sc_mixtures():
    z=np.load(OUT/'sc_profiles.npz');sums=z['sums'];nc=z['ncells'];pats=z['patients'];types=z['types'];genes=z['genes']
    observed=sums.sum(axis=1)
    cols=[f'observed::{p}' for p in pats];arrays=[observed]
    metadata=[];maxerr=0
    for arm,mask in [('complete22',(nc>0).all(axis=1)),('imputed23',np.ones(len(pats),bool))]:
        s=sums[mask];n=nc[mask];ps=pats[mask];props=n/n.sum(axis=1,keepdims=True)
        profiles=np.divide(s,n[:,:,None],out=np.full(s.shape,np.nan),where=n[:,:,None]>0)
        avg=np.nanmean(profiles,axis=0)
        if arm=='imputed23':
            for i,j in zip(*np.where(n==0)):profiles[i,j]=avg[j]
        assert np.isfinite(profiles).all()
        avg=profiles.mean(axis=0);avgp=props.mean(axis=0)
        real=np.einsum('pt,ptg->pg',props,profiles)
        maxerr=max(maxerr,float(np.max(np.abs(real-s.sum(axis=1)/n.sum(axis=1)[:,None]))))
        cf1=props@avg;cf2=np.einsum('t,ptg->pg',avgp,profiles)
        for name,a in [('real',real),('composition',cf1),('expression',cf2)]:
            arrays.append(a);cols.extend(f'{arm}::{name}::{p}' for p in ps)
        np.savez(OUT/f'F3_{arm}_components.npz',profiles=profiles,proportions=props,mean_profile=avg,mean_proportions=avgp,patients=ps,types=types,genes=genes)
        metadata.append(dict(arm=arm,n=len(ps),patients=';'.join(ps),imputed_pair='SMC21:Endothelial' if arm=='imputed23' else 'none'))
    assert maxerr<1e-9
    matrix=np.concatenate(arrays,axis=0).T
    pd.DataFrame(matrix,index=genes,columns=cols).to_csv(OUT/'sc_mixture_expression.csv')
    (OUT/'sc_mixture_info.json').write_text(json.dumps({'arms':metadata,'reconstruction_max_absolute_error':maxerr},indent=2))
    print('Mixture matrix',matrix.shape,'reconstruction error',maxerr)
def score_sc_R():
    script=r'''
    .libPaths(c("rlib", .libPaths()))
    suppressMessages(library(GSVA))
    stopifnot(as.character(packageVersion("GSVA"))=="2.0.0")
    r <- "."
    tnfa <- readLines(file.path(r,"inputs/msigdb_tnfa_genes.txt"))
    gm <- read.csv(file.path(r,"inputs/signature_gene_mapping.csv"),check.names=FALSE)
    gm$van_den_Brink_remove <- tolower(as.character(gm$van_den_Brink_remove))=="true"
    gm$OFlanagan_remove <- tolower(as.character(gm$OFlanagan_remove))=="true"
    sets <- list(original=tnfa,van_den_Brink_removed=gm$signature_gene[!gm$van_den_Brink_remove],
                 OFlanagan_removed=gm$signature_gene[!gm$OFlanagan_remove])
    m <- as.matrix(read.csv(file.path(r,"work/out/sc_mixture_expression.csv"),row.names=1,check.names=FALSE))
    # F2 baseline: normalization over the 23 observed samples.
    # F3 real/counterfactual samples share a separate common scoring scale.
    obs <- m[,grepl("^observed::",colnames(m)),drop=FALSE]
    score <- lapply(names(sets),function(nm) {
      sc <- gsva(ssgseaParam(obs,list(TNFA=sets[[nm]]),alpha=.25),verbose=FALSE)
      data.frame(sample=colnames(sc),signature=nm,score=as.numeric(sc[1,]),check.names=FALSE)
    })
    sc <- gsva(ssgseaParam(m,list(TNFA=tnfa),alpha=.25),verbose=FALSE)
    ix <- !grepl("^observed::",colnames(sc))
    score[[length(score)+1]] <- data.frame(sample=colnames(sc)[ix],signature="original",score=as.numeric(sc[1,ix]),check.names=FALSE)
    write.csv(do.call(rbind,score),file.path(r,"work/out/sc_ssgsea.csv"),row.names=FALSE)
    '''
    (ROOT/'score_sc.R').write_text(script)
    r=subprocess.run(['Rscript',str(ROOT/'score_sc.R')],text=True,capture_output=True)
    (OUT/'sc_GSVA.log').write_text(r.stdout+r.stderr);r.check_returncode()
    print('Single-cell pseudobulk/counterfactual GSVA completed')
def F_statistics():
    tum=pd.read_csv(OUT/'sc_tumour_annotation.csv',index_col=0);es=pd.read_csv(OUT/'sc_aucell.csv',index_col=0)
    ss=pd.read_csv(OUT/'sc_ssgsea.csv');rows=[]
    frac=1-tum.major.eq('Epithelial (tumor)').groupby(tum.Patient).mean()
    for sig,q in ss.groupby('signature'):
        pb=q[q['sample'].str.startswith('observed::')].copy();pb['patient']=pb['sample'].str.split('::').str[-1];pb=pb.set_index('patient').score
        ep=es.loc[tum.major.eq('Epithelial (tumor)'),sig].groupby(tum.loc[tum.major.eq('Epithelial (tumor)'),'Patient']).mean()
        d=pd.concat([pb.rename('pb'),ep.rename('ep'),frac.rename('non_epithelial')],axis=1)
        save(d.reset_index(),'F_patient_values_'+sig)
        for x,y in [('pb','non_epithelial'),('pb','ep'),('ep','non_epithelial')]:
            z=corr(d,x,y)
            if sig=='original' and (x,y)==('pb','ep'):
                bs,_=boot_corr(d[x].values,d[y].values);z.update(bs)
            rows.append(dict(analysis='F2 F4 patient correlation',signature=sig,comparison=x+' versus '+y,family='F2:'+sig,**z))
        dd=difference(d,'pb','non_epithelial','ep')
        # Generic names above denote first minus second, not screen identity.
        rows.append(dict(analysis='F5 dependent correlation difference',signature=sig,comparison='pb_non_epithelial minus pb_epithelial',family='F5',**dd))
    orig=ss[ss.signature.eq('original')].set_index('sample').score
    for arm in ['complete22','imputed23']:
        real=orig[orig.index.str.startswith(arm+'::real::')].copy();real.index=real.index.str.split('::').str[-1]
        for kind in ['composition','expression']:
            alt=orig[orig.index.str.startswith(arm+'::'+kind+'::')].copy();alt.index=alt.index.str.split('::').str[-1]
            d=pd.concat([real.rename('real'),alt.rename('cf')],axis=1)
            z=corr(d,'real','cf');bs,_=boot_corr(d.real.values,d.cf.values)
            pear=stats.pearsonr(d.real,d.cf)
            rows.append(dict(analysis='F3 counterfactual',arm=arm,counterfactual=kind,signature='original',pearson_r=pear.statistic,
                             OLS_R_squared=pear.statistic**2,imputation='SMC21 endothelial cohort mean' if arm=='imputed23' else 'none',
                             bootstrap_note='conditional on computed cohort reference',**z,**bs))
    save(adjust(rows),'F_statistics');print(pd.DataFrame(rows).drop(columns=['used_lines'],errors='ignore').to_string(index=False))
    return pd.DataFrame(rows)
def E_analysis():
    t=time.perf_counter()
    script=r'''
    .libPaths(c("rlib", .libPaths()))
    suppressMessages(library(GSVA))
    stopifnot(as.character(packageVersion("GSVA"))=="2.0.0")
    r <- "."
    e <- as.matrix(read.csv(file.path(r,"inputs/OmicsExpression.csv"),row.names=1,check.names=FALSE))
    colnames(e)<-sub(" \\(.*$","",colnames(e))
    stopifnot(!anyDuplicated(colnames(e)))
    gs<-dget(file.path(r,"inputs/genesets_py.R"))
    score<-gsva(ssgseaParam(t(e),gs,alpha=.25),verbose=FALSE)
    write.csv(t(score),file.path(r,"work/out/E_all_expression_gsva.csv"))
    '''
    (ROOT/'score_E.R').write_text(script)
    run=subprocess.run(['Rscript',str(ROOT/'score_E.R')],capture_output=True,text=True)
    (OUT/'E_GSVA.log').write_text(run.stdout+run.stderr);run.check_returncode()
    sc=pd.read_csv(OUT/'E_all_expression_gsva.csv',index_col=0)
    meta=pd.read_csv(RAW/'Model.csv').set_index('ModelID');d=meta[['OncotreeLineage','StrippedCellLineName']].copy()
    rppa=pd.read_csv(RAW/'CCLE_RPPA_20180123.csv',index_col=0)
    antibody=[c for c in rppa if 'p65' in c.lower() and 's536' in c.lower()]
    assert len(antibody)==1
    vals={}
    for c,v in rppa[antibody[0]].items():vals.setdefault(norm(c.split('_')[0]),[]).append(v)
    ambiguous={k for k,v in vals.items() if len(v)>1}
    d['RPPA']=[np.mean(vals[norm(x)]) if norm(x) in vals and norm(x) not in ambiguous else np.nan for x in d.StrippedCellLineName]
    d['TNFA']=sc.TNFA_NFKB
    # Produced in this same run by regulons_assoc.py across all 1,673 profiles.
    activity=pd.read_csv(ROOT/'work/dorothea_all1673.csv',index_col=0)
    assert len(activity)==1673 and activity.index.equals(sc.index)
    d['RELA_ULM']=activity.RELA
    h=pd.read_csv(RAW/'CRISPRGeneEffect.csv',nrows=0).columns;col=next(c for c in h if c.startswith('RELA ('))
    d['RELA_CRISPR']=pd.read_csv(RAW/'CRISPRGeneEffect.csv',usecols=[h[0],col],index_col=0)[col]
    prot=pd.read_csv(RAW/'protein_quant_current_normalized.csv.gz',low_memory=False)
    cols=[c for c in prot if '_TenPx' in c and c not in ['SW948_LARGE_INTESTINE_TenPx18','HCT15_LARGE_INTESTINE_TenPx30']]
    for gene in ['NFKBIA','TNFAIP3']:
        q=prot[prot.Gene_Symbol.eq(gene)]
        if q.empty:d[gene]=np.nan;continue
        v=q[cols].mean(axis=0);keys={}
        for c,val in v.items():keys[norm(c.split('_')[0])]=val
        d[gene]=[keys.get(norm(x),np.nan) for x in d.StrippedCellLineName]
    # E explicitly requires expression+RPPA, including protein/dependency pairs.
    d=d.reindex(sc.index)
    dum=pd.get_dummies(d.OncotreeLineage,prefix='lineage',drop_first=True,dtype=float)
    dum.loc[d.OncotreeLineage.isna(),:]=np.nan
    d=d.join(dum)
    rows=[]
    for rd in ['TNFA','RELA_ULM','NFKBIA','TNFAIP3','RELA_CRISPR']:
        for adj,cv in [('marginal',[]),('OncotreeLineage',list(dum.columns))]:
            rows.append(dict(analysis='E RPPA positive control',readout=rd,adjustment=adj,expected_direction=-1 if rd=='RELA_CRISPR' else 1,
                             family='E10',**corr(d,'RPPA',rd,cv)))
    result=adjust(rows);result['expected_direction_observed']=result.rho*result.expected_direction>0
    result['decision_positive']=(result.adjustment.eq('OncotreeLineage')&result.expected_direction_observed&result.p_BH.lt(.05))
    save(result,'E_statistics');save(d.reset_index(),'E_sample_values')
    info=dict(expression_lines=len(sc),rppa_matched=int(d.RPPA.notna().sum()),antibody=antibody[0],
              ambiguous_rppa_keys=sorted(ambiguous),decision='measurement informative' if result.decision_positive.any() else 'not shown informative',
              seconds=time.perf_counter()-t)
    (OUT/'E_summary.json').write_text(json.dumps(info,indent=2));print(info);print(result.drop(columns='used_lines').to_string(index=False))
    return result
