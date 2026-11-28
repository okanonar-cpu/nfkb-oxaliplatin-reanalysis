from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

from ah_common import *
import math, subprocess, time

def pearson_intervals():
    ss=pd.read_csv(OUT/'sc_ssgsea.csv')
    score=ss[ss.signature.eq('original')].set_index('sample').score
    d=pd.read_csv(OUT/'F_statistics.csv')
    for i,r in d[d.analysis.eq('F3 counterfactual')].iterrows():
        a=score[score.index.str.startswith(r.arm+'::real::')].to_numpy()
        b=score[score.index.str.startswith(r.arm+'::'+r.counterfactual+'::')].to_numpy()
        ii=np.random.default_rng(SEED).integers(len(a),size=(10000,len(a)))
        v=vector_cor(a[ii],b[ii])
        lo,hi=np.nanpercentile(v,[2.5,97.5])
        d.loc[i,'pearson_bootstrap_low']=lo
        d.loc[i,'pearson_bootstrap_high']=hi
        d.loc[i,'OLS_R_squared_bootstrap_low']=np.nanpercentile(v*v,2.5)
        d.loc[i,'OLS_R_squared_bootstrap_high']=np.nanpercentile(v*v,97.5)
    d=d.rename(columns={'rho_gdsc':'rho_pb_non_epithelial','rho_other':'rho_pb_epithelial'})
    save(d,'F_statistics')
    return d[d.analysis.eq('F3 counterfactual')].drop(columns='used_lines')

def shapley():
    t=time.perf_counter()
    rows=[];checks=[];contributions=[]
    for arm in ['complete22','imputed23']:
        z=np.load(OUT/f'F3_{arm}_components.npz')
        actual=z['proportions'][:,:,None]*z['profiles']
        reference=z['mean_proportions'][:,None]*z['mean_profile']
        n,T,G=actual.shape
        # One subset at a time; ~0.4 GB expression plus R copy on 32 GB worker.
        allmix=np.empty((n*2**T,G),dtype=np.float64)
        for mask in range(2**T):
            use=np.array([(mask>>j)&1 for j in range(T)],bool)
            allmix[mask*n:(mask+1)*n]=actual[:,use].sum(axis=1)+reference[~use].sum(axis=0)
        path=OUT/'shapley_expression.csv'
        pd.DataFrame(allmix.T,index=z['genes']).to_csv(path)
        del allmix
        script=r'''
        .libPaths(c("rlib", .libPaths()))
        suppressMessages(library(GSVA))
        stopifnot(as.character(packageVersion("GSVA"))=="2.0.0")
        r<-"."
        m<-as.matrix(read.csv(file.path(r,"work/out/shapley_expression.csv"),row.names=1,check.names=FALSE))
        g<-readLines(file.path(r,"inputs/msigdb_tnfa_genes.txt"))
        s<-gsva(ssgseaParam(m,list(TNFA=g),alpha=.25),verbose=FALSE)
        write.csv(data.frame(score=as.numeric(s)),file.path(r,"work/out/shapley_scores.csv"),row.names=FALSE)
        '''
        (ROOT/'score_shapley.R').write_text(script)
        run=subprocess.run(['Rscript',str(ROOT/'score_shapley.R')],capture_output=True,text=True)
        (OUT/f'F3_{arm}_shapley.log').write_text(run.stdout+run.stderr)
        run.check_returncode()
        v=pd.read_csv(OUT/'shapley_scores.csv').score.to_numpy().reshape(2**T,n)
        phi=np.zeros((n,T))
        for j in range(T):
            for mask in range(2**T):
                if (mask>>j)&1:continue
                k=mask.bit_count()
                w=math.factorial(k)*math.factorial(T-k-1)/math.factorial(T)
                phi[:,j]+=w*(v[mask|(1<<j)]-v[mask])
        err=np.max(np.abs(phi.sum(axis=1)-(v[-1]-v[0])))
        shares=np.array([np.cov(phi[:,j],v[-1],ddof=1)[0,1]/np.var(v[-1],ddof=1) for j in range(T)])
        assert err<1e-10 and abs(shares.sum()-1)<1e-10
        for j,ct in enumerate(z['types']):
            rows.append(dict(analysis='F3 exact Shapley',arm=arm,cell_type=ct,n=n,n_subsets=2**T,
                             covariance_variance_share=shares[j],mean_contribution=phi[:,j].mean(),
                             sd_contribution=phi[:,j].std(ddof=1),used_patients=';'.join(z['patients']),
                             interpretation='covariance and interaction allocation; not causal fraction'))
        for i,p in enumerate(z['patients']):
            for j,ct in enumerate(z['types']):
                contributions.append(dict(arm=arm,patient=p,cell_type=ct,contribution=phi[i,j],
                                          real_score=v[-1,i],reference_score=v[0,i]))
        checks.append(dict(arm=arm,additivity_max_error=err,shares_sum=shares.sum(),reference_range=np.ptp(v[0]),seconds=time.perf_counter()-t))
        print(arm,shares,checks[-1],flush=True)
        path.unlink()
    save(pd.DataFrame(rows),'F3_shapley')
    save(pd.DataFrame(contributions),'F3_shapley_patient_values')
    save(pd.DataFrame(checks),'F3_shapley_checks')
    return pd.DataFrame(rows)
