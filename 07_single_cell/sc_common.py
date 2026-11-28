from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

from pathlib import Path
import numpy as np, pandas as pd, json, hashlib, re
from scipy import stats
from threadpoolctl import threadpool_limits
threadpool_limits(2)
ROOT=Path(str(ROOT)); OUT=ROOT/'out';OUT.mkdir(exist_ok=True)
SEED=20261030
def norm(s):return re.sub('[^a-z0-9]','',str(s).lower())
def save(df,name):
    df.to_csv(OUT/f'{name}.csv',index=False)
    return df
def bh_fixed(p):
    a=np.asarray(p,float);ok=np.isfinite(a);v=np.where(ok,a,1);order=np.argsort(v)
    q=np.minimum.accumulate((v[order]*len(v)/np.arange(1,len(v)+1))[::-1])[::-1]
    ans=np.empty(len(v));ans[order]=np.minimum(1,q);ans[~ok]=np.nan
    return ans
def adjust(rows):
    d=pd.DataFrame(rows)
    if 'family' in d:
        for f,g in d.groupby(d['family'].fillna('')):
            ii=g.index
            if str(f) not in ('','nan','None'):d.loc[ii,'p_BH']=bh_fixed(d.loc[ii,'p'])
    return d
def ranked_residuals(x,y,c=None):
    a=stats.rankdata(x);b=stats.rankdata(y);n=len(a)
    if c is None or np.asarray(c).size==0:return a,b,0
    c=np.asarray(c)
    if c.ndim==1:c=c[:,None]
    c=stats.rankdata(c,axis=0);X=np.column_stack([np.ones(n),c])
    k=np.linalg.matrix_rank(X)-1
    return a-X@np.linalg.lstsq(X,a,rcond=None)[0],b-X@np.linalg.lstsq(X,b,rcond=None)[0],k
def corr(d,x,y,covs=()):
    z=d[[x,y]+list(covs)].replace([np.inf,-np.inf],np.nan).dropna()
    n=len(z);used=';'.join(map(str,z.index))
    r=dict(n=n,k=0,df=n-2,rho=np.nan,p=np.nan,ci_low=np.nan,ci_high=np.nan,used_lines=used,status='estimable')
    if n<4:r['status']='insufficient n';return r
    a,b,k=ranked_residuals(z[x],z[y],z[list(covs)].values if covs else None)
    r.update(k=k,df=n-2-k)
    if n<=k+3 or np.std(a)<1e-12 or np.std(b)<1e-12:r['status']='constant or insufficient rank';return r
    rho=float(np.corrcoef(a,b)[0,1]);rho=float(np.clip(rho,-1,1))
    p=2*stats.t.sf(abs(rho)*np.sqrt((n-2-k)/max(1-rho*rho,1e-30)),n-2-k)
    lo,hi=np.tanh(np.arctanh(np.clip(rho,-1+1e-15,1-1e-15))+stats.norm.ppf(.975)*np.array([-1,1])/np.sqrt(n-k-3))
    r.update(rho=rho,p=float(p),ci_low=lo,ci_high=hi)
    return r
def vector_cor(a,b):
    a=a-a.mean(axis=-1,keepdims=True);b=b-b.mean(axis=-1,keepdims=True)
    den=np.sqrt(np.sum(a*a,axis=-1)*np.sum(b*b,axis=-1))
    return np.divide(np.sum(a*b,axis=-1),den,out=np.full_like(den,np.nan),where=den>1e-20)
def batch_rho(x,y,c=None):
    a=stats.rankdata(x,axis=1);b=stats.rankdata(y,axis=1)
    r=vector_cor(a,b)
    if c is not None:
        c=stats.rankdata(c,axis=1);ac=vector_cor(a,c);bc=vector_cor(b,c)
        den=np.sqrt((1-ac*ac)*(1-bc*bc))
        r=np.divide(r-ac*bc,den,out=np.full_like(den,np.nan),where=den>1e-15)
    return r
def boot_corr(x,y,c=None,other=None,nboot=10000,seed=SEED):
    x=np.asarray(x,float);y=np.asarray(y,float);c=None if c is None else np.asarray(c,float)
    other=None if other is None else np.asarray(other,float)
    rng=np.random.default_rng(seed);out=[]
    for start in range(0,nboot,500):
        ii=rng.integers(0,len(x),size=(min(500,nboot-start),len(x)))
        v=batch_rho(x[ii],y[ii],None if c is None else c[ii])
        if other is not None:v=v-batch_rho(x[ii],other[ii],None if c is None else c[ii])
        out.append(v)
    out=np.concatenate(out);valid=np.isfinite(out)
    lo,hi=np.nanpercentile(out,[2.5,97.5])
    return dict(bootstrap_low=lo,bootstrap_high=hi,bootstrap_valid=int(valid.sum()),bootstrap_total=nboot),out
def zou(r1,r2,r23,n,k=0):
    se=1/np.sqrt(n-k-3);z=stats.norm.ppf(.975)
    l1,u1=np.tanh(np.arctanh(np.clip(r1,-1+1e-15,1-1e-15))+np.array([-1,1])*z*se)
    l2,u2=np.tanh(np.arctanh(np.clip(r2,-1+1e-15,1-1e-15))+np.array([-1,1])*z*se)
    c=(r23*(1-r1*r1-r2*r2)-.5*r1*r2*(1-r1*r1-r2*r2-r23*r23))/((1-r1*r1)*(1-r2*r2))
    c=np.clip(c,-1,1)
    return r1-r2-np.sqrt(max(0,(r1-l1)**2+(u2-r2)**2-2*c*(r1-l1)*(u2-r2))),r1-r2+np.sqrt(max(0,(u1-r1)**2+(r2-l2)**2-2*c*(u1-r1)*(r2-l2)))
def difference(d,x,y1,y2,covs=()):
    z=d[[x,y1,y2]+list(covs)].dropna()
    a=corr(z,x,y1,covs);b=corr(z,x,y2,covs);c=corr(z,y1,y2,covs)
    diff=a['rho']-b['rho'];bs,v=boot_corr(z[x],z[y1],z[covs[0]] if covs else None,z[y2])
    zl,zh=zou(a['rho'],b['rho'],c['rho'],len(z),a['k'])
    p=(1+np.sum(np.abs(v[np.isfinite(v)]-diff)>=abs(diff)))/(1+np.isfinite(v).sum())
    return dict(n=len(z),k=a['k'],df=a['df'],rho_gdsc=a['rho'],rho_other=b['rho'],rho_between_endpoints=c['rho'],
                rho_difference=diff,p=p,zou_low=zl,zou_high=zh,used_lines=a['used_lines'],**bs)
def cliff_ci(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    def delta(a,b):return (np.sum(a[:,None]>b)-np.sum(a[:,None]<b))/(len(a)*len(b))
    rng=np.random.default_rng(SEED);vals=np.empty(10000)
    for i in range(10000):vals[i]=delta(rng.choice(x,len(x),True),rng.choice(y,len(y),True))
    lo,hi=np.percentile(vals,[2.5,97.5])
    return delta(x,y),lo,hi
def pca(a,transform):
    if transform=='standard':
        z=(a-a.mean())/a.std(ddof=1)
    else:z=a.rank().apply(lambda s:stats.norm.ppf(s/(s.notna().sum()+1)))
    mean=z.mean();zm=z.fillna(mean);z0=z.fillna(0)
    zstd=(z0-z0.mean())/z0.std(ddof=1) if transform=='rank' else (zm-zm.mean())/zm.std(ddof=1)
    use=z0 if transform=='rank' else zm
    _,s,vt=np.linalg.svd(zstd.values,full_matrices=False)
    score=use.values@vt[0]
    if np.corrcoef(score,use.mean(axis=1))[0,1]<0:score=-score
    median=use.median(axis=1)
    diag=dict(n_lines=len(a),n_drugs=a.shape[1],pc1_variance=s[0]**2/np.sum(s*s),pc1_pc2_ratio=s[0]**2/s[1]**2,
              maximum_observed_transform_mean=float(mean.abs().max()),maximum_imputation_difference=float(np.max(np.abs(zm.values-z0.values))))
    alt=(zm-zm.mean())/zm.std(ddof=1);_,_,vta=np.linalg.svd(alt.values,full_matrices=False)
    sa=zm.values@vta[0]
    if np.corrcoef(sa,zm.mean(axis=1))[0,1]<0:sa=-sa
    diag['score_mean_vs_zero_rho']=stats.spearmanr(score,sa).statistic
    diag['maximum_score_difference']=float(np.max(np.abs(score-sa)))
    return pd.Series(score,index=a.index),median,diag,pd.Series(sa,index=a.index)
