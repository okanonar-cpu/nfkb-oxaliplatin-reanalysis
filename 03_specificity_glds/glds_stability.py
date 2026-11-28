"""Full-refit line bootstrap and eligible-compound split-half stability."""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RAW = ROOT / 'data' / 'raw'
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'

from pathlib import Path
import argparse, json, shutil, time, warnings
import numpy as np
import pandas as pd
from scipy import linalg, stats
from threadpoolctl import threadpool_limits
from analyse import ROOT, DEFS, frozen
from reproduce import scores

SEED=20261030
CHECKPOINT=Path(str(OUT / "glds_definitions"))

def fit(a,transform):
    """Same correlation-PCA loadings/score projection as the verified pipeline.

    Compute the top right singular vector via the small line-by-line Gram
    matrix. This avoids diagonalizing a compound-by-compound matrix.
    """
    a=pd.DataFrame(a)
    if transform=='standard':
        sd=a.std(ddof=1)
        z=(a-a.mean())/sd
        bad=(sd.eq(0)|sd.isna())
        z.loc[:,bad]=0
        z=z.fillna(z.mean()).fillna(0)
    else:
        ranks=a.rank(method='average')
        z=pd.DataFrame(stats.norm.ppf(ranks.divide(ranks.notna().sum()+1)),
                       index=a.index,columns=a.columns).fillna(0)
    means=z.mean();sd=z.std(ddof=1)
    active=sd.gt(0)&sd.notna()
    zero=int((~active).sum())
    median=z.median(axis=1).to_numpy()
    if active.sum()==0:
        return dict(pc=np.full(len(a),np.nan),median=median,zero_columns=zero,
                    variance=np.nan,ratio=np.nan)
    zs=((z.loc[:,active]-means[active])/sd[active]).to_numpy()
    vals,u=linalg.eigh(zs@zs.T,subset_by_index=[len(zs)-2,len(zs)-1],
                       check_finite=False,driver='evr')
    loading=zs.T@u[:,-1]/np.sqrt(max(vals[-1],np.finfo(float).tiny))
    pc=z.loc[:,active].to_numpy()@loading
    if np.corrcoef(pc,z.mean(axis=1))[0,1]<0:
        pc=-pc
    return dict(pc=pc,median=median,zero_columns=zero,
                variance=float(vals[-1]/np.sum(zs*zs)),
                ratio=float(vals[-1]/vals[-2]) if vals[-2]>0 else np.inf)

def rho(a,b):
    x=stats.rankdata(a,method='average');y=stats.rankdata(b,method='average')
    if not np.isfinite(x).all() or not np.isfinite(y).all() or x.std()==0 or y.std()==0:
        return np.nan
    return float(np.corrcoef(x,y)[0,1])

def quant(x):
    x=np.asarray(x,float)
    valid=x[np.isfinite(x)]
    if not len(valid):
        return dict(median=np.nan,p025=np.nan,p975=np.nan,valid=0)
    lo,med,hi=np.percentile(valid,[2.5,50,97.5],method='linear')
    return dict(median=float(med),p025=float(lo),p975=float(hi),valid=int(len(valid)))

def one_family(family,a,nrep,pilot=False):
    transform='standard' if family.startswith('GDSC2') else 'rank'
    # resampling uses a fixed (sorted) line and compound order so that results do not depend on upstream row order
    a=a.sort_index(axis=0).sort_index(axis=1)
    start=time.perf_counter()
    original_pc,original_median,pv,ratio=scores(a,transform)
    baseline=fit(a,transform)
    np.testing.assert_allclose(baseline['pc'],original_pc,atol=1e-10,rtol=1e-12)
    np.testing.assert_allclose(baseline['median'],original_median,atol=0,rtol=0)
    assert rho(baseline['pc'],original_pc)>1-1e-14
    assert abs(baseline['variance']-pv)<1e-12 and abs(baseline['ratio']-ratio)<1e-12
    n,m=a.shape
    raw=a.to_numpy()
    orig={'PCA':original_pc.to_numpy(),'Median':original_median.to_numpy()}
    boot={k:np.full(nrep,np.nan) for k in orig}
    half={k:np.full(nrep,np.nan) for k in orig}
    unique=np.empty(nrep,int);zero=np.zeros(nrep,int);flips=np.zeros(nrep,bool)
    half_zero=np.zeros((nrep,2),int)
    rng=np.random.default_rng(SEED)
    for i in range(nrep):
        ii=rng.integers(0,n,size=n)
        unique[i]=len(np.unique(ii))
        f=fit(raw[ii,:],transform);zero[i]=f['zero_columns']
        if pilot and i<3 and f['zero_columns']==0:
            pc_s,med_s,_,_=scores(pd.DataFrame(raw[ii,:]),transform)
            np.testing.assert_allclose(f['pc'],pc_s,atol=1e-10,rtol=1e-12)
            np.testing.assert_allclose(f['median'],med_s,atol=0,rtol=0)
        r=rho(f['pc'],orig['PCA'][ii])
        flips[i]=np.isfinite(r) and r<0
        boot['PCA'][i]=abs(r)
        boot['Median'][i]=rho(f['median'],orig['Median'][ii])
    rng=np.random.default_rng(SEED)
    for i in range(nrep):
        perm=rng.permutation(m);left=perm[:m//2];right=perm[m//2:]
        f1=fit(raw[:,left],transform);f2=fit(raw[:,right],transform)
        half_zero[i]=[f1['zero_columns'],f2['zero_columns']]
        if pilot and i<2 and sum(half_zero[i])==0:
            for sub,f in [(raw[:,left],f1),(raw[:,right],f2)]:
                pc_s,med_s,_,_=scores(pd.DataFrame(sub),transform)
                np.testing.assert_allclose(f['pc'],pc_s,atol=1e-10,rtol=1e-12)
                np.testing.assert_allclose(f['median'],med_s,atol=0,rtol=0)
        half['PCA'][i]=rho(f1['pc'],f2['pc'])
        half['Median'][i]=rho(f1['median'],f2['median'])
    unq=quant(unique)
    rows=[]
    for screen,definition,fam,method in DEFS:
        if fam!=family:continue
        b=quant(boot[method]);h=quant(half[method])
        rows.append(dict(screen=screen,definition=definition,n_used_lines=n,
            eligible_compounds=m,seed=SEED,bootstrap_requested=nrep,
            bootstrap_valid=b['valid'],bootstrap_rho_median=b['median'],
            bootstrap_rho_p025=b['p025'],bootstrap_rho_p975=b['p975'],
            bootstrap_pca_sign_alignments=int(flips.sum()) if method=='PCA' else 0,
            distinct_bootstrap_lines_median=unq['median'],distinct_bootstrap_lines_p025=unq['p025'],
            distinct_bootstrap_lines_p975=unq['p975'],
            bootstrap_resamples_with_zero_columns=int((zero>0).sum()),
            bootstrap_zero_columns_max=int(zero.max()),
            split_requested=nrep,split_valid=h['valid'],half_1_compounds=m//2,
            half_2_compounds=m-m//2,split_rho_median=h['median'],
            split_rho_p025=h['p025'],split_rho_p975=h['p975'],
            spearman_brown_of_median=float(2*h['median']/(1+h['median'])) if h['median']!=-1 else None,
            split_fits_with_zero_columns=int((half_zero>0).sum())))
    receipt=dict(matrix=family,replicates=nrep,elapsed_seconds=time.perf_counter()-start,
                 original_variance=pv,original_eigenvalue_ratio=ratio,summary=rows)
    if not pilot:
        name=family.replace(' ','_')
        np.savez_compressed(ROOT/f'stability_{name}_replicates.npz',
            bootstrap_PCA=boot['PCA'],bootstrap_Median=boot['Median'],
            split_PCA=half['PCA'],split_Median=half['Median'],
            unique_lines=unique,zero_columns=zero,sign_alignments=flips,half_zero_columns=half_zero)
        (ROOT/f'stability_{name}.json').write_text(json.dumps(receipt,indent=2))
        CHECKPOINT.mkdir(exist_ok=True)
        for p in [ROOT/f'stability_{name}.json',ROOT/f'stability_{name}_replicates.npz']:
            shutil.copyfile(p,CHECKPOINT/p.name)
    return receipt

def run(nrep=2000,pilot=False):
    _,matrices=frozen()
    result=[]
    with threadpool_limits(limits=1):
        for family,a in matrices.items():
            r=one_family(family,a,nrep,pilot)
            result.append(r)
            print(f"{family}: {nrep} bootstrap + {nrep} splits, {r['elapsed_seconds']:.2f} s",flush=True)
    total=dict(seed=SEED,replicates_per_matrix=nrep,matrices=result,
               summaries=[row for r in result for row in r['summary']],
               elapsed_seconds=sum(r['elapsed_seconds'] for r in result),pilot=pilot)
    (ROOT/('stability_pilot.json' if pilot else 'stability.json')).write_text(json.dumps(total,indent=2))
    if not pilot:
        shutil.copyfile(ROOT/'stability.json',CHECKPOINT/'stability.json')
    return total

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true')
    p.add_argument('--replicates',type=int,default=2000);a=p.parse_args()
    result=run(a.replicates,a.pilot)
    print(pd.DataFrame(result['summaries']).to_string(index=False))
