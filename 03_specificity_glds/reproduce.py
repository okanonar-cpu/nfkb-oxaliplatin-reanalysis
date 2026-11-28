"""Pure GLDS transformations. No workbook or stored-result inputs."""
import numpy as np,pandas as pd
from scipy import stats

def scores(a,transform):
    if transform=='standard':
        z=(a-a.mean())/a.std(ddof=1)
        z=z.fillna(z.mean())
    else:
        ranks=a.rank(method='average')
        z=pd.DataFrame(stats.norm.ppf(ranks.divide(ranks.notna().sum()+1)),
                       index=a.index,columns=a.columns).fillna(0)
    standardized=(z-z.mean())/z.std(ddof=1)
    assert np.isfinite(standardized.to_numpy()).all()
    _,singular,vt=np.linalg.svd(standardized.to_numpy(),full_matrices=False)
    pc=z.to_numpy()@vt[0]
    if np.corrcoef(pc,z.mean(axis=1))[0,1]<0: pc=-pc
    return (pd.Series(pc,index=a.index),z.median(axis=1),
            float(singular[0]**2/np.sum(singular**2)),float(singular[0]**2/singular[1]**2))
