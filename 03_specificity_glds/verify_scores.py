"""Partial Spearman helper used by the GLDS analyses."""
from pathlib import Path
import sys,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from ah_common import corr
def estimate(x,y,covs=()):
    frame=pd.concat([x.rename('x'),y.rename('y')]+[c.rename(f'c{i}') for i,c in enumerate(covs)],axis=1)
    return corr(frame,'x','y',[f'c{i}' for i in range(len(covs))])
