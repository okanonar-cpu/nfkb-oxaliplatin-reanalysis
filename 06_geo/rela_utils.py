"""Shared helpers for the CPTAC RELA analysis."""
import numpy as np
import pandas as pd

ISO2CAN = {"S45": "S45", "S200": "S203", "S202": "S205", "S235": "S238",
           "S334": "S337", "S335": "S338"}

def cliff_delta(x, y):
    nx, ny = len(x), len(y)
    gt = sum((xi > y).sum() for xi in x)
    lt = sum((xi < y).sum() for xi in x)
    return (gt - lt) / (nx * ny)

def partial_spearman(x, y, cov):
    """Rank-transform x, y and covariates; residualize x,y on covariates; Pearson on residuals."""
    import statsmodels.api as sm
    df = pd.concat([x, y, cov], axis=1).dropna().rank()
    df.columns = ["x", "y", *cov.columns]
    if len(df) < 10:
        return np.nan, np.nan, len(df)
    rx = sm.OLS(df.x, sm.add_constant(df[cov.columns.tolist()])).fit().resid
    ry = sm.OLS(df.y, sm.add_constant(df[cov.columns.tolist()])).fit().resid
    from scipy import stats
    r = stats.pearsonr(rx, ry).statistic
    k = np.linalg.matrix_rank(sm.add_constant(df[cov.columns.tolist()]))-1
    dof = len(df)-2-k
    p = 2*stats.t.sf(abs(r)*np.sqrt(dof/(1-r*r)),dof)
    return r, p, len(df)
