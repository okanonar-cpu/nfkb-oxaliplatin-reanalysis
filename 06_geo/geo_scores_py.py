"""GEO RELA ULM (log2(x+1) input for GPL570; supplied scale for GSE83129).

Primary TNFA/CMS GSVA scoring is in geo_scores.R; the mean-rank sensitivity
score is computed in geo_statistics.py.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
import decoupler as dc

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / '07_single_cell')]
GEO = ROOT / 'work' / 'geo'
RESULTS = ROOT / 'work' / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

net = pd.read_csv(ROOT / 'data' / 'dorothea_decoupler22_AC.csv')
if 'weight' not in net:
    net['weight'] = net['mor'] / net['confidence'].map({'A': 1, 'B': 2, 'C': 3})
net = net.loc[net.source.eq('RELA'), ['source', 'target', 'weight']]

# CMS templates from the CMScaller package data (Guinney 2015)
import pyreadr  # noqa: F401  (optional; templates read via R below)


def ulm_rela(x):
    """RELA ULM; x linear for GPL570 cohorts -> log2(x+1) input."""
    try:
        res = dc.mt.ulm(x.T, net, min_n=5)
    except TypeError:
        res = dc.mt.ulm(x.T, net, tmin=5)
    s = res[0]['RELA'] if 'RELA' in res[0].columns else res[0].iloc[:, 0]
    return pd.Series(np.asarray(s).ravel(), index=x.columns, name='RELA')


def main():
    for g in ['28702', '69657', '83129']:
        x = pd.read_csv(GEO / f'{g}_expression.csv', index_col=0)
        if g in ('28702', '69657'):
            xu = np.log2(x + 1.0)  # log2(x+1) only for the ULM input
        else:
            xu = x  # supplied scale
        rela = ulm_rela(xu)
        rela.to_csv(GEO / f'{g}_rela.csv')
        print(g, 'RELA ULM done', len(rela))


if __name__ == '__main__':
    main()
