"""Mean within-sample rank of a gene set: a method-independent sensitivity score.

Genes are ranked within each sample (lowest expression = rank 1). The score is
the maximum minus the minimum of a running sum in which each set gene adds its
rank divided by the number of set genes and each other gene subtracts
1 / (number of other genes). This equals the mean rank of the set genes to
within one rank unit. It is used only to check the primary GSVA ssGSEA scores
(sheet MeanRank_sensitivity) and is not an ssGSEA implementation.
"""
import numpy as np, pandas as pd


def mean_rank_score(expr_genes_by_sample, gene_sets):
    """expr: DataFrame genes x samples; gene_sets: dict name -> set of genes.
    Returns a samples x sets DataFrame of mean-rank scores."""
    ranks = expr_genes_by_sample.rank(ascending=True, method="average")
    out = {}
    for name, genes in gene_sets.items():
        gset = set(genes)
        es = []
        for s in ranks.columns:
            r = ranks[s].dropna().sort_values()
            n = len(r)
            in_set = np.array([g in gset for g in r.index])
            nr = in_set.sum()
            if nr == 0 or nr == n:
                es.append(np.nan); continue
            w = np.abs(r.values.astype(float))
            inc = np.where(in_set, w / nr, -1.0 / (n - nr))
            run = np.cumsum(inc)
            es.append(run.max() - run.min())
        out[name] = es
    return pd.DataFrame(out, index=ranks.columns)
