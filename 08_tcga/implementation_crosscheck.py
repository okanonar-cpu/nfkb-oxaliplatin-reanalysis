"""Compare mean-rank scores of the TNFA genes with the primary GSVA scores in TCGA."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from mean_rank import mean_rank_score


def r2(y, cov):
    x = np.column_stack([np.ones(len(y)), np.asarray(cov)])
    res = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    return float(1 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2))


def main():
    h = pd.read_csv(ROOT / "data/hallmark_gene_definitions.csv")
    genes = set(h.loc[h["set"].eq("HALLMARK_TNFA_SIGNALING_VIA_NFKB"), "gene"])
    rows = []
    for tag, label, expected_n in [
        ("ebpp_coadread", "COADREAD", 611),
        ("ebpp_paad_freeze", "PAAD", 150),
    ]:
        x = pd.read_csv(ROOT / f"work/matrix_{tag}.csv", index_col=0)
        p = mean_rank_score(x, {"mean_rank": genes})
        gs = pd.read_csv(ROOT / f"work/ssgsea_{tag}.csv", index_col=0).iloc[:, 0].rename("GSVA")
        e = pd.read_csv(ROOT / f"work/estimate_{tag}.csv").set_index("sample")
        e.index = e.index.str.replace(".", "-", regex=False)
        d = p.join(gs).join(e[["stromal", "immune"]]).dropna()
        assert d.index.str[:12].nunique() == len(d) == expected_n
        d.to_csv(ROOT / f"work/ssgsea_implementation_scores_{tag}.csv")
        rows.append(dict(
            cohort=label, n=len(d),
            spearman_rho_GSVA_vs_mean_rank=stats.spearmanr(d.GSVA, d.mean_rank).statistic,
            R2_GSVA=r2(d.GSVA, d[["stromal", "immune"]]),
            R2_mean_rank=r2(d.mean_rank, d[["stromal", "immune"]]),
        ))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "work/ssgsea_tcga_implementation_comparison.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
