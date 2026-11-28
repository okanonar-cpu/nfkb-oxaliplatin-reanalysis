"""TCGA sheets: Deconv_variance, TCGA_RPPA_pS536, TCGA_sensitivity."""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
OUT = ROOT / 'work'
RESULTS = ROOT / 'work' / 'results'
import sys
sys.path.insert(0, str(ROOT / 'lib'))

import numpy as np
import pandas as pd


def main():
    from sheet_output import Sheet

    # ---- Deconv_variance ----
    vp = pd.read_csv(OUT / 'variance_partitioning_primary.csv')
    s = Sheet('Deconv_variance')
    s.row(0, ['Cohort', 'Signature', 'R2_stromal_immune', 'n',
              'partial_R2_stromal', 'partial_R2_immune'])
    rn = 1
    for r in vp.itertuples(index=False):
        label = {'TNFA': 'TNFA_NFKB_ssGSEA (GSVA 2.0.0)', 'RELA': 'RELA_ulm (decoupler ULM)'}[r.score]
        s.row(rn, [r.analysis, label, r.R2, r.n,
                   r.partial_R2_stromal, r.partial_R2_immune]); rn += 1
    s.save()

    # ---- TCGA_RPPA_pS536 ----
    rp = pd.read_csv(OUT / 'rppa_tests_primary.csv')
    s = Sheet('TCGA_RPPA_pS536')
    s.row(0, ['PanCancer Atlas RPPA (GDC, TCGA-RPPA-pancan-clean) vs NF-kB activity; '
              'BH over the 8 cohort x signature x adjustment tests'])
    s.row(2, ['cohort', 'protein', 'signature', 'adjustment', 'n', 'spearman_rho',
              'ci95_low', 'ci95_high', 'p', 'p_BH'])
    rn = 3
    for r in rp.itertuples(index=False):
        sig = {'TNFA': 'TNFA/NF-kB ssGSEA', 'RELA': 'RELA ulm activity'}[r.score]
        adj = 'marginal' if r.type == 'marginal' else 'stromal + immune'
        s.row(rn, [r.analysis, 'NF-kB-p65_pS536', sig, adj, r.n, r.rho,
                   r.CI_lo, r.CI_hi, r.p, r.p_bh]); rn += 1
    s.save()

    # ---- TCGA_sensitivity ----
    vs = pd.read_csv(OUT / 'variance_partitioning_sensitivity.csv')
    rs = pd.read_csv(OUT / 'rppa_tests_sensitivity.csv')
    s = Sheet('TCGA_sensitivity')
    s.row(0, ['Sensitivity analyses: alternative PAAD sample definitions (P1-P3), '
              'cBioPortal datahub matrices and COAD/READ subsets'])
    s.row(1, ['A. Variance partitioning (ESTIMATE stromal + immune)'])
    rn = 2
    s.row(rn, ['analysis', 'Signature', 'n', 'R2_stromal_immune',
               'partial_R2_stromal', 'partial_R2_immune']); rn += 1
    for r in vs.itertuples(index=False):
        s.row(rn, [r.analysis, r.score, r.n, r.R2, r.partial_R2_stromal,
                   r.partial_R2_immune]); rn += 1
    rn += 1
    s.row(rn, ['B. RPPA p65 S536 associations']); rn += 1
    s.row(rn, ['cohort', 'signature', 'adjustment', 'n', 'spearman_rho', 'p', 'p_BH']); rn += 1
    if 'p_bh' not in rs.columns and 'p_BH' not in rs.columns:
        from statsmodels.stats.multitest import multipletests
        rs['p_bh'] = multipletests(rs['p'], method='fdr_bh')[1]
    bh_col = 'p_bh' if 'p_bh' in rs.columns else ('p_BH' if 'p_BH' in rs.columns else None)
    for r in rs.itertuples(index=False):
        sig = {'TNFA': 'TNFA/NF-kB ssGSEA', 'RELA': 'RELA ulm activity'}.get(r.score, r.score)
        bh = getattr(r, bh_col) if bh_col else np.nan
        s.row(rn, [r.analysis, sig, r.type, r.n, r.rho, r.p, bh]); rn += 1
    s.save()
    print('TCGA sheets written')


if __name__ == '__main__':
    main()
