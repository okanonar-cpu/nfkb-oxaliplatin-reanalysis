"""Driver for the single-cell stage: stages helper inputs, then runs the
pseudobulk/counterfactual pipeline and the decomposition analyses in order.

Inputs  : data/raw GSE132465 counts + annotation, data/ gene-set resources,
          data/sources signature_gene_mapping.csv
Outputs : work/sc_*, work/results SingleCell_* sheet tables
"""
from pathlib import Path
import os
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / 'lib'), str(ROOT / '07_single_cell')]

I = ROOT / 'inputs'
I.mkdir(exist_ok=True)


def stage_inputs():
    """Stage the helper files the embedded R scripts expect under inputs/."""
    need = {
        ROOT / 'data' / 'sources' / 'signature_gene_mapping.csv':
            I / 'signature_gene_mapping.csv',
        ROOT / 'data' / 'raw' / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv':
            I / 'OmicsExpression.csv',
    }
    for src, dst in need.items():
        if not dst.exists():
            shutil.copy2(src, dst)
    for name in ('GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz',
                 'GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz'):
        dst = I / name
        if not dst.exists():
            os.symlink((ROOT / 'data' / 'raw' / name).resolve(), dst)
    tnfa = I / 'msigdb_tnfa_genes.txt'
    if not tnfa.exists():
        import pandas as pd
        genes = pd.read_csv(ROOT / 'data' / 'tnfa_genes_msigdbr.csv').iloc[:, 0].tolist()
        tnfa.write_text('\n'.join(g for g in genes if g))
    gs = I / 'genesets_py.R'
    if not gs.exists():
        import pandas as pd
        h = pd.read_csv(ROOT / 'data' / 'hallmark_gene_definitions.csv')
        tnfa_list = h.loc[h['set'].eq('HALLMARK_TNFA_SIGNALING_VIA_NFKB'), 'gene'].tolist()
        myc_list = h.loc[h['set'].eq('HALLMARK_MYC_TARGETS_V1'), 'gene'].tolist()
        antia = ['BIRC2', 'BIRC3', 'XIAP', 'BCL2L1', 'CFLAR', 'TNFAIP3',
                 'NFKBIA', 'CXCL8', 'IL6']
        def rvec(xs):
            return 'c(' + ','.join(f'"{x}"' for x in xs) + ')'
        gs.write_text('gs <- list(\n'
                      f'  TNFA_NFKB = {rvec(tnfa_list)},\n'
                      f'  MYC_V1 = {rvec(myc_list)},\n'
                      f'  ANTIAPOP = {rvec(antia)})\n')


def main():
    stage_inputs()
    import sc_pseudobulk as sp
    import sc_decomposition as sd
    sp.build_counts()          # includes build_profiles
    sp.aucell()
    sp.write_sc_mixtures()
    sp.score_sc_R()
    sp.F_statistics()
    sp.E_analysis()
    sd.pearson_intervals()
    sd.shapley()
    print('DONE 07 driver')


if __name__ == '__main__':
    main()
