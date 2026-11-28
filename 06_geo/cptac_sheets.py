"""CPTAC sheets: CPTAC_marker_sets, CPTAC_activity_protein, CPTAC_tumor_normal,
plus the CPTAC and TCGA rows of MeanRank_sensitivity."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / 'work' / 'cptac_results'
sys.path.insert(0, str(ROOT / 'lib'))
RESULTS = ROOT / 'work' / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

IMMUNE_MARKERS = ["PTPRC", "CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD79A", "MS4A1",
                  "HLA-DRA", "HLA-DRB1", "LCK", "CD68", "CD163", "FCGR3A", "LST1",
                  "AIF1", "IGLC1", "IGLC2", "IGLC3", "IGKC", "IGHG1", "IGHM", "CD14",
                  "NCAM1", "NKG7", "GZMB", "PRF1", "CD27", "CXCL9", "CXCL10"]
STROMAL_MARKERS = ["COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL5A2", "COL6A1", "COL6A2",
                   "COL6A3", "FN1", "VIM", "LUM", "DCN", "TAGLN", "ACTA2", "FAP",
                   "PDGFRB", "COL4A1", "COL4A2", "BGN", "THBS2", "SPARC", "MMP2", "CAV1"]

def adjustment_label(value):
    """CSV boolean flags must not be compared to the word 'marginal'."""
    key=str(value).strip().casefold()
    if key in ('false','0','marginal','no'):
        return 'no'
    if key in ('true','1','yes'):
        return 'yes'
    raise ValueError(f'Unknown composition-adjustment flag: {value!r}')


def main():
    from sheet_output import Sheet

    # CPTAC_marker_sets
    s = Sheet('CPTAC_marker_sets')
    s.row(0, ['Marker gene sets for the CPTAC protein-level composition scores '
              '(median protein abundance across the set genes; Supplementary Methods S8).'])
    s.row(1, ['set', 'gene'])
    rn = 2
    for g in IMMUNE_MARKERS:
        s.row(rn, ['immune', g]); rn += 1
    for g in STROMAL_MARKERS:
        s.row(rn, ['stromal', g]); rn += 1
    s.save()

    # CPTAC_activity_protein (A4 within-tumour correlations + BH)
    a4 = pd.read_csv(RES / 'A4_within_tumour_correlations.csv')
    s = Sheet('CPTAC_activity_protein')
    s.row(0, ['purity_genomic = tumor purity covariate: pathologist-estimated neoplastic cellularity '
              '(PDAC) or consortium ESTIMATE-derived TumorPurity (COAD).'])
    s.row(1, ['CPTAC within-tumor correlations: transcriptomic NF-kB activity '
              '(ssGSEA TNFA hallmark; RELA ULM) vs RELA protein/phosphosite readouts.'])
    s.row(2, ['BH correction within each cohort x activity x adjustment family.'])
    s.row(3, ['PDAC phosphosite S238 (isoform S235) had no usable within-tumour phospho data; COAD S238 was tested.'])
    s.row(5, ['cohort', 'Activity', 'Protein readout', 'n', 'Spearman rho', 'p',
              'p_BH', 'composition_adjusted', 'note'])
    rn = 6
    for (cohort, act), grp in a4.groupby(['cohort', 'activity'], sort=True):
        comparator = grp.note.str.startswith('marginal in the same', na=False)
        extra_comparator = grp.loc[comparator]
        grp = grp.loc[~comparator]
        for adj, gg in grp.groupby('partial', sort=True):
            ps = gg['p'].values
            bh = multipletests(ps, method='fdr_bh')[1]
            for (_, row), q in zip(gg.iterrows(), bh):
                s.row(rn, [cohort, act, row['readout'], row['n'],
                           row['spearman_rho'], row['p'], q,
                           adjustment_label(adj),
                           row.get('note', np.nan)])
                rn += 1
        for _, row in extra_comparator.iterrows():
            s.row(rn, [cohort, act, row['readout'], row['n'],
                       row['spearman_rho'], row['p'], row['p_BH'], 'no', row['note']])
            rn += 1
    s.save()

    # CPTAC_tumor_normal (A1 + A3)
    a1 = pd.read_csv(RES / 'A1_unadjusted_rela_tumour_vs_normal.csv')
    a3 = pd.read_csv(RES / 'A3_adjusted_models.csv')
    a3.loc[a3['frac_of_unadjusted'].abs() > 5, 'frac_of_unadjusted'] = np.nan
    s = Sheet('CPTAC_tumor_normal')
    s.row(0, ['CPTAC tumor vs adjacent normal comparisons (Supplementary Methods S8): '
              'unadjusted, composition-adjusted, paired and tumors-only models in PDAC '
              'and COAD; the ESTIMATE immune/stromal-adjusted model (PDAC) is a '
              'sensitivity analysis.'])
    s.row(1, ['NOTE: S238 and S337 in PDAC are tumour-normal comparisons only; too '
              'few tumours with matched transcriptome for within-tumour testing.'])
    s.row(2, ['NOTE: frac_of_unadjusted left blank where the unadjusted effect is '
              'near zero (COAD), making the ratio uninformative.'])
    s.row(4, ['A. Unadjusted tumour vs normal (Wilcoxon, Cliff delta)'])
    rn = 5
    s.row(rn, a1.columns.tolist()); rn += 1
    for r in a1.itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    rn += 1
    s.row(rn, ['B. Adjusted models (tissue effect with and without composition adjustment)'])
    rn += 1
    s.row(rn, a3.columns.tolist()); rn += 1
    for r in a3.itertuples(index=False):
        s.row(rn, list(r)); rn += 1
    s.row(41,['C. Paired sensitivity: Wilcoxon signed-rank; patient-random-intercept MixedLM (REML); OLS with patient-clustered SE.'])
    paired = pd.read_csv(RES/'paired_tumor_normal.csv')
    s.row(42,paired.columns.tolist())
    for rn,r in enumerate(paired.itertuples(index=False),43):
        s.row(rn,list(r))
    s.row(50,['D. Paired phosphosite sensitivities'])
    phospho = pd.read_csv(RES/'paired_phosphosites.csv')
    s.row(51,phospho.columns.tolist())
    for rn,r in enumerate(phospho.itertuples(index=False),52):
        s.row(rn,list(r))
    s.save()

    # MeanRank_sensitivity: GEO, CPTAC and TCGA rows (GSVA ssGSEA versus mean rank)
    ih = pd.read_csv(RESULTS / 'mean_rank_geo_rows.csv')
    extra = pd.read_csv(RES/'ssgsea_implementation_comparison.csv')
    out = pd.concat([ih, extra], ignore_index=True)
    out.to_csv(RESULTS / 'mean_rank_rows.csv', index=False)
    s=Sheet('MeanRank_sensitivity')
    s.row(0,['Sensitivity: mean within-sample rank of the TNFA genes, a method-independent score, versus GSVA 2.0.0 ssGSEA (alpha = 0.25).'])
    s.row(1,['Same 200-gene TNFA set; scores of the same samples are compared.'])
    hdr=['cohort/level','n','spearman_rho_GSVA_vs_mean_rank','R2_GSVA','R2_mean_rank','note']
    s.row(3,hdr)
    for rn,r in enumerate(out.reindex(columns=hdr).itertuples(index=False),4):s.row(rn,list(r))
    tcga = pd.read_csv(ROOT/'work/ssgsea_tcga_implementation_comparison.csv')
    s.row(13,['Deconv_variance cross-check with mean-rank scores:'])
    s.row(14,['cohort','signature scoring','R2_stromal_immune','n'])
    for rn,r in enumerate(tcga.itertuples(index=False),15):
        s.row(rn,[r.cohort,'mean rank',r.R2_mean_rank,r.n])
    s.row(17,['Same ESTIMATE-scored primary samples as the GSVA rows in Deconv_variance; one primary sample per patient.'])
    s.save()
    print('CPTAC sheets written;', len(extra), 'CPTAC mean-rank comparisons')


if __name__ == '__main__':
    main()
