"""Assemble the Supplementary_Data workbook.

Cell values are written at full precision from the producer CSVs (long
row/col/value format); layout.apply_layout then places rows and writes sheet
titles, column headers and notes. Workbook metadata creator and
lastModifiedBy are left blank.
"""
from pathlib import Path as _P
ROOT = _P(__file__).resolve().parents[1]
RESULTS = ROOT / 'work' / 'results'
OUT = ROOT / 'Supplementary_Data.xlsx'

import sys
sys.path.insert(0, str(ROOT / 'lib'))
sys.path.insert(0, str(_P(__file__).resolve().parent))

import pandas as pd

ORDER = ['README', 'TableS1', 'TableS2', 'Fig2a_3_SourceData', 'Fig2b_LN_IC50',
         'Fig4', 'Deconv_variance', 'SourceData_SingleCell', 'SingleCell_GSE132465',
         'Confounder_partials', 'AUC_sensitivity', 'Replication_platforms', 'GLDS',
         'Dual_GDSC2_screens', 'Dual_GDSC2_screens_cross', 'CTRP_panel',
         'Histology_MSI', 'GeneSet_overlap', 'CollecTRI_sensitivity', 'Regulons',
         'DepMap_controls', 'EMT_model_comparison', 'TF_activity_statistics',
         'SourceData_RELA_dependency', 'RPPA_pS536', 'TCGA_RPPA_pS536',
         'Positive_controls', 'Hallmark_benchmark',
         'GEO_statistics', 'GSE28702_lesion', 'CMS_NTP', 'CPTAC_marker_sets',
         'CPTAC_activity_protein', 'CPTAC_tumor_normal', 'DepMap_TP53_groups',
         'MeanRank_sensitivity',
         'CTRPv2_original', 'Replication_controls', 'Matched_line_comparison',
         'Replication_summary', 'GLDS_sensitivity', 'TableS1_AUC',
         'RPPA_pancancer', 'SingleCell_dissociation', 'SingleCell_decomposition',
         'Line_annotations', 'Assay_conditions', 'Patient_pooled', 'TableS3',
         'GLDS_definitions', 'Phenotype_agreement',
         'TCGA_sensitivity']

README_TITLE = ('Basal transcriptomic NF-κB activity is not a consistent marker of oxaliplatin '
                'resistance across drug screens and varies with composition in tumor tissue')

README_ROWS = [
    ('README', 'This sheet',
     'Sheet index with the figure, table or section each sheet supports; scale notes and label glossary below the index.'),
    ('TableS1', 'Supplementary Table S1a',
     'Robustness of the GDSC2 oxaliplatin association (ln IC50): marginal, growth-rate, EMT, lineage and joint adjustments; '
     'EMT adjustment with the 22 shared genes removed; KP-3/QGP-1 exclusion; bowel lines with published CCLE MSI adjustment; '
     'CollecTRI regulons; the two GDSC2 screens separately. n, k, rho, 95% CI, p (df = n - 2 - k) and p_BH.'),
    ('TableS2', 'Supplementary Table S2',
     'CCLE mass-spectrometry proteomics: nine NF-kB pathway proteins versus oxaliplatin ln IC50 and versus their mRNA, '
     'marginal and lineage-adjusted, BH across the nine proteins; post hoc comparison of the transcriptomic readouts '
     'in the lines with and without protein data.'),
    ('Fig2a_3_SourceData', 'Fig. 2a; Fig. 3a',
     'One row per cohort cell line: NF-kB readouts, oxaliplatin ln IC50 (averaged and per GDSC2 screen), AUC in GDSC2, '
     'PRISM and CTRPv2, GLDS per screen, growth rate and EMT score; pooled lineage-adjusted correlations for Fig. 3a.'),
    ('Fig2b_LN_IC50', 'Fig. 2b (ln IC50)',
     'GDSC2 drug panel with ln IC50: 11 agents x 2 signatures (22 Spearman tests) with n, rho, p, p_BH and '
     'lineage-adjusted partial rho; the AUC counterpart is AUC_sensitivity section C.'),
    ('Fig4', 'Fig. 4a',
     'Per-sample GEO data (GSE28702, GSE69657, GSE83129): response, NF-kB ssGSEA and RELA ULM scores, CMS calls '
     '(NTP and z-scored ssGSEA) and mean-rank score; GSE83129 patient-level block (per-patient means, n = 26).'),
    ('Deconv_variance', 'Fig. 4b (TCGA)',
     'Variance of the NF-kB readouts explained by ESTIMATE stromal and immune scores in TCGA COADREAD (n = 611) '
     'and PAAD (n = 150): R2 and partial R2 per component.'),
    ('SourceData_SingleCell', 'Fig. 4d',
     'GSE132465, 23 patients: pseudobulk ssGSEA score, non-epithelial fraction, mean epithelial TNFA AUCell and cell '
     'counts per cell type.'),
    ('SingleCell_GSE132465', 'Fig. 4c, d; Supplementary Methods S9',
     'Patient-level correlations, AUCell by cell type, cell-type proportions and expression shares, AUCell settings and '
     'dataset notes.'),
    ('Confounder_partials', 'Supplementary Table S1a',
     'Partial Spearman correlations of the three NF-kB readouts with oxaliplatin ln IC50 adjusted for growth rate, EMT '
     'and lineage, singly and jointly (df = n - 2 - k); MYC_TARGETS_V1 control.'),
    ('AUC_sensitivity', 'Fig. 2b (AUC); Fig. 3a',
     'GDSC2 only: oxaliplatin test ranges and extrapolated ln IC50 values; ln IC50 versus AUC associations (marginal, '
     'lineage-adjusted, within lineage); 22-test AUC drug panel with BH and Fisher-z CIs; capped ln IC50 check.'),
    ('Replication_platforms', 'Fig. 3a',
     'Oxaliplatin associations per screen (GDSC2 ln IC50 and AUC, PRISM, CTRPv2) in all lines and by lineage, marginal '
     'and lineage-adjusted; CTRPv2-GDSC2 response agreement; bowel versus pancreas difference; data releases.'),
    ('GLDS', 'Fig. 3b, c',
     'Primary GLDS per screen (first principal component, oxaliplatin excluded; GDSC2 276 agents, PRISM 1,181 and '
     'CTRPv2 405 compounds): signature versus GLDS, oxaliplatin associations adjusted for GLDS and lineage, lineage '
     'difference and cross-screen GLDS agreement.'),
    ('Dual_GDSC2_screens', 'Supplementary Table S1a',
     'The two GDSC2 oxaliplatin screens separately (DRUG_ID 1089, n = 71; DRUG_ID 1806, n = 65): ln IC50 and AUC, '
     'marginal and lineage-adjusted.'),
    ('Dual_GDSC2_screens_cross', 'Supplementary Methods S2',
     'Agreement of the two GDSC2 oxaliplatin screens in the 65 shared lines (ln IC50 and AUC).'),
    ('CTRP_panel', 'Results (replication); Supplementary Methods S10',
     'CTRPv2 drug panel with AUC: 8 available GDSC2-panel agents x 2 signatures, marginal and lineage-adjusted, '
     'BH within the panel.'),
    ('Histology_MSI', 'Supplementary Table S1',
     'Per-line Oncotree subtype, mutation count and MSI calls (published CCLE primary, Cellosaurus and '
     'mutation-burden proxy); MSI-adjusted correlations in bowel lines.'),
    ('GeneSet_overlap', 'Supplementary Table S1a; Results (patient tissue); Supplementary Methods S3',
     'Genes shared by the NF-kB signature with the EMT, ESTIMATE stromal, ESTIMATE immune and anti-apoptotic sets, and '
     'key results recomputed without the shared genes (DepMap EMT adjustment; GEO variance partitioning). '
     'Dissociation-gene sets are in SingleCell_dissociation.'),
    ('CollecTRI_sensitivity', 'Supplementary Table S1a',
     'CollecTRI RELA and NFKB1 activity versus DoRothEA RELA activity and oxaliplatin ln IC50.'),
    ('Regulons', 'Supplementary Methods S3',
     'DoRothEA A-C and CollecTRI RELA and NFKB1 regulons used for ULM activity (signed edges, weights, confidence).'),
    ('DepMap_controls', 'Supplementary Methods S3, S4',
     'MYC_TARGETS_V1 versus ln IC50; NF-kB activity versus CRISPR-inferred growth rate; growth-rate models; NF-kB '
     'activity versus EMT score.'),
    ('EMT_model_comparison', 'Supplementary Methods S4',
     'Nested linear models of ln IC50 with and without the NF-kB signature (EMT and lineage in both): adjusted R2, AIC '
     'and coefficients.'),
    ('TF_activity_statistics', 'Results (protein and dependency); Supplementary Methods S3, S5',
     'DoRothEA activities of four NF-kB family TFs versus ln IC50 (BH across four) and RELA/NFKB1 CRISPR dependency '
     'versus ln IC50 (BH across two), marginal and lineage-adjusted; signature activity versus RELA dependency.'),
    ('SourceData_RELA_dependency', 'Supplementary Table S3a',
     'Per-line RELA CRISPR dependency and oxaliplatin ln IC50 (58 lines).'),
    ('RPPA_pS536', 'Supplementary Table S3a',
     'CCLE RPPA p65 S536 versus oxaliplatin ln IC50/AUC and NF-kB readouts in the 68 cohort lines with RPPA data '
     '(40 bowel, 28 pancreatic).'),
    ('TCGA_RPPA_pS536', 'Results (patient tissue); Supplementary Methods S7',
     'TCGA tumors, COADREAD (n = 478) and PAAD (n = 101): RPPA p65 S536 versus NF-kB readouts, marginal and adjusted '
     'for stromal and immune content; one 8-test BH family. The pan-cancer cell-line control is in RPPA_pancancer.'),
    ('Positive_controls', 'Supplementary Table S4a',
     'Positive controls chosen in advance: SLFN11 expression versus DNA-damaging agents and KRAS/BRAF hotspot '
     'mutations versus trametinib in each screen, with the replication criterion.'),
    ('Hallmark_benchmark', 'Results (replication); Supplementary Methods S6',
     'All 50 Hallmark signatures versus oxaliplatin response per screen with ranks; between-screen profile '
     'correlations; random-gene-set percentiles.'),
    ('GEO_statistics', 'Fig. 4a (section D); Fig. 4b (section C); Supplementary Methods S7',
     'GEO cohorts: response tests unadjusted and composition-adjusted (A), activity by CMS (B), variance explained by '
     'ESTIMATE (C), minimum detectable effects (D), composition correlations per cohort (E) and at the GSE83129 '
     'patient level (F).'),
    ('GSE28702_lesion', 'Supplementary Methods S7',
     'Responder comparison in all, primary-lesion and metastatic-lesion samples.'),
    ('CMS_NTP', 'Results (patient tissue); Supplementary Methods S7',
     'CMScaller NTP assignment on log2-scale expression: unclassified fractions, classified units, Kruskal-Wallis tests, '
     'classified-versus-unclassified selection check; z-scored ssGSEA assignment and its agreement with NTP.'),
    ('CPTAC_marker_sets', 'Supplementary Methods S8',
     'Immune (30) and stromal (23) marker genes for the protein-level composition scores.'),
    ('CPTAC_activity_protein', 'Supplementary Methods S8',
     'Within-tumor correlations of NF-kB activity with RELA protein and phosphosites, marginal and adjusted; BH within '
     'each cohort x activity x adjustment family.'),
    ('CPTAC_tumor_normal', 'Supplementary Methods S8',
     'Tumor versus adjacent normal: unadjusted Cliff delta, composition-adjusted tissue effects, paired sensitivity '
     'models and paired phosphosites.'),
    ('DepMap_TP53_groups', 'Supplementary Methods S6',
     'TP53 class (wild type or mutant) of all 167 DepMap pancreatic and bowel models; the drug cohort is a subset.'),
    ('MeanRank_sensitivity', 'Supplementary Methods S3',
     'Agreement of GSVA 2.0.0 ssGSEA with a method-independent mean-rank score of the same genes per cohort, and '
     'a cross-check of the TCGA variance partitioning.'),
    ('CTRPv2_original', 'Supplementary Methods S2, S6',
     'Original 2015 CTRPv2 release: cell-line identity mapping, AUC associations and agreement with the DepMap CTRPv2 '
     'AUC matrix.'),
    ('Replication_controls', 'Supplementary Table S4b, c',
     'Controls added post hoc: TP53-MDM2 inhibitor (verified mutant calls, primary) and ABCB1-taxane, in each screen; '
     'record-only sensitivity calls.'),
    ('Matched_line_comparison', 'Supplementary Table S4e',
     'Correlations in matched line sets and dependent differences in rho between GDSC2 and the other screens (Zou and '
     'bootstrap intervals).'),
    ('Replication_summary', 'Fig. 3d; Supplementary Table S4d',
     'Forest-plot source: NF-kB readouts and controls on a common correlation scale per screen, with descriptive '
     'Cochran Q and I-squared (cell lines overlap between screens).'),
    ('GLDS_sensitivity', 'Supplementary Methods S4',
     'GLDS PCA diagnostics, median-based GLDS, imputation comparison, definition and cross-screen correlations, and '
     'GLDS- plus lineage-adjusted models.'),
    ('TableS1_AUC', 'Supplementary Table S1b',
     'AUC counterparts of the Table S1 models, with MSI-source, mutation-burden proxy and HUTU80-exclusion '
     'sensitivities.'),
    ('RPPA_pancancer', 'Supplementary Table S3b',
     'Pan-cancer CCLE control: p65 S536 versus NF-kB readouts, target proteins and RELA dependency, marginal and '
     'lineage-adjusted, one 10-test BH family; sample-level values.'),
    ('SingleCell_dissociation', 'Results (single cell); Supplementary Methods S9',
     'Dissociation-induced gene sets (van den Brink 2017; O\'Flanagan 2019) with orthology mapping, genes removed from '
     'the NF-kB signature, and cell-type and patient scores with and without them.'),
    ('SingleCell_decomposition', 'Fig. 4e; Supplementary Table S6b, c',
     'Patient-level correlations with and without dissociation genes, dependent-correlation differences, '
     'counterfactual composition and expression fits, and exact Shapley allocation.'),
    ('Line_annotations', 'Supplementary Methods S1, S2',
     'MSI calls and source concordance, POLE review of high-burden MSS lines, and TP53 assignment evidence.'),
    ('Assay_conditions', 'Discussion; Supplementary Methods S2',
     'Release-specific oxaliplatin screening conditions (doses, durations, readouts) with sources.'),
    ('Patient_pooled', 'Supplementary Table S6a',
     'Fixed-effect pooled Cliff delta of the two pre-treatment cohorts with van Elteren test and descriptive '
     'heterogeneity; directions in all three cohorts; analysis-unit scores.'),
    ('TableS3', 'Supplementary Table S3',
     'Cohort p65 S536 and RELA dependency associations (a) and pan-cancer RPPA controls (b).'),
    ('GLDS_definitions', 'Fig. 3a; Supplementary Table S5',
     'Alternative GLDS definitions (PCA and median; ln IC50 and AUC): signature associations, cross-screen agreement, '
     'bootstrap and split-half stability, PCA diagnostics, GLDS- and lineage-adjusted oxaliplatin associations, '
     'anti-apoptotic scores.'),
    ('Phenotype_agreement', 'Supplementary Table S4f, g',
     'Oxaliplatin response resolution within the tested range per screen, and pairwise agreement of oxaliplatin and '
     'MDM2-inhibitor responses between screens.'),
    ('TCGA_sensitivity', 'Results (patient tissue); Supplementary Methods S7',
     'Alternative PAAD sample definitions (P1-P3), cBioPortal datahub matrices, and COAD and READ separately: variance '
     'partitioning and RPPA p65 S536 associations (BH across the 28 RPPA tests).'),
]

README_NOTES = [
    'SCALE NOTES',
    '- NF-kB signature scores are GSVA 2.0.0 ssGSEA scores (ssgseaParam, alpha = 0.25), normalized by the range of each '
    'scoring run. They are comparable only within a cohort: absolute values depend on the platform and cohort and must '
    'not be compared between DepMap, TCGA, GEO, CPTAC and single-cell data. Mean-rank scores (MeanRank_sensitivity; '
    'Fig4 column TNFA_mean_rank) are mean within-sample ranks of the signature genes, not ssGSEA scores.',
    '- RELA, NFKB1, RELB and NFKB2 activities are decoupler ULM t-values and are likewise cohort-specific.',
    '- AUCell scores are per-cell areas under the recovery curve (0 to 1).',
    '- ln IC50 is the natural log of the fitted IC50 in uM (GDSC2). AUC is the screen-specific area under the '
    'dose-response curve. Higher ln IC50, AUC and GLDS indicate greater resistance.',
    '- p values are two-sided and nominal unless labeled p_BH (Benjamini-Hochberg within the family stated in the '
    'sheet or in Supplementary Methods S10). Partial correlations use df = n - 2 - k.',
    'LABEL GLOSSARY',
    '- TNFA, TNFA_NFKB_ssGSEA, TNFA/NF-kB ssGSEA = Hallmark TNFA signaling via NF-kB, ssGSEA score (primary readout).',
    '- RELA ULM, RELA_ulm = DoRothEA A-C RELA activity (decoupler 2.2.0 ULM, at least five targets); linear-scale GEO '
    'matrices were log2(x + 1)-transformed for this input.',
    '- ANTIAPOP, anti-apoptotic set = ssGSEA score of nine anti-apoptotic NF-kB target genes.',
    '- lineage = OncotreeLineage (Bowel or Pancreas); lineage-adjusted = partial Spearman with ranks residualized on lineage.',
    '- GLDS = general level of drug sensitivity; TP53_class = wild type (wt) or mutant.',
    '- MDES_delta_80power = smallest Cliff delta detectable with 80% power at two-sided alpha = 0.05.',
    '- Codes such as A2, B3, C5 or F2 at the start of the first column identify analysis blocks; they carry no other meaning.',
]


def main():
    from openpyxl import Workbook
    readme_by_sheet = {row[0]: row for row in README_ROWS}
    if len(ORDER) != len(set(ORDER)) or set(readme_by_sheet) != set(ORDER):
        raise ValueError("Sheet order and README inventory are inconsistent")
    missing_inputs = [name for name in ORDER if name != 'README'
                      and not (RESULTS / f'{name}.csv').is_file()]
    if missing_inputs:
        raise FileNotFoundError("Missing sheet producer outputs: " + ", ".join(missing_inputs))
    wb = Workbook()
    wb.remove(wb.active)
    missing = []
    for name in ORDER:
        if name == 'README':
            ws = wb.create_sheet('README')
            ws.cell(1, 1, README_TITLE)
            ws.cell(2, 1, 'Supplementary Data: source data and statistics. One row per sheet; '
                          'scale notes and label glossary below the index.')
            for j, h in enumerate(('Sheet', 'Supports', 'Contents'), start=1):
                ws.cell(4, j, h)
            for i, row in enumerate((readme_by_sheet[s] for s in ORDER), start=5):
                for j, v in enumerate(row, start=1):
                    ws.cell(i, j, v)
            for i, note in enumerate(README_NOTES, start=len(ORDER) + 6):
                ws.cell(i, 1, note)
            continue
        f = RESULTS / f'{name}.csv'
        if not f.exists():
            missing.append(name)
            continue
        df = pd.read_csv(f, dtype=str, keep_default_na=False)
        ws = wb.create_sheet(name)
        if list(df.columns) == ['row', 'col', 'value']:
            for r in df.itertuples(index=False):
                v = r.value
                if v != '':
                    try:
                        v = float(v)
                    except (ValueError, TypeError):
                        pass
                else:
                    v = None
                ws.cell(int(r.row) + 1, int(r.col), v)
        else:
            for j, c in enumerate(df.columns, start=1):
                ws.cell(1, j, c)
            for i, row in enumerate(df.itertuples(index=False), start=2):
                for j, v in enumerate(row, start=1):
                    if v != '':
                        try:
                            v = float(v)
                        except (ValueError, TypeError):
                            pass
                    else:
                        v = None
                    ws.cell(i, j, v)
    from layout import apply_layout
    apply_layout(wb)
    props = wb.properties
    # openpyxl writes its built-in default ("openpyxl") when creator is None;
    # an empty string persists as a blank creator/lastModifiedBy.
    props.creator = ''
    props.lastModifiedBy = ''
    wb.save(OUT)
    print('workbook written:', OUT.name, '| sheets:', len(wb.sheetnames),
          '| missing:', missing)


if __name__ == '__main__':
    main()
