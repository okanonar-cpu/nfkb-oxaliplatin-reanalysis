// Builds Supplementary_Information.docx (Tables S1-S6) from si_data.json (see build_si_data.py).
const fs = require('fs');
const { HeightRule, Document, Packer, Paragraph, TextRun, ImageRun, HeadingLevel, AlignmentType, Footer, PageNumber, Table, TableRow, TableCell, WidthType, BorderStyle, PageOrientation, VerticalAlign } = require('docx');
// Usage: node build_si.js si_data.json Supplementary_Information.docx
const [DATA, OUT] = process.argv.slice(2);
const O = JSON.parse(fs.readFileSync(DATA, 'utf8'));
const FONT = 'Times New Roman';
const T = (t, o = {}) => new TextRun({ text: t, font: FONT, size: o.size || 24, bold: o.bold, italics: o.it, superScript: o.sup });
const runs = (rs, size) => rs.map(r => T(r.t, { bold: r.b, size }));
const NONE = { style: BorderStyle.NONE, size: 0, color: 'FFFFFF' };
const RULE = { style: BorderStyle.SINGLE, size: 8, color: '000000' };
const THIN = { style: BorderStyle.SINGLE, size: 4, color: '000000' };
const cell = (t, w, o = {}) => new TableCell({
  width: { size: w, type: WidthType.DXA }, columnSpan: o.span, verticalAlign: VerticalAlign.CENTER,
  borders: { left: NONE, right: NONE, top: o.top || NONE, bottom: o.bottom || NONE },
  margins: { top: 0, bottom: 0, left: 60, right: 60 },
  children: [new Paragraph({ style: 'TabText', alignment: o.left ? AlignmentType.LEFT : AlignmentType.CENTER, children: [T(t, { size: o.size || 16, bold: o.bold, it: o.it })] })] });
function table(W, heads, body) {
  // heads: array of header rows; each header row = array of {t, span}
  const tw = W.reduce((a, b) => a + b, 0); const rows = [];
  heads.forEach((hr, hi) => { let c = 0;
    rows.push(new TableRow({ tableHeader: true, children: hr.map((h, k) => { const w = W.slice(c, c + (h.span || 1)).reduce((a, b) => a + b, 0); c += h.span || 1;
      return cell(h.t, w, { span: h.span, bold: true, left: k === 0 && c === 1, top: hi === 0 ? RULE : NONE, bottom: hi === heads.length - 1 ? THIN : (h.t ? THIN : NONE) }); }) })); });
  body.forEach((b, i) => { const last = i === body.length - 1;
    if (b.sec) rows.push(new TableRow({ cantSplit: true, height: { value: 228, rule: HeightRule.EXACT }, children: [cell(b.sec, tw, { span: W.length, left: true, it: true, bottom: last ? RULE : NONE })] }));
    else rows.push(new TableRow({ cantSplit: true, height: { value: 228, rule: HeightRule.EXACT }, children: b.row.map((v, k) => cell(v, W[k], { left: k === 0 || (b.leftCols || 0) > k, bottom: last ? RULE : NONE })) })); });
  return new Table({ width: { size: tw, type: WidthType.DXA }, columnWidths: W, rows });
}
const legend = (rs) => new Paragraph({ children: runs(rs, 22), spacing: { line: 300, after: 200 } });
const note = (t) => new Paragraph({ style: 'TabNote', children: [T(t, { size: 17 })], spacing: { before: 30, after: 0 } });
const H = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [T(t, { size: 26, bold: true })] });
const portrait = { page: { size: { width: 11906, height: 16838 }, margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } };
const landscape = { page: { size: { width: 11906, height: 16838, orientation: PageOrientation.LANDSCAPE }, margin: { top: 1080, bottom: 1080, left: 1080, right: 1080 } } };
const footer = { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: [PageNumber.CURRENT], font: FONT, size: 20 })] })] }) };

// --- section 1: title and contents
const s1 = [];
s1.push(new Paragraph({ heading: HeadingLevel.TITLE, children: [T('Supplementary Information', { size: 32, bold: true })] }));
s1.push(new Paragraph({ children: [T('Basal transcriptomic NF-κB activity is not a consistent marker of oxaliplatin resistance across drug screens and varies with composition in tumor tissue', { it: true })], spacing: { after: 120 } }));
s1.push(new Paragraph({ children: [T('Contents', { bold: true })], spacing: { after: 80 } }));
['Supplementary Table S1. Robustness of the GDSC2 oxaliplatin association', 'Supplementary Table S2. NF-κB pathway proteins and oxaliplatin response in CCLE proteomics', 'Supplementary Table S3. p65 S536 phosphorylation and RELA dependency', 'Supplementary Table S4. Replication benchmarks and oxaliplatin phenotype agreement', 'Supplementary Table S5. General drug sensitivity (GLDS) definitions', 'Supplementary Table S6. Pooled patient estimates and single-cell decomposition']
  .forEach(t => s1.push(new Paragraph({ children: [T(t, { size: 22 })], indent: { left: 360 }, spacing: { after: 40 } })));
s1.push(new Paragraph({ children: [T('Supplementary Methods and Supplementary Data (Excel workbook with all derived tables and figure source data) are provided as separate files. Values in the tables below are rounded from Supplementary Data, where unrounded values are given.', { size: 22 })], spacing: { before: 240, after: 0, line: 300 } }));


// --- section 2 (landscape): S1, S2
const s2 = [];
s2.push(legend([{ t: 'Supplementary Table S1. Robustness of the GDSC2 oxaliplatin association.', b: true }, { t: ' Spearman and partial Spearman correlations of the three NF-κB readouts with oxaliplatin resistance under each adjustment or subset: a, ln IC50 averaged over the two GDSC2 screens (primary endpoint); b, in-range AUC. n, number of covariates k, ρ, 95% CI and p (df = n − 2 − k) are given for each row.', b: false }]));
s2.push(new Paragraph({ children: [T('a  Oxaliplatin ln IC50 (primary endpoint)', { bold: true, size: 20 })], spacing: { after: 80 } }));
const R3 = ['NF-κB signature', 'RELA regulon activity', 'Anti-apoptotic set'];
s2.push(table([3700, 500, 560, 1900, 1080, 1900, 1080, 1900, 1080],
  [[{ t: 'Adjustment' }, { t: '' }, { t: '' }, ...R3.map(r => ({ t: r, span: 2 }))],
   [{ t: '' }, { t: 'k' }, { t: 'n' }, ...R3.flatMap(() => [{ t: 'ρ [95% CI]' }, { t: 'p' }])]], O.S1));
['Spearman (marginal) and partial Spearman correlations with the oxaliplatin ln IC50 averaged over the 10 µM and 20 µM GDSC2 screens (part a) or with the in-range AUC (part b) unless stated; positive ρ indicates higher activity in more resistant lines. k, number of covariates partialed out; p from the t distribution with n − 2 − k degrees of freedom; 95% CI by Fisher z with standard error 1/√(n − k − 3).',
 'Growth rate was available for 58 of the 71 lines. Microsatellite status is the published CCLE call (MSI-H versus MSS), available for 42 of the 43 bowel lines (not for the duodenal line HUTU80); Cellosaurus and mutation-burden definitions are in Supplementary Data. Lineage is constant within the bowel subset. The overlap-removed EMT adjustment was computed for the NF-κB signature only. —, not computed.']
  .forEach(t => s2.push(note(t)));
s2.push(new Paragraph({ pageBreakBefore: true, children: [T('Supplementary Table S1 (continued)', { bold: true, size: 22 })], spacing: { after: 120 } }));
s2.push(new Paragraph({ children: [T('b  Oxaliplatin in-range AUC', { bold: true, size: 20 })], spacing: { after: 80 } }));
s2.push(table([3700, 500, 560, 1900, 1080, 1900, 1080, 1900, 1080],
  [[{ t: 'Adjustment' }, { t: '' }, { t: '' }, ...R3.map(r => ({ t: r, span: 2 }))],
   [{ t: '' }, { t: 'k' }, { t: 'n' }, ...R3.flatMap(() => [{ t: 'ρ [95% CI]' }, { t: 'p' }])]], O.S1AUC));
s2.push(note('Excluding the duodenal line HUTU80 (n = 70): AUC ρ = 0.41, 0.36 and 0.47; ln IC50 ρ = 0.54, 0.53 and 0.54 for the NF-κB signature, RELA regulon activity and anti-apoptotic set. —, not computed.'));
s2.push(new Paragraph({ pageBreakBefore: true, children: runs(O.leg[2], 22), spacing: { line: 300, after: 200 } }));
s2.push(new Paragraph({ children: [T('a  Protein abundance versus oxaliplatin ln IC50 and versus the corresponding mRNA', { bold: true, size: 20 })], spacing: { after: 80 } }));
const A = O.S2A.map(r => ({ row: r }));
s2.push(table([1500, 700, 1300, 1250, 1250, 1450, 1250, 1250, 700, 1300, 1250],
  [[{ t: 'Protein' }, { t: 'vs oxaliplatin ln IC50, marginal', span: 4 }, { t: 'vs ln IC50, lineage-adjusted', span: 3 }, { t: 'vs mRNA', span: 3 }],
   [{ t: '' }, { t: 'n' }, { t: 'ρ' }, { t: 'p' }, { t: 'p_BH' }, { t: 'partial ρ' }, { t: 'p' }, { t: 'p_BH' }, { t: 'n' }, { t: 'ρ' }, { t: 'p' }]], A));
s2.push(note('Spearman correlations; positive ρ with ln IC50 indicates higher abundance in more resistant lines. p_BH, Benjamini–Hochberg adjustment across the nine tested proteins; CFLAR was quantified in two lines and not tested. Lineage-adjusted values are partial Spearman correlations (k = 1). For SW948, which has duplicate CCLE measurements, the last measurement in the DepMap file was used.'));
s2.push(new Paragraph({ pageBreakBefore: true, children: [T('Supplementary Table S2 (continued)', { bold: true, size: 22 })], spacing: { after: 120 } }));
s2.push(new Paragraph({ children: [T('b  Post hoc: transcriptomic readouts in the protein subset and in the remaining lines of the cohort', { bold: true, size: 20 })], spacing: { before: 0, after: 40 } }));
s2.push(table([3200, 900, 1350, 1350, 900, 1350, 1350, 1400],
  [[{ t: 'Feature' }, { t: 'Lines with CCLE protein data', span: 3 }, { t: 'Remaining lines of the 71-line cohort', span: 3 }, { t: 'Subsets compared' }],
   [{ t: '' }, { t: 'n' }, { t: 'ρ' }, { t: 'p' }, { t: 'n' }, { t: 'ρ' }, { t: 'p' }, { t: 'Fisher z p' }]], O.S2B.map(r => ({ row: r }))));
['Spearman correlations with oxaliplatin ln IC50. This comparison was not planned in advance. COLO205 has CCLE protein and ln IC50 data but no DepMap 24Q4 expression profile; transcriptomic correlations in the protein subset therefore use 39 lines, and the remaining group comprises 32 of the 71 expression-profiled lines. TNFAIP3 protein was quantified in 33 of these 39 lines (34 of the 40 lines with ln IC50 data in part a, which include COLO205).',
 'Lineage composition: 40-line protein subset 24 bowel and 16 pancreatic lines (39-line transcriptomic subset, without COLO205: 23 bowel and 16 pancreatic); remaining lines 20 bowel and 12 pancreatic.',
 'Fisher z p, comparison of the correlations in the two subsets (exploratory, not corrected for multiple testing; z = −2.15, −1.24, −0.87, −1.03 and −1.04 for RELA mRNA, NFKB1 mRNA, RELA and NFKB1 regulon activity and the NF-κB signature); —, not compared. Cell-line identifiers of the protein subset are listed in Supplementary Data (TableS2).']
  .forEach(t => s2.push(note(t)));

// --- section 3 (portrait): S3 (p65 and RELA dependency)
const s3 = [];
s3.push(new Paragraph({ children: [T('Supplementary Table S3. p65 S536 phosphorylation and RELA dependency.', { bold: true, size: 22 }), T(' Spearman and lineage-adjusted partial Spearman correlations of CCLE reverse-phase protein array p65 S536 phosphorylation and of DepMap CRISPR (Chronos) RELA dependency with oxaliplatin response and NF-κB readouts in the pancreatic and bowel cohort (a), and of p65 S536 with NF-κB readouts, NF-κB target proteins and RELA dependency across all CCLE lines with array and expression data (b).', { size: 22 })], spacing: { line: 300, after: 200 } }));
s3.push(new Paragraph({ children: [T('a  Pancreatic and bowel cohort', { bold: true, size: 20 })], spacing: { after: 80 } }));
s3.push(table([2300, 1900, 1100, 600, 1800, 900, 900],
  [[{ t: 'Measure' }, { t: 'Versus' }, { t: 'Adjustment' }, { t: 'n' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'p_BH' }]], O.S4A.map(r => ({ row: r, leftCols: 3 }))));
s3.push(note('Measured lines only (p65 S536, 68 of 71 lines; RELA dependency, 58 of 71 lines). Lineage-adjusted values are partial Spearman correlations (k = 1). p_BH is given where the test belongs to a predefined family (RELA and NFKB1 dependency versus ln IC50, two tests); —, not part of a family. More negative Chronos scores indicate stronger dependency.'));
s3.push(new Paragraph({ children: [T('b  All CCLE lines (measurement control)', { bold: true, size: 20 })], spacing: { before: 240, after: 80 } }));
s3.push(table([2600, 1300, 800, 600, 1800, 1100, 1100],
  [[{ t: 'p65 S536 versus' }, { t: 'Adjustment' }, { t: 'n' }, { t: 'k' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'p_BH' }]], O.S4B.map(r => ({ row: r, leftCols: 2 }))));
s3.push(note('Lineage adjustment by OncotreeLineage indicator variables (k, number of lineage indicators). p_BH, Benjamini–Hochberg adjustment across the ten tests. Expected directions: positive for the NF-κB readouts and target proteins, negative for RELA dependency. The antibody is classified “Use with Caution” by the RPPA core facility that generated the data, and no total-p65 antibody is available; these associations do not establish antibody specificity.'));


// --- section 4 (landscape): S4-S6
const s4 = [];
const cap = (b, t) => new Paragraph({ children: [T(b, { bold: true, size: 22 }), T(t, { size: 22 })], spacing: { line: 300, after: 160 } });
const sub = (t, pb) => new Paragraph({ pageBreakBefore: !!pb, keepNext: true, children: [T(t, { bold: true, size: 20 })], spacing: { before: pb ? 0 : 200, after: 60 } });
const R = (a, lc) => a.map(r => ({ row: r, leftCols: lc }));
s4.push(cap('Supplementary Table S4. Replication benchmarks and oxaliplatin phenotype agreement.', ' Positive-control marker–drug associations chosen before their results were examined (a) and added post hoc (b, c), the NF-κB signature and the TP53 control on a common correlation scale with between-screen heterogeneity (d), matched-line differences (e), oxaliplatin response resolution within the tested range (f), and pairwise agreement of oxaliplatin and MDM2-inhibitor responses between screens (g).'));
s4.push(sub('a  Pre-specified controls: SLFN11 expression with DNA-damaging agents (all lines) and KRAS or BRAF hotspot mutation with trametinib (bowel lines)'));
s4.push(table([1700, 1700, 700, 2300, 1100, 2300, 1100], [[{ t: 'Screen' }, { t: 'Drug' }, { t: 'n' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'Lineage-adjusted ρ [95% CI]' }, { t: 'p' }]], R(O.S5A, 2)));
s4.push(new Paragraph({ spacing: { after: 160 }, children: [] }));
s4.push(table([1700, 1700, 1300, 2300, 1100], [[{ t: 'Screen' }, { t: 'Marker' }, { t: 'Mutant/wild-type' }, { t: 'Cliff’s δ [95% CI]' }, { t: 'p' }]], R(O.S5K, 2)));
s4.push(note('SLFN11: negative ρ indicates higher sensitivity with higher expression. Trametinib: negative δ indicates higher sensitivity in mutant lines. Replication criterion: same expected direction and p < 0.05 in at least two screens; neither control met it.'));
s4.push(sub('b  Post hoc control: TP53 mutation and resistance to MDM2 inhibition', true));
s4.push(table([1900, 1500, 1400, 1500, 2300, 1300], [[{ t: 'Screen' }, { t: 'Agent' }, { t: 'Lines' }, { t: 'Mutant/wild-type' }, { t: 'Cliff’s δ [95% CI]' }, { t: 'p' }]], R(O.S5T, 3)));
s4.push(note('Positive δ indicates higher resistance in TP53-mutant lines. Mann–Whitney p; bootstrap 95% CI. DAN-G and T84 are classified as TP53-mutant (Supplementary Methods S6).'));
s4.push(sub('c  Post hoc control: ABCB1 expression and taxane resistance'));
s4.push(table([1900, 1500, 1400, 800, 2300, 1300], [[{ t: 'Screen' }, { t: 'Agent' }, { t: 'Adjustment' }, { t: 'n' }, { t: 'ρ [95% CI]' }, { t: 'p' }]], R(O.S5B, 3)));
s4.push(sub('d  NF-κB signature and TP53 control on a common scale (Spearman ρ with resistance) and heterogeneity across screens', true));
s4.push(table([1900, 1300, 2300, 2300, 2300, 2300], [[{ t: 'Screen' }, { t: 'n' }, { t: 'NF-κB signature', span: 2 }, { t: 'TP53 mutation', span: 2 }], [{ t: '' }, { t: 'NF-κB/TP53' }, { t: 'Marginal' }, { t: 'Lineage' }, { t: 'Marginal' }, { t: 'Lineage' }]], R(O.S5C, 1)));
s4.push(new Paragraph({ spacing: { after: 160 }, children: [] }));
s4.push(table([3200, 1400, 1400, 1100, 1100, 1100], [[{ t: 'Association' }, { t: 'Adjustment' }, { t: 'GDSC2 endpoint' }, { t: 'Cochran Q' }, { t: 'p' }, { t: 'I²' }]], R(O.S5H, 3)));
s4.push(note('Q and I² across GDSC2, PRISM and CTRPv2 (2 degrees of freedom) are descriptive because the screens share cell lines.'));
s4.push(sub('e  Matched-line comparison of the NF-κB signature association (marginal)'));
s4.push(table([2100, 1500, 1500, 1500, 2600, 2000], [[{ t: 'Replication screen' }, { t: 'GDSC2 endpoint' }, { t: 'ρ, GDSC2' }, { t: 'ρ, replication' }, { t: 'Difference [bootstrap 95% CI]' }, { t: 'Zou 95% CI' }]], R(O.S5D, 2)));
s4.push(note('Correlations in the same lines; paired bootstrap with 10,000 resamples of lines. Differences after lineage adjustment and in the 41 lines shared by all screens are given in Supplementary Data (Matched_line_comparison).'));
s4.push(sub('f  Oxaliplatin response resolution within the tested range', true));
s4.push(table([2600, 3000, 2400, 3000], [[{ t: 'Screen' }, { t: 'Criterion' }, { t: 'Lines reaching 50% viability' }, { t: 'Viability at highest concentration, median [IQR]' }]], R(O.S5R, 2)));
s4.push(note('Fitted curves of the cohort lines. GDSC2 viability at the highest concentration cannot be derived from the public fitted data; the averaged ln IC50 lay at or below ln 10 µM in 6 and at or below ln 20 µM in 14 of 71 lines.'));
s4.push(sub('g  Agreement of drug responses between and within screens'));
s4.push(table([2000, 4800, 800, 2300, 1300], [[{ t: 'Drug' }, { t: 'Measures compared' }, { t: 'n' }, { t: 'ρ [95% CI]' }, { t: 'p' }]], R(O.S5G, 2)));
s4.push(note('Spearman ρ in shared cohort lines. GDSC2 endpoints are averaged over the two screens unless a screen is named (1089, 10 µM screen; 1806, 20 µM screen). MDM2 inhibitors differ between screens (GDSC2, nutlin-3a; PRISM, idasanutlin; CTRPv2, nutlin-3). All pairwise comparisons, including the CTRPv2 original release and the 41-line triple overlap, are given in Supplementary Data (Phenotype_agreement).'));

s4.push(new Paragraph({ pageBreakBefore: true, children: [T('Supplementary Table S5. General drug sensitivity (GLDS) definitions.', { bold: true, size: 22 }), T(' Association of NF-κB readouts with GLDS under alternative definitions (a), agreement of GLDS between screens (b), stability of each definition (c), and the GDSC2 oxaliplatin association after adjustment for GLDS and lineage (d).', { size: 22 })], spacing: { line: 300, after: 160 } }));
s4.push(sub('a  NF-κB readouts versus GLDS'));
s4.push(table([3400, 1100, 600, 1900, 1050, 1900, 1050, 1900, 1050], [[{ t: 'GLDS definition' }, { t: 'Adjustment' }, { t: 'n' }, { t: 'NF-κB signature', span: 2 }, { t: 'RELA regulon activity', span: 2 }, { t: 'Anti-apoptotic set', span: 2 }], [{ t: '' }, { t: '' }, { t: '' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'ρ [95% CI]' }, { t: 'p' }]], O.S6A.map(x => x.sec ? x : { row: x.row, leftCols: 2 })));
s4.push(sub('b  Agreement of GLDS between screens', true));
s4.push(table([3000, 3000, 800, 2300, 1300], [[{ t: 'First screen (definition)' }, { t: 'Second screen (definition)' }, { t: 'n' }, { t: 'ρ [95% CI]' }, { t: 'p' }]], R(O.S6B, 2)));
s4.push(sub('c  Stability of GLDS definitions', true));
s4.push(table([1300, 2900, 700, 1100, 2100, 1100, 2100, 1100, 1000, 1000], [[{ t: 'Screen' }, { t: 'Definition' }, { t: 'Lines' }, { t: 'Compounds' }, { t: 'Line bootstrap ρ, median [2.5th, 97.5th]' }, { t: 'Sign alignments' }, { t: 'Compound split-half ρ, median [2.5th, 97.5th]' }, { t: 'Spearman–Brown' }, { t: 'PC1 variance' }, { t: 'PC1/PC2' }]], R(O.S6C, 2)));
s4.push(note('2,000 line resamples with normalization, imputation and scoring repeated in each, and 2,000 random splits of the eligible compounds into halves. Sign alignments, principal-component fits whose sign had to be reversed to match the original orientation. Neither procedure assesses the coverage filter that defines eligible compounds. Values are given to two decimals, the Monte Carlo precision of 2,000 resamples.'));
s4.push(sub('d  GDSC2 oxaliplatin association after adjustment for GLDS and lineage'));
s4.push(table([1500, 3300, 600, 1900, 1050, 1900, 1050, 1900, 1050], [[{ t: 'Endpoint' }, { t: 'GLDS definition' }, { t: 'n' }, { t: 'NF-κB signature', span: 2 }, { t: 'RELA regulon activity', span: 2 }, { t: 'Anti-apoptotic set', span: 2 }], [{ t: '' }, { t: '' }, { t: '' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'ρ [95% CI]' }, { t: 'p' }, { t: 'ρ [95% CI]' }, { t: 'p' }]], R(O.S6D, 2)));
s4.push(note('Partial Spearman correlations (k = 1 for lineage; k = 2 for GLDS and lineage); 95% CI by Fisher z; p from the t distribution with n − 2 − k degrees of freedom. Primary definitions: GDSC2, principal component of ln IC50; PRISM and CTRPv2, principal component of AUC. Higher GLDS indicates greater resistance.'));

s4.push(new Paragraph({ pageBreakBefore: true, children: [T('Supplementary Table S6. Pooled patient estimates and single-cell decomposition.', { bold: true, size: 22 }), T(' Association of NF-κB activity with response in the oxaliplatin-treated cohorts and fixed-effect pooling of the two pre-treatment cohorts (a), and decomposition of the pseudobulk signature in the GSE132465 single-cell atlas (b, c).', { size: 22 })], spacing: { line: 300, after: 160 } }));
s4.push(sub('a  Response in patient cohorts'));
s4.push(table([2900, 2200, 1600, 1500, 2300, 3400], [[{ t: 'Cohort' }, { t: 'Readout' }, { t: 'Timing' }, { t: 'n (R/NR)' }, { t: 'Cliff’s δ [95% CI]' }, { t: 'Pooling weight or pooled statistics' }]], R(O.S7A, 3)));
s4.push(note('Positive δ indicates higher activity in responders. Bootstrap 95% CI (10,000 resamples). Pooled estimates: inverse-variance fixed-effect pooling of the two pre-treatment cohorts with bootstrap standard errors; van Elteren test stratified by cohort as a secondary test.'));
s4.push(sub('b  Counterfactual pseudobulk scores'));
s4.push(table([3800, 3200, 2600, 2600], [[{ t: 'Patients' }, { t: 'Counterfactual' }, { t: 'R² [bootstrap 95% CI]' }, { t: 'Spearman ρ [bootstrap 95% CI]' }]], R(O.S7C, 2)));
s4.push(sub('c  Exact Shapley shares of pseudobulk score variance'));
s4.push(table([3000, 3200, 3200], [[{ t: 'Cell type' }, { t: '22 patients, all six cell types' }, { t: '23 patients, missing cell type imputed' }]], R(O.S7S, 1)));
s4.push(note('Counterfactual scores were computed with only cell-type proportions or only cell-type expression profiles varying between patients and compared with the observed scores. Shapley shares allocate score variance over all 64 subsets of the six cell-type components; each component combines proportion and expression profile, and shares are a covariance allocation, not causal fractions.'));

const doc = new Document({ creator: '', lastModifiedBy: '', title: 'Supplementary Information',
  styles: { paragraphStyles: [{ id: 'TabText', name: 'Table text', run: { font: FONT, size: 16 }, paragraph: { spacing: { before: 0, after: 0, line: 240 } } }, { id: 'TabNote', name: 'Table note', run: { font: FONT, size: 17 }, paragraph: { spacing: { before: 30, after: 0, line: 240 } } }], default: { document: { run: { font: FONT, size: 24 } },
    title: { run: { font: FONT, size: 32, bold: true }, paragraph: { spacing: { before: 0, after: 160 }, keepNext: true } },
    heading1: { run: { font: FONT, size: 26, bold: true, color: '000000' }, paragraph: { spacing: { before: 320, after: 140 }, keepNext: true } } } },
  sections: [{ properties: portrait, footers: footer, children: s1 }, { properties: landscape, footers: footer, children: s2 }, { properties: portrait, footers: footer, children: s3 }, { properties: landscape, footers: footer, children: s4 }] });
Packer.toBuffer(doc).then(b => { fs.writeFileSync(OUT, b); console.log('ok', b.length); });
