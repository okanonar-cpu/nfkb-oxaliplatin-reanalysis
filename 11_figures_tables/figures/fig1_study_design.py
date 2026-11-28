"""import sys, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = sys.argv[1]
INK, MUTED, LINE = '#0b0b0b', '#52514e', '#b9b7b0'
BLUE, ORANGE, GREEN = '#2a78d6', '#eb6834', '#199e70'
TINT = {BLUE: '#e7f1fb', ORANGE: '#f9ece7', GREEN: '#e5f4e4', MUTED: '#f0efec'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5})

fig = plt.figure(figsize=(7.2, 7.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 103); ax.axis('off')

def box(x, y, w, h, title, body, col, fig_ref=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.2',
                                fc=TINT[col], ec=col, lw=0.9))
    ax.text(x + 1.6, y + h - 1.6, title, fontweight='bold', fontsize=7.8, va='top', color=INK)
    ax.text(x + 1.6, y + h - 5.0, body, fontsize=6.8, va='top', color=INK, linespacing=1.35)
    if fig_ref:
        ax.text(x + w - 1.4, y + h - 1.6, fig_ref, fontsize=6.5, va='top', ha='right', color=MUTED)

def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=9, color=MUTED, lw=0.9))

def head(x, txt, col):
    ax.text(x, 100.5, txt, fontweight='bold', fontsize=9.5, color=col, va='center')

LH = 1.85
def stack(x, items, col, arrows=True, top=96.5, gap=3.2):
    y = top
    for k, (title, body, ref) in enumerate(items):
        h = 7.6 + LH * body.count('\n') + 1.2
        box(x, y - h, 46, h, title, body, col, ref)
        if arrows and k < len(items) - 1:
            arrow(x + 23, y - h, x + 23, y - h - gap)
        y -= h + gap
    return y + gap

head(2, 'Cell lines', BLUE)
yl = stack(2, [
    ('Cohort', 'DepMap 24Q4 expression: 141 pancreatic and bowel lines\n'
               '71 with GDSC2 oxaliplatin data (28 pancreas, 43 bowel)\n'
               'Scores: NF-κB signature (ssGSEA), RELA regulon activity\n(DoRothEA; CollecTRI), anti-apoptotic set (9 genes)', None),
    ('Primary association: GDSC2', 'ln IC50 averaged over the 10 µM and 20 µM screens\n'
               'In-range AUC; each screen separately\n'
               'Controls: growth rate, EMT score, histology, MSI status,\noverlap-removed gene sets', 'Fig. 2; Table S1'),
    ('Specificity', 'Lineage adjustment (pancreas vs bowel)\n'
               'General level of drug sensitivity (GLDS; PC1 per screen;\nAUC-based and median-response alternatives; stability)\n'
               '11-agent panel; 50 hallmark sets; 1,000 random sets', 'Figs. 2–3; Table S6'),
    ('Replication', 'PRISM 19Q4 secondary screen (42 lines)\nCTRPv2 (64 lines; DepMap and original release)\n'
               'Matched-line comparison of correlations\n'
               'Within-range resolution; cross-screen phenotype\nagreement (oxaliplatin, MDM2 inhibitors)\n'
               'Positive controls: SLFN11; KRAS/BRAF–MEK (chosen\nin advance); TP53–MDM2; ABCB1–taxanes (post hoc)', 'Fig. 3; Table S5'),
    ('Protein and dependency', 'CCLE RPPA p65 S536\n'
               'CCLE mass-spectrometry proteomics (9 pathway proteins)\n'
               'DepMap CRISPR (Chronos) RELA dependency\nPan-cancer RPPA measurement control (885 lines)', 'Tables S2, S4')], BLUE)

head(52, 'Tumors', ORANGE)
yr = stack(52, [
    ('Oxaliplatin-treated CRC cohorts', 'GSE28702: 83 pre-treatment samples\n'
               'GSE83129: 26 patients (33 pre-treatment biopsies)\n'
               'GSE69657: 30 post-neoadjuvant resections\n'
               "Response: Cliff's δ, minimum detectable effect\n"
               'Composition: ESTIMATE stromal and immune scores\n'
               'Consensus molecular subtypes (CMScaller)\nPooled pre-treatment effect (two cohorts)', 'Fig. 4a–b; Table S7'),
    ('TCGA (COADREAD, PAAD)', 'PanCancer Atlas; variance explained by ESTIMATE\n'
               'RPPA p65 S536 (COADREAD 478, PAAD 101)\n'
               'TP53 mutation class (secondary); PAAD repeated\nin 150 pathology-curated PDAC', 'Fig. 4b; Fig. S1; Table S3'),
    ('CRC single-cell atlas', 'GSE132465: 23 tumors, 47,285 cells, six cell types\n'
               'Per-cell AUCell; cell-type expression shares\n'
               'Per-patient pseudobulk ssGSEA vs non-epithelial\nfraction and tumor-epithelial NF-κB score\n'
               'Counterfactual mixtures; Shapley decomposition;\ndissociation-gene removal', 'Fig. 4c–e; Table S7')],
    ORANGE, arrows=False)

qtop = yr - 3.2; qh = 7.6 + LH * 5 + 1.2
ax.add_patch(FancyBboxPatch((52, qtop - qh), 46, qh, boxstyle='round,pad=0,rounding_size=1.2', fc='white', ec=INK, lw=0.9))
ax.text(53.6, qtop - 1.6, 'Questions', fontweight='bold', fontsize=7.8, va='top')
ax.text(53.6, qtop - 5.0, '1  Does the GDSC2 association survive lineage and GLDS?\n'
                    '2  Does it replicate in independent screens, benchmarked\n    against positive controls?\n'
                    '3  Is it matched by p65 phosphorylation?\n'
                    '4  In tumors, does the bulk score report tumor cells\n    or tissue composition?',
        fontsize=6.8, va='top', linespacing=1.35)
ax.set_ylim(yl - 1, 103)
fig.set_size_inches(7.2, 7.4 * (104 - yl) / 103)

fig.savefig(OUT + '.png', dpi=300, facecolor='white')
fig.savefig(OUT + '.pdf', facecolor='white')
print('ok')
"""
import sys, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = sys.argv[1]
INK, MUTED, LINE = '#0b0b0b', '#52514e', '#b9b7b0'
BLUE, ORANGE, GREEN = '#2a78d6', '#eb6834', '#199e70'
TINT = {BLUE: '#e7f1fb', ORANGE: '#f9ece7', GREEN: '#e5f4e4', MUTED: '#f0efec'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7.5})

fig = plt.figure(figsize=(7.2, 7.4))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 103); ax.axis('off')

def box(x, y, w, h, title, body, col, fig_ref=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.2',
                                fc=TINT[col], ec=col, lw=0.9))
    ax.text(x + 1.6, y + h - 1.6, title, fontweight='bold', fontsize=7.8, va='top', color=INK)
    ax.text(x + 1.6, y + h - 5.0, body, fontsize=6.8, va='top', color=INK, linespacing=1.35)
    if fig_ref:
        ax.text(x + w - 1.4, y + h - 1.6, fig_ref, fontsize=6.5, va='top', ha='right', color=MUTED)

def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=9, color=MUTED, lw=0.9))

def head(x, txt, col):
    ax.text(x, 100.5, txt, fontweight='bold', fontsize=9.5, color=col, va='center')

LH = 1.85
def stack(x, items, col, arrows=True, top=96.5, gap=3.2):
    y = top
    for k, (title, body, ref) in enumerate(items):
        h = 7.6 + LH * body.count('\n') + 1.2
        box(x, y - h, 46, h, title, body, col, ref)
        if arrows and k < len(items) - 1:
            arrow(x + 23, y - h, x + 23, y - h - gap)
        y -= h + gap
    return y + gap

head(2, 'Cell lines', BLUE)
yl = stack(2, [
    ('Cohort', 'DepMap 24Q4 expression: 141 pancreatic and bowel lines\n'
               '71 with GDSC2 oxaliplatin data (28 pancreas, 43 bowel)\n'
               'Scores: NF-κB signature (ssGSEA), RELA regulon activity\n(DoRothEA; CollecTRI), anti-apoptotic set (9 genes)', None),
    ('Primary association: GDSC2', 'ln IC50 averaged over the 10 µM and 20 µM screens\n'
               'In-range AUC; each screen separately\n'
               'Controls: growth rate, EMT score, histology, MSI status,\noverlap-removed gene sets', 'Fig. 2; Table S1'),
    ('Specificity', 'Lineage adjustment (pancreas vs bowel)\n'
               'General level of drug sensitivity (GLDS; PC1 per screen;\nAUC-based and median-response alternatives; stability)\n'
               '11-agent panel; 50 hallmark sets; 1,000 random sets', 'Figs. 2–3; Table S5'),
    ('Replication', 'PRISM 19Q4 secondary screen (42 lines)\nCTRPv2 (64 lines; DepMap and original release)\n'
               'Matched-line comparison of correlations\n'
               'Within-range resolution; cross-screen phenotype\nagreement (oxaliplatin, MDM2 inhibitors)\n'
               'Positive controls: SLFN11; KRAS/BRAF–MEK (chosen\nin advance); TP53–MDM2; ABCB1–taxanes (post hoc)', 'Fig. 3; Table S4'),
    ('Protein and dependency', 'CCLE RPPA p65 S536\n'
               'CCLE mass-spectrometry proteomics (9 pathway proteins)\n'
               'DepMap CRISPR (Chronos) RELA dependency\nPan-cancer RPPA measurement control (885 lines)', 'Tables S2, S3')], BLUE)

head(52, 'Tumors', ORANGE)
yr = stack(52, [
    ('Oxaliplatin-treated CRC cohorts', 'GSE28702: 83 pre-treatment samples\n'
               'GSE83129: 26 patients (33 pre-treatment biopsies)\n'
               'GSE69657: 30 post-neoadjuvant resections\n'
               "Response: Cliff's δ, minimum detectable effect\n"
               'Composition: ESTIMATE stromal and immune scores\n'
               'Consensus molecular subtypes (CMScaller)\nPooled pre-treatment effect (two cohorts)', 'Fig. 4a–b; Table S6'),
    ('TCGA (COADREAD, PAAD)', 'PanCancer Atlas; variance explained by ESTIMATE\n'
               'RPPA p65 S536 (COADREAD 478, PAAD 101)', 'Fig. 4b'),
    ('CRC single-cell atlas', 'GSE132465: 23 tumors, 47,285 cells, six cell types\n'
               'Per-cell AUCell; cell-type expression shares\n'
               'Per-patient pseudobulk ssGSEA vs non-epithelial\nfraction and tumor-epithelial NF-κB score\n'
               'Counterfactual mixtures; Shapley decomposition;\ndissociation-gene removal', 'Fig. 4c–e; Table S6')],
    ORANGE, arrows=False)

qtop = yr - 3.2; qh = 7.6 + LH * 5 + 1.2
ax.add_patch(FancyBboxPatch((52, qtop - qh), 46, qh, boxstyle='round,pad=0,rounding_size=1.2', fc='white', ec=INK, lw=0.9))
ax.text(53.6, qtop - 1.6, 'Questions', fontweight='bold', fontsize=7.8, va='top')
ax.text(53.6, qtop - 5.0, '1  Does the GDSC2 association survive lineage and GLDS?\n'
                    '2  Does it replicate in independent screens, benchmarked\n    against positive controls?\n'
                    '3  Is it matched by p65 phosphorylation?\n'
                    '4  In tumors, does the bulk score report tumor cells\n    or tissue composition?',
        fontsize=6.8, va='top', linespacing=1.35)
ax.set_ylim(yl - 1, 103)
fig.set_size_inches(7.2, 7.4 * (104 - yl) / 103)

fig.savefig(OUT + '.png', dpi=300, facecolor='white')
fig.savefig(OUT + '.pdf', facecolor='white')
print('ok')
