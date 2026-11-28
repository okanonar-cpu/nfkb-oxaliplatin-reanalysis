"""Figure 4. NF-kB activity in patient tissue (panels a-e).

Usage: python3 fig4_patient_tissue.py Supplementary_Data.xlsx OUT_PREFIX
Inputs: Supplementary Data sheets: Fig4, GEO_statistics, Deconv_variance, SingleCell_GSE132465, SingleCell_decomposition
Outputs: OUT_PREFIX.png (300 dpi) and OUT_PREFIX.pdf; use export_formats.py for TIFF/EPS.
All plotted values are read from the Supplementary Data workbook; no values are hard-coded.
"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

F, OUT = sys.argv[1], sys.argv[2]
INK, MUTED, GRID, SURF = '#0b0b0b', '#52514e', '#e4e3df', '#fcfcfb'
BLUE, ORANGE, GREY = '#2a78d6', '#eb6834', '#b9b7b0'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.edgecolor': MUTED,
                     'axes.linewidth': 0.6, 'xtick.color': MUTED, 'ytick.color': INK})

raw = pd.read_excel(F, sheet_name='Fig4', header=None)
s = raw.iloc[1:147, :9]; s.columns = raw.iloc[0, :9]; s = s.dropna(subset=['GSM_ID'])
p = raw.iloc[150:176, :8]; p.columns = raw.iloc[149, :8]
geo = pd.read_excel(F, sheet_name='GEO_statistics', header=None)
dl = geo[(geo[1] == 'sample-level') | (geo[1] == 'patient-level (per-patient means)')]
dl = dl[dl[2] == 'TNFA_NFkB_ssGSEA'].set_index(0)

sets = [('GSE28702', s[s.Cohort == 'GSE28702'], 'pre-treatment\nn = 83'),
        ('GSE83129', p, 'pre-treatment\n26 patients'),
        ('GSE69657', s[s.Cohort == 'GSE69657'], 'post-neoadjuvant\nn = 30')]

fig = plt.figure(figsize=(7.2, 9.2))
gs = fig.add_gridspec(3, 2, hspace=0.75, wspace=0.85, width_ratios=[1.15, 1], height_ratios=[1, 1, 0.62])
ax = fig.add_subplot(gs[0, 0]); bx = fig.add_subplot(gs[0, 1])
cx = fig.add_subplot(gs[1, 0]); dx = fig.add_subplot(gs[1, 1])
ex = fig.add_subplot(gs[2, 0]); fx = fig.add_subplot(gs[2, 1])

T = []
# a: response
rng = np.random.default_rng(1)
xt, xl = [], []
for i, (name, g, lab) in enumerate(sets):
    v = g.TNFA_NFKB_ssGSEA.astype(float); z = (v - v.mean()) / v.std()
    for j, (resp, colr) in enumerate((('R', BLUE), ('NR', ORANGE))):
        zz = z[g.Response == resp]; x0 = i * 3.1 + j
        ax.scatter(x0 + rng.uniform(-0.18, 0.18, len(zz)), zz, s=9, color=colr, edgecolor=SURF, linewidth=0.4, zorder=3)
        ax.plot([x0 - 0.3, x0 + 0.3], [zz.median()] * 2, color=INK, lw=1.4, zorder=4)
    pv = mannwhitneyu(z[g.Response == 'R'], z[g.Response == 'NR']).pvalue
    r = dl.loc[name]
    ax.text(i * 3.1 + 0.5, 4.45, f'δ = {r[7]:.2f}\n[{r[8]:.2f}, {r[9]:.2f}]\np = {pv:.2g}'.replace('-', '−'), ha='center', va='top', fontsize=6.5)
    xt.append(i * 3.1 + 0.5); xl.append(f'{name}\n{lab}')
ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=6.3); ax.tick_params(axis='x', length=0)
ax.set_ylim(-4, 4.5); ax.set_ylabel('NF-κB signature (z-score within cohort)')
ax.axhline(0, color=GRID, lw=0.6, zorder=0)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.legend(handles=[plt.Line2D([], [], marker='o', lw=0, color=BLUE, ms=4, label='Responders'),
                   plt.Line2D([], [], marker='o', lw=0, color=ORANGE, ms=4, label='Non-responders')],
          frameon=False, fontsize=6.5, loc='lower left', ncol=2, handletextpad=0.2, columnspacing=0.8)
T.append((ax, 'a', 'Response in patient cohorts'))

# b: variance explained
lab = ['GSE28702', 'GSE69657', 'GSE83129 (patients)', 'TCGA COADREAD', 'TCGA PAAD']
C = geo.iloc[19:30]  # section C: R2 stromal+immune (GSVA)
C = C[C[1].isin(['TNFA_NFKB_ssGSEA', 'TNFA'])].set_index(0)
assert list(C.index) == ['GSE28702', 'GSE69657', 'GSE83129']
val = [C.loc[k, 3] for k in ('GSE28702', 'GSE69657', 'GSE83129')]
dv = pd.read_excel(F, sheet_name='Deconv_variance', header=None)
dv = dv[dv[1].astype(str).str.startswith('TNFA')].set_index(0)
val += [dv.loc['COADREAD', 2], dv.loc['PAAD', 2]]
val = [float(x) for x in val]
y = np.arange(len(lab))[::-1]
bx.barh(y, val, height=0.55, color=BLUE)
for yy, vv in zip(y, val): bx.text(vv + 0.01, yy, f'{vv * 100:.0f}%', va='center', fontsize=7)
bx.set_yticks(y); bx.set_yticklabels(lab); bx.set_xlim(0, 0.7)
bx.set_xlabel('Variance explained by stromal + immune\ncontent (ESTIMATE, R²)')
bx.tick_params(axis='y', length=0)
for sp in ('top', 'right'): bx.spines[sp].set_visible(False)
T.append((bx, 'b', 'Bulk signal and tissue composition'))

# c: single cell shares
sc = pd.read_excel(F, sheet_name='SingleCell_GSE132465', header=None).iloc[24:42, :16]
sc = sc[sc[6] == 'TNFA']
names = {'Epithelial (tumor)': 'Epithelial (tumor)', 'Fibroblasts/mesenchymal': 'Fibroblasts', 'Endothelial': 'Endothelial',
         'Myeloid/Mast': 'Myeloid / mast', 'T/NK': 'T / NK', 'B/Plasma': 'B / plasma'}
y = np.arange(len(sc))[::-1]
cx.barh(y + 0.18, sc[11].astype(float), height=0.34, color=GREY, label='Share of cells')
cx.barh(y - 0.18, sc[14].astype(float), height=0.34, color=BLUE, label='Share of signature-gene counts')
cx.set_yticks(y); cx.set_yticklabels([names[n] for n in sc[0]])
au = pd.read_excel(F, sheet_name='SingleCell_GSE132465', header=None).iloc[5:23, :11]
au = au[au[6] == 'TNFA'].set_index(0)[8].astype(float)
for yy, n in zip(y, sc[0]): cx.text(0.76, yy, f'{au[n]:.2f}', ha='center', va='center', fontsize=7)
cx.text(0.76, len(sc) - 0.35, 'Per-cell\nactivity', ha='center', va='bottom', fontsize=6.5, color=MUTED)
cx.set_xlabel('Fraction (23 tumors, 47,285 cells)'); cx.set_xlim(0, 0.85); cx.set_xticks([0, 0.2, 0.4, 0.6]); cx.tick_params(axis='y', length=0)
for sp in ('top', 'right'): cx.spines[sp].set_visible(False)
cx.legend(frameon=False, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.45, -0.2), ncol=2, columnspacing=1.0)
T.append((cx, 'c', 'Signature expression by cell type'))

# d: patient-level correlations
co = pd.read_excel(F, sheet_name='SingleCell_GSE132465', header=None).iloc[1:4, :6]
lbl = ['Pseudobulk score vs\nnon-epithelial fraction', 'Pseudobulk score vs\nepithelial NF-κB score',
       'Epithelial NF-κB score vs\nnon-epithelial fraction']
y = np.arange(3)[::-1]; LB = []
for yy, (_, r), l in zip(y, co.iterrows(), lbl):
    dx.plot([r[3], r[4]], [yy, yy], color=BLUE, lw=1.4)
    dx.plot(r[2], yy, 'o', color=BLUE, ms=5, mec=SURF, mew=0.6)
    LB.append(l + '\n' + f'ρ = {r[2]:.2f}, p = {r[5]:.2g}'.replace('-', '−'))
dx.axvline(0, color=MUTED, lw=0.7); dx.set_xlim(-1, 1); dx.set_ylim(-0.5, 2.6)
dx.set_yticks(y); dx.set_yticklabels(LB, fontsize=6.8); dx.tick_params(axis='y', length=0)
dx.set_xlabel('Spearman ρ across 23 patients (95% CI)')
for sp in ('top', 'right'): dx.spines[sp].set_visible(False)
T.append((dx, 'd', 'What the bulk score follows'))

# e: counterfactual R2 and Shapley shares (22 complete patients)
dc = pd.read_excel(F, sheet_name='SingleCell_decomposition', header=None)
hd = None; CF = {}; SH = {}
for _, r in dc.iterrows():
    if r[0] == 'analysis': hd = list(r); continue
    if r[0] == 'F3 counterfactual':
        d = dict(zip(hd, r))
        if d['arm'] == 'complete22':
            CF[d['counterfactual']] = (float(d['OLS_R_squared']), float(d['OLS_R_squared_bootstrap_low']), float(d['OLS_R_squared_bootstrap_high']))
    if r[0] == 'F3 exact Shapley' and r[1] == 'complete22':
        SH[r[2]] = float(r[5])
y = np.array([1, 0])
for yy, k, l in zip(y, ('composition', 'expression'), ('Only cell-type\nproportions vary', 'Only expression\nprofiles vary')):
    v, lo, hi = CF[k]
    ex.barh(yy, v, height=0.5, color=BLUE if k == 'composition' else GREY)
    ex.plot([lo, hi], [yy, yy], color=INK, lw=1.0)
    ex.text(hi + 0.02, yy, f'{v:.2f}', va='center', fontsize=7)
ex.set_yticks(y); ex.set_yticklabels(['Only cell-type\nproportions vary', 'Only expression\nprofiles vary'])
ex.set_xlim(0, 1.1); ex.set_xticks([0, 0.25, 0.5, 0.75, 1]); ex.set_ylim(-0.6, 1.6)
ex.set_xlabel('Counterfactual R² (bootstrap 95% CI)'); ex.tick_params(axis='y', length=0)
for sp in ('top', 'right'): ex.spines[sp].set_visible(False)
T.append((ex, 'e', 'Composition versus expression (22 patients)'))
order = ['Epithelial (tumor)', 'Myeloid/Mast', 'Fibroblasts/mesenchymal', 'T/NK', 'Endothelial', 'B/Plasma']
y = np.arange(len(order))[::-1]
fx.barh(y, [SH[o] for o in order], height=0.55, color=BLUE)
for yy, o in zip(y, order): fx.text(SH[o] + 0.01, yy, f'{SH[o] * 100:.1f}%', va='center', fontsize=7)
fx.set_yticks(y); fx.set_yticklabels([names[o] for o in order]); fx.set_xlim(0, 0.55)
fx.set_xlabel('Shapley share of score variance'); fx.tick_params(axis='y', length=0)
for sp in ('top', 'right'): fx.spines[sp].set_visible(False)
T.append((fx, '', 'Cell-type shares'))

fig.canvas.draw(); R = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
for col in ((ax, cx, ex), (bx, dx, fx)):
    x0 = min(inv.transform(a.get_tightbbox(R))[0, 0] for a in col)
    for a in col:
        l, t = next((u, v) for (aa, u, v) in T if aa is a)
        y = a.get_position().y1 + 0.035
        fig.text(x0, y, l, fontweight='bold', fontsize=10, va='bottom')
        fig.text(x0 + 0.03, y, t, fontweight='bold', fontsize=9, va='bottom')
fig.savefig(OUT + '.png', dpi=300, bbox_inches='tight', facecolor='white')
fig.savefig(OUT + '.pdf', bbox_inches='tight', facecolor='white')
print('ok')
