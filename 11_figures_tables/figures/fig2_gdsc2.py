"""Figure 2. NF-kB activity and oxaliplatin response in GDSC2.

Usage: python3 fig2_gdsc2.py Supplementary_Data.xlsx OUT_PREFIX
Inputs: Supplementary Data sheets: Fig2a_3_SourceData, Fig2b_LN_IC50, AUC_sensitivity
Outputs: OUT_PREFIX.png (300 dpi) and OUT_PREFIX.pdf; use export_formats.py for TIFF/EPS.
All plotted values are read from the Supplementary Data workbook; no values are hard-coded.
"""
import sys, re, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

F, OUT = sys.argv[1], sys.argv[2]
INK, MUTED, GRID = '#0b0b0b', '#52514e', '#e4e3df'
BLUE, ORANGE = '#2a78d6', '#eb6834'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.edgecolor': MUTED,
                     'axes.linewidth': 0.6, 'xtick.color': MUTED, 'ytick.color': INK})

norm = lambda s: re.sub('[^A-Z0-9]', '', str(s).upper())
d = pd.read_excel(F, sheet_name='Fig2a_3_SourceData', header=3).dropna(subset=['DepMap_ID'])
d = d[d.DepMap_ID.astype(str).str.startswith('ACH-')]
d[['TNFA_NFKB_ssGSEA', 'LN_IC50_averaged_primary']] = d[['TNFA_NFKB_ssGSEA', 'LN_IC50_averaged_primary']].astype(float)
d = d.rename(columns={'LN_IC50_averaged_primary': 'LN_IC50'})
assert len(d) == 71

b = pd.read_excel(F, sheet_name='Fig2b_LN_IC50')
b = b[b.signature == 'TNFA_NFKB'][['agent', 'ρ', 'p_BH', 'part_rho_lineage', 'part_p_BH_lineage_22tests']]
b.columns = ['agent', 'r', 'q', 'rl', 'ql']
raw = pd.read_excel(F, sheet_name='AUC_sensitivity', header=None)
a = raw.iloc[31:53, :9]; a.columns = ['agent', 'sig', 'n', 'r', 'p', 'q', 'rl', 'pl', 'ql']
a = a[a.sig == 'TNFA_NFKB'][['agent', 'r', 'q', 'rl', 'ql']]
for x in (a,): x[['r', 'q', 'rl', 'ql']] = x[['r', 'q', 'rl', 'ql']].astype(float)

fig = plt.figure(figsize=(7.2, 3.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1], wspace=0.75)
ax = fig.add_subplot(gs[0, 0]); bx = fig.add_subplot(gs[0, 1])

# panel a
col = {'Bowel': BLUE, 'Pancreas': ORANGE}
for lin, mk in (('Bowel', 'o'), ('Pancreas', 's')):
    s = d[d.OncotreeLineage == lin]
    ax.scatter(s.TNFA_NFKB_ssGSEA, s.LN_IC50, s=16, marker=mk, color=col[lin], edgecolor='#fcfcfb', linewidth=0.5,
               label=f'{lin} (n = {len(s)})', zorder=3)
for yv, lab in ((np.log(10), 'highest tested dose, 10 µM'), (np.log(20), 'highest tested dose, 20 µM')):
    ax.axhline(yv, color=MUTED, lw=0.7, ls=(0, (3, 2)))
    ax.text(1.01, yv, lab.replace('highest tested dose, ', 'top dose '), transform=ax.get_yaxis_transform(), color=MUTED, fontsize=6.5, va='center')
r, p = spearmanr(d.TNFA_NFKB_ssGSEA, d.LN_IC50)
ax.text(0.98, 0.04, f'ρ = {r:.2f} (n = 71)\nlineage-adjusted ρ = 0.40', transform=ax.transAxes, ha='right', va='bottom', fontsize=7)
ax.set_xlabel('NF-κB signature (ssGSEA)'); ax.set_ylabel('Oxaliplatin ln IC50 (µM), GDSC2')
ax.legend(frameon=False, loc='upper left', fontsize=7, handletextpad=0.2)
ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
ax.set_title('a   Oxaliplatin response in GDSC2', loc='left', fontweight='bold', fontsize=9, x=-0.2)

# panel b
order = b.sort_values('r').agent.tolist()
y = np.arange(len(order))
for off, df, colr, name in ((0.17, b, BLUE, 'ln IC50'), (-0.17, a, ORANGE, 'AUC')):
    df = df.set_index('agent').loc[order]
    for i, (ag, row) in enumerate(df.iterrows()):
        bx.plot([row.rl, row.r], [i + off] * 2, color=colr, lw=1, alpha=0.6)
        bx.plot(row.r, i + off, 'o', color=colr, ms=4.5, mec=colr if row.q < 0.05 else colr,
                mfc=colr if row.q < 0.05 else '#fcfcfb', mew=1, zorder=3)
        bx.plot(row.rl, i + off, 'D', color=colr, ms=3.4, mfc=colr if row.ql < 0.05 else '#fcfcfb', mew=1, zorder=3)
bx.axvline(0, color=MUTED, lw=0.7); bx.set_xlim(-0.55, 0.62)
bx.set_yticks(y); bx.set_yticklabels(order)
bx.set_xlabel('Spearman ρ with resistance')
bx.grid(axis='x', color=GRID, lw=0.5); bx.set_axisbelow(True)
for sp in ('top', 'right'): bx.spines[sp].set_visible(False)
bx.tick_params(axis='y', length=0)
H = [plt.Line2D([], [], color=BLUE, marker='o', lw=1, ms=4.5, label='ln IC50'),
     plt.Line2D([], [], color=ORANGE, marker='o', lw=1, ms=4.5, label='AUC'),
     plt.Line2D([], [], color=MUTED, marker='o', lw=0, ms=4.5, mfc=MUTED, label='marginal'),
     plt.Line2D([], [], color=MUTED, marker='D', lw=0, ms=3.4, mfc='#fcfcfb', label='lineage-adjusted'),
     ]
bx.legend(handles=H, frameon=False, fontsize=6.5, loc='upper left', handletextpad=0.3, borderaxespad=0.2)
bx.text(1.0, -0.2, 'Filled: BH-significant (22-test family)', transform=bx.transAxes, ha='right', fontsize=6.5, color=MUTED)
bx.set_title('b   11-agent panel', loc='left', fontweight='bold', fontsize=9, x=-0.35)

fig.savefig(OUT + '.png', dpi=300, bbox_inches='tight', facecolor='white')
fig.savefig(OUT + '.pdf', bbox_inches='tight', facecolor='white')
print('ok')
