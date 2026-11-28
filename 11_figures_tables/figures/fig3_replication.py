"""Figure 3. Replication across drug screens (panels a-d).

Usage: python3 fig3_replication.py Supplementary_Data.xlsx OUT_PREFIX
Inputs: Supplementary Data sheets: Replication_platforms, AUC_sensitivity, GLDS, GLDS_definitions, Replication_summary
Outputs: OUT_PREFIX.png (300 dpi) and OUT_PREFIX.pdf; use export_formats.py for TIFF/EPS.
All plotted values are read from the Supplementary Data workbook; no values are hard-coded.
"""
import sys, numpy as np, pandas as pd, openpyxl, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SD = sys.argv[1]; OUT = sys.argv[2]
wb = openpyxl.load_workbook(SD, data_only=True)

def rows(sheet):
    r = list(wb[sheet].iter_rows(values_only=True))
    return [x for x in r if x and any(v is not None for v in x)]

def ci(r, n, k):
    z = np.arctanh(r); se = 1 / np.sqrt(n - k - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)

SIGS = ['TNFA/NF-kB ssGSEA', 'RELA ulm activity', 'Anti-apoptotic (9-gene)']
LAB = {'TNFA/NF-kB ssGSEA': 'NF-κB signature', 'RELA ulm activity': 'RELA regulon activity',
       'Anti-apoptotic (9-gene)': 'Anti-apoptotic set'}
COL = {'TNFA/NF-kB ssGSEA': '#2a78d6', 'RELA ulm activity': '#eb6834', 'Anti-apoptotic (9-gene)': '#199e70'}
MRK = {'TNFA/NF-kB ssGSEA': 'o', 'RELA ulm activity': 's', 'Anti-apoptotic (9-gene)': '^'}

# ---------- panel A data: oxaliplatin association ----------
A = {}  # (platform, scope) -> {sig: (rho, lo, hi, n)}
def put(pl, sc, sig, r, lo, hi, n):
    A.setdefault((pl, sc), {})[sig] = (r, lo, hi, n)

for r in rows('Replication_platforms')[1:]:
    if not isinstance(r[4], (int, float)) or r[3] not in ('marginal', 'lineage'): continue
    ep = r[0]
    if 'vs GDSC2' in ep: continue
    pl = ('GDSC2 LN_IC50' if 'LN_IC50' in ep else 'GDSC2 AUC' if 'GDSC2' in ep else
          'PRISM AUC' if 'PRISM' in ep else 'CTRPv2 AUC')
    scope = r[1]
    sc = ('Bowel' if scope == 'Bowel' else 'Pancreas' if scope == 'Pancreas' else
          'Pooled' if r[3] == 'marginal' else 'Pooled, lineage-adjusted')
    put(pl, sc, r[2], r[5], r[6], r[7], r[4])

# GDSC2 lineage-adjusted (AUC_sensitivity sheet), CI with k = 1
m = {'TNFA/NF-kB ssGSEA': 'TNFA/NF-kB ssGSEA', 'Anti-apoptotic (9-gene)': 'Anti-apoptotic (9-gene)',
     'RELA ulm (univariate LM)': 'RELA ulm activity'}
for r in rows('AUC_sensitivity'):
    if isinstance(r[0], str) and (r[0].startswith('LN_IC50 (') or r[0] == 'GDSC2 AUC (in-range)') and r[1] in m:
        pl = 'GDSC2 LN_IC50' if r[0].startswith('LN') else 'GDSC2 AUC'
        lo, hi = ci(r[5], r[2], 1)
        put(pl, 'Pooled, lineage-adjusted', m[r[1]], r[5], lo, hi, r[2])

# GLDS + lineage (GLDS sheet)
for r in rows('GLDS'):
    if isinstance(r[0], str) and r[0].startswith('oxaliplatin adjusted') and r[3] == 'GLDS + lineage':
        pl = {'oxaliplatin adjusted (GDSC2 LN_IC50)': 'GDSC2 LN_IC50',
              'oxaliplatin adjusted (GDSC2 AUC)': 'GDSC2 AUC',
              'oxaliplatin adjusted (PRISM AUC)': 'PRISM AUC',
              'oxaliplatin adjusted (CTRP AUC)': 'CTRPv2 AUC'}[r[0]]
        put(pl, 'Pooled, GLDS + lineage', r[2], r[5], r[6], r[7], r[4])

# AUC-derived GLDS + lineage (GLDS_definitions block D)
DM = {'TNFA/NF-κB ssGSEA': 'TNFA/NF-kB ssGSEA', 'RELA ULM activity': 'RELA ulm activity',
      'Anti-apoptotic 9-gene ssGSEA': 'Anti-apoptotic (9-gene)'}
for r in rows('GLDS_definitions'):
    if r[0] in ('AUC', 'lnIC50') and r[1] == 'PCA_AUC' and r[3] == 'GLDS + lineage':
        pl = 'GDSC2 AUC' if r[0] == 'AUC' else 'GDSC2 LN_IC50'
        put(pl, 'Pooled, GLDS (AUC) + lineage', DM[r[2]], r[7], r[8], r[9], r[4])
for pl in ('GDSC2 LN_IC50', 'GDSC2 AUC'):
    A[(pl, 'Pooled, GLDS (ln IC50) + lineage')] = A.pop((pl, 'Pooled, GLDS + lineage'))
PLATS = ['GDSC2 LN_IC50', 'GDSC2 AUC', 'PRISM AUC', 'CTRPv2 AUC']
PLAB = {'GDSC2 LN_IC50': 'GDSC2 ln IC50'}
SCOPES = ['Pooled', 'Pooled, lineage-adjusted', 'Pooled, GLDS + lineage', 'Bowel', 'Pancreas']

# ---------- panel B data: signature vs GLDS ----------
B = {}
for r in rows('GLDS'):
    if isinstance(r[0], str) and r[0].split(' (')[0] in ('GDSC2', 'PRISM', 'CTRP') and r[3] in ('marginal', 'lineage'):
        pl = {'GDSC2': 'GDSC2', 'PRISM': 'PRISM', 'CTRP': 'CTRPv2'}[r[0].split(' (')[0]]
        B.setdefault((pl, 'Lineage-adjusted' if r[3] == 'lineage' else 'Pooled'), {})[r[2]] = (r[5], r[6], r[7], r[4])

# ---------- panel C: cross-platform GLDS ----------
X = {}
for r in rows('GLDS'):
    if r[0] == 'cross-platform GLDS':
        a, b = r[2].replace('GLDS_', '').split(' vs ')
        X[(a, b)] = (r[5], r[4], r[8])

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.edgecolor': '#52514e',
                     'axes.linewidth': 0.6, 'xtick.color': '#52514e', 'ytick.color': '#0b0b0b'})
fig = plt.figure(figsize=(6.9, 9.1))
gs = fig.add_gridspec(3, 2, height_ratios=[2.7, 1, 1.05], width_ratios=[1.55, 1], hspace=0.52, wspace=0.42, left=0.31, right=0.985, top=0.95, bottom=0.05)
axA = fig.add_subplot(gs[0, :]); axB = fig.add_subplot(gs[1, 0]); axC = fig.add_subplot(gs[1, 1]); axD = fig.add_subplot(gs[2, :])

SCL = {'Pooled': 'All lines', 'Pooled, lineage-adjusted': 'Lineage-adjusted', 'Pooled, GLDS + lineage': 'GLDS + lineage',
       'Pooled, GLDS (ln IC50) + lineage': 'GLDS (ln IC50) + lineage', 'Pooled, GLDS (AUC) + lineage': 'GLDS (AUC) + lineage'}
def forest(ax, groups, data, xlabel):
    y = 0; ticks = []; labels = []; heads = []
    for g, scopes in groups:
        heads.append((y, PLAB.get(g, g) if 'PLAB' in globals() else g)); y -= 0.9
        for sc in scopes:
            if (g, sc) not in data: continue
            d = data[(g, sc)]
            for j, s in enumerate(SIGS):
                if s not in d: continue
                r, lo, hi, n = d[s]; yy = y + (1 - j) * 0.22
                ax.plot([lo, hi], [yy, yy], color=COL[s], lw=1.2, solid_capstyle='round')
                ax.plot(r, yy, MRK[s], color=COL[s], ms=4.6, mec='#fcfcfb', mew=0.6, zorder=3)
            nn = d[SIGS[0]][3] if SIGS[0] in d else list(d.values())[0][3]
            ticks.append(y); labels.append(f'{SCL.get(sc, sc)}  (n = {nn})'); y -= 1
        y -= 0.35
    ax.axvline(0, color='#52514e', lw=0.7)
    ax.set_yticks(ticks); ax.set_yticklabels(labels)
    for yy, g in heads:
        ax.text(-0.02, yy, g, transform=ax.get_yaxis_transform(), ha='right', va='center',
                fontweight='bold', fontsize=8.2)
    ax.set_ylim(y + 0.5, 0.6); ax.set_xlabel(xlabel)
    ax.grid(axis='x', color='#e4e3df', lw=0.5); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.tick_params(axis='y', length=0)

GSC = ['Pooled', 'Pooled, lineage-adjusted', 'Pooled, GLDS (ln IC50) + lineage', 'Pooled, GLDS (AUC) + lineage', 'Bowel', 'Pancreas']
forest(axA, [(p, GSC if p.startswith('GDSC2') else SCOPES) for p in PLATS], A,
       'Spearman ρ with oxaliplatin resistance (95% CI)')
axA.set_xlim(-0.65, 0.85)
axA.set_title('a   Signature–oxaliplatin association across platforms', loc='left', fontweight='bold', fontsize=9, x=-0.33, pad=24)
handles = [plt.Line2D([], [], marker=MRK[s], color=COL[s], lw=1.2, ms=5, label=LAB[s]) for s in SIGS]
axA.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.45, 1.005), ncol=3, frameon=False, fontsize=7.5, handletextpad=0.4, columnspacing=1.4)

forest(axB, [(p, ['Pooled', 'Lineage-adjusted']) for p in ['GDSC2', 'PRISM', 'CTRPv2']], B,
       'Spearman ρ with GLDS (95% CI)')
axB.set_xlim(-0.45, 0.75)
axB.set_title('b   Signature vs GLDS', loc='left', fontweight='bold', fontsize=9, x=-0.62)

names = ['GDSC2', 'PRISM', 'CTRP']
M = np.full((3, 3), np.nan)
for (a, b), (r, n, p) in X.items():
    i, j = names.index(a), names.index(b); M[i, j] = M[j, i] = r
cmap = matplotlib.colors.LinearSegmentedColormap.from_list('div', ['#eb6834', '#f3f2ee', '#2a78d6']); cmap.set_bad('#e4e3df')
axC.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=-1, vmax=1)
for i in range(3):
    for j in range(3):
        if i == j: txt = '—'
        else:
            key = (names[min(i, j)], names[max(i, j)]) if (names[min(i, j)], names[max(i, j)]) in X else (names[max(i, j)], names[min(i, j)])
            r, n, p = X[key]; txt = f'{r:.2f}\n(n = {n})'.replace('-', '−')
        axC.text(j, i, txt, ha='center', va='center', fontsize=6.8, color='#0b0b0b')
axC.set_xticks(range(3)); axC.set_yticks(range(3)); DN = ['GDSC2', 'PRISM', 'CTRPv2']; axC.set_xticklabels(DN); axC.set_yticklabels(DN)
axC.tick_params(length=0)
for sp in axC.spines.values(): sp.set_visible(False)
axC.set_title('c   GLDS between screens (ρ)', loc='left', fontweight='bold', fontsize=9, x=-0.33)

# ---------- panel D: TP53-MDM2 control vs NF-kB signature, same scale ----------
D = {}
SCR = {'GDSC2 LN_IC50': 'GDSC2 ln IC50', 'GDSC2 AUC': 'GDSC2 AUC', 'PRISM': 'PRISM AUC', 'CTRP DepMap': 'CTRPv2 AUC'}
for r in rows('Replication_summary'):
    if r[0] == 'B4 forest source' and r[2] in SCR and ((r[1] == 'TP53_mutant') or (r[1] == 'TNFA' and r[3] == 'oxaliplatin')):
        D[(SCR[r[2]], r[1], r[5])] = (r[9], r[11], r[12], r[6])
CD = {'TP53_mutant': '#7a52b3', 'TNFA': '#2a78d6'}
LD = {'TP53_mutant': 'TP53 mutation – MDM2-inhibitor resistance', 'TNFA': 'NF-κB signature – oxaliplatin resistance'}
y = 0; ticks = []; labs = []
for scr in ['GDSC2 ln IC50', 'GDSC2 AUC', 'PRISM AUC', 'CTRPv2 AUC']:
    for adj, mk in (('marginal', 'o'), ('lineage', 'D')):
        for j, b in enumerate(('TP53_mutant', 'TNFA')):
            r, lo, hi, n = D[(scr, b, adj)]; yy = y + (0.5 - j) * 0.3
            axD.plot([lo, hi], [yy, yy], color=CD[b], lw=1.2, solid_capstyle='round')
            axD.plot(r, yy, mk, color=CD[b], ms=4.4, mec='#fcfcfb', mew=0.6, zorder=3)
        ticks.append(y); labs.append(f"{scr}, {'marginal' if adj == 'marginal' else 'lineage-adjusted'}"); y -= 1
    y -= 0.4
axD.axvline(0, color='#52514e', lw=0.7)
axD.set_yticks(ticks); axD.set_yticklabels(labs); axD.tick_params(axis='y', length=0)
axD.set_ylim(y + 0.6, 0.7); axD.set_xlim(-0.45, 0.85)
axD.set_xlabel('Spearman ρ with drug resistance (95% CI)')
axD.grid(axis='x', color='#e4e3df', lw=0.5); axD.set_axisbelow(True)
for sp in ('top', 'right'): axD.spines[sp].set_visible(False)
axD.set_title('d   Positive control and NF-κB signature on a common scale', loc='left', fontweight='bold', fontsize=9, x=-0.33, pad=32)
hD = [plt.Line2D([], [], color=CD[b], lw=1.2, label=LD[b]) for b in ('TP53_mutant', 'TNFA')]
hD += [plt.Line2D([], [], marker='o', color='#52514e', lw=0, ms=4.4, label='marginal'), plt.Line2D([], [], marker='D', color='#52514e', lw=0, ms=4.2, label='lineage-adjusted')]
axD.legend(handles=hD, loc='lower center', bbox_to_anchor=(0.45, 1.0), ncol=2, frameon=False, fontsize=7, handletextpad=0.4, columnspacing=1.1)

fig.savefig(OUT + '.png', dpi=300, bbox_inches='tight', facecolor='white')
fig.savefig(OUT + '.pdf', bbox_inches='tight', facecolor='white')
print('ok')
