"""Oxaliplatin response resolution and phenotype agreement between screens."""
import json, sys
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / '04_replication'))
import numpy as np
import pandas as pd
from scipy import stats
from phenotype_data import (ROOT, cohort, screens, prism_oxali_curves, ctrp_oxali_curves,
                            assay_doses, PRISM_TOP, CTRP_TOP)
from ah_common import corr

def dist(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    q25, q50, q75 = np.percentile(x, [25, 50, 75])
    return dict(n=int(len(x)), median=float(q50), q25=float(q25), q75=float(q75),
                iqr=float(q75-q25), minimum=float(x.min()), maximum=float(x.max()),
                sd=float(x.std(ddof=1)), iqr_median=float((q75-q25)/q50))

def pct(x, p):
    return float(np.percentile(np.asarray(x, float)[np.isfinite(x)], p))

def run():
    d = cohort()
    scr = screens()
    gd = pd.read_pickle(str(ROOT / "out/gdsc.pkl"))

    # ---- PRISM fitted-curve parameterization check against the stored AUC ----
    ox = prism_oxali_curves()
    doses = assay_doses()
    def predict(row, x):
        return row.lower_limit + (row.upper_limit-row.lower_limit)/(1+(x/row.ec50)**row.slope)
    preds = np.array([predict(r, doses) for r in ox.itertuples()])
    stored = ox.auc.to_numpy()
    integrations = dict(mean_doses=np.mean(preds, axis=1),
                        trapezoid_linear=np.trapezoid(preds, doses, axis=1)/(doses[-1]-doses[0]),
                        trapezoid_log=np.trapezoid(preds, np.log10(doses), axis=1)/(np.log10(doses[-1])-np.log10(doses[0])))
    fit_quality = {k: float(np.nanmax(np.abs(v-stored))) for k, v in integrations.items()}
    best = min(fit_quality, key=fit_quality.get)
    # Check of the four-parameter logistic on high-quality fits
    # of other compounds: fine-grid log-dose integration versus the stored AUC.
    sel = pd.read_pickle(str(ROOT / "out/prism_selected.pkl"))
    good = sel[(sel.r2 > 0.95)].dropna(subset=['lower_limit', 'upper_limit', 'slope', 'ec50'])
    grid = np.log10(np.linspace(doses[0], doses[-1], 20001))
    Pg = np.array([predict(r, 10**grid) for r in good.itertuples()])
    fine = np.trapezoid(Pg, grid, axis=1)/(grid[-1]-grid[0])
    rel = np.abs(fine-good.auc.to_numpy())/np.maximum(np.abs(good.auc.to_numpy()), 1e-9)
    validation = dict(curves=int(len(good)), median_relative_difference=float(np.median(rel)),
                      note='Stored PRISM AUC uses a release-own integration rule that differs for a minority of curves; the four-parameter logistic form is validated by the median agreement and by curve-shape checks on the oxaliplatin fits')
    assert validation['median_relative_difference'] < 0.05, validation

    # ---- Block A: resolution per screen ----
    A = []
    def auc_row(screen, endpoint, series, note):
        s = dist(series.dropna())
        A.append(dict(block='A', screen=screen, quantity='AUC distribution', endpoint=endpoint,
                     definition=note, n_lines=s['n'], within_range_count=None, within_range_fraction=None,
                     viability_median=None, viability_q25=None, viability_q75=None,
                     viability_p5=None, viability_p95=None, viability_le_0_5=None, viability_le_0_7=None,
                     viability_curves_evaluable=None, viability_curves_not_evaluable=None,
                     auc_median=s['median'], auc_q25=s['q25'], auc_q75=s['q75'], auc_iqr=s['iqr'],
                     auc_min=s['minimum'], auc_max=s['maximum'], auc_sd=s['sd'], auc_iqr_median=s['iqr_median']))
    def range_row(screen, endpoint, definition, n_lines, count, viability=None, evaluable=None, note=None):
        v = dist(viability) if viability is not None and len(viability) else None
        A.append(dict(block='A', screen=screen, quantity='Within-range resolution and top-dose viability',
                     endpoint=endpoint, definition=definition, note=note, n_lines=n_lines,
                     within_range_count=count, within_range_fraction=count/n_lines if n_lines else None,
                     viability_median=None if v is None else v['median'],
                     viability_q25=None if v is None else v['q25'],
                     viability_q75=None if v is None else v['q75'],
                     viability_p5=None if v is None else pct(viability, 5),
                     viability_p95=None if v is None else pct(viability, 95),
                     viability_le_0_5=None if v is None else float(np.mean(np.asarray(viability) <= 0.5)),
                     viability_le_0_7=None if v is None else float(np.mean(np.asarray(viability) <= 0.7)),
                     viability_curves_evaluable=evaluable, viability_curves_not_evaluable=None if evaluable is None else n_lines-evaluable,
                     auc_median=None, auc_q25=None, auc_q75=None, auc_iqr=None, auc_min=None, auc_max=None,
                     auc_sd=None, auc_iqr_median=None))
    # GDSC2 per DRUG_ID and averaged
    for drug, endpoint, top in [(1089, 'LN_IC50 (DRUG_ID 1089)', 10.0), (1806, 'LN_IC50 (DRUG_ID 1806)', 20.0)]:
        g = gd[gd.DRUG_ID.eq(drug)]
        range_row('GDSC2', endpoint,
                  f'Fitted LN_IC50 <= ln(MAX_CONC = {top:g} uM); curve reaches 50% viability within the tested range',
                  int(g.ModelID.nunique()), int((g.LN_IC50 <= np.log(g.MAX_CONC)).sum()),
                  viability=None, evaluable=None,
                  note='Viability at the highest tested concentration is not derivable from the public fitted-parameter data')
        auc_row('GDSC2', endpoint.replace('LN_IC50', 'AUC'), g.set_index('ModelID').AUC,
                'GDSC2 AUC on its own fitted scale')
    g1089 = gd[gd.DRUG_ID.eq(1089)].set_index('ModelID')
    g1806 = gd[gd.DRUG_ID.eq(1806)].set_index('ModelID')
    range_row('GDSC2', 'LN_IC50 (averaged 1089+1806)',
              'Averaged fitted LN_IC50 <= ln(10 uM), the lower top tested concentration', 71,
              int((d.LN_IC50 <= np.log(10)).sum()),
              note='Threshold at the lower top tested concentration (DRUG_ID 1089); the 1806 curves were tested to 20 uM')
    A.append(dict(block='A', screen='GDSC2', quantity='Within-range resolution and top-dose viability',
                  endpoint='LN_IC50 (averaged 1089+1806)',
                  definition='Averaged fitted LN_IC50 <= ln(20 uM), the higher top tested concentration',
                  note='Threshold at the higher top tested concentration (DRUG_ID 1806)',
                  n_lines=71, within_range_count=int((d.LN_IC50 <= np.log(20)).sum()),
                  within_range_fraction=float((d.LN_IC50 <= np.log(20)).mean()),
                  viability_median=None, viability_q25=None, viability_q75=None, viability_p5=None,
                  viability_p95=None, viability_le_0_5=None, viability_le_0_7=None,
                  viability_curves_evaluable=None, viability_curves_not_evaluable=None,
                  auc_median=None, auc_q25=None, auc_q75=None, auc_iqr=None, auc_min=None, auc_max=None,
                  auc_sd=None, auc_iqr_median=None))
    auc_row('GDSC2', 'AUC (averaged 1089+1806)', d.AUC, 'GDSC2 AUC on its own fitted scale')
    # PRISM
    ox = ox[ox.depmap_id.isin(d.index)]
    missing = int(ox[['lower_limit', 'upper_limit', 'slope', 'ec50']].isna().any(axis=1).sum())
    ok = ox.dropna(subset=['lower_limit', 'upper_limit', 'slope', 'ec50'])
    top_viability = pd.Series({r.depmap_id: predict(r, PRISM_TOP) for r in ok.itertuples()})
    low = np.array([predict(r, doses[0]) for r in ok.itertuples()])
    top = np.array([predict(r, PRISM_TOP) for r in ok.itertuples()])
    shape = dict(fraction_decreasing=float(np.mean(top < low)),
                 median_low_dose_viability=float(np.median(low)),
                 median_top_dose_viability=float(np.median(top)))
    assert shape['fraction_decreasing'] > 0.95, shape
    ic50_defined = ok.ic50.notna()
    primary = int((top_viability <= 0.5).sum())
    both = pd.concat([top_viability.rename('v'), ok.set_index('depmap_id').ic50.rename('ic50')], axis=1).dropna()
    agreement = float((both.v <= 0.5).eq(both.ic50 <= PRISM_TOP).mean())
    range_row('PRISM', 'AUC (oxaliplatin)',
              'Fitted four-parameter logistic evaluated at the highest tested concentration (10.2704 uM) <= 0.5',
              int(ox.depmap_id.nunique()), primary, viability=top_viability, evaluable=int(len(ok)),
              note=f'Fitted ic50 <= 10.2704 uM criterion: {int((ok.ic50 <= PRISM_TOP).sum())} of {int(ic50_defined.sum())} lines with a defined ic50; the two criteria agree for a fraction {agreement:.6g} of the {len(both)} lines where both are defined')
    auc_row('PRISM', 'AUC (oxaliplatin)', ok.set_index('depmap_id').auc, 'PRISM AUC on its own fitted scale')
    # CTRPv2 original
    cur = ctrp_oxali_curves()
    per_line = cur.groupby('ModelID').agg(pred_pv_high_conc=('pred_pv_high_conc', 'mean'),
                                          apparent_ec50_umol=('apparent_ec50_umol', 'mean'),
                                          auc=('area_under_curve', 'mean'))
    per_line = per_line.reindex(d.index).dropna(how='all')
    viable = per_line.pred_pv_high_conc.dropna()
    range_row('CTRPv2 original', 'AUC (oxaliplatin, curve fits)',
              'Fitted predicted viability at the highest tested concentration (66 uM) <= 0.5',
              int(per_line.auc.notna().sum()), int((viable <= 0.5).sum()),
              viability=viable, evaluable=int(viable.notna().sum()),
              note=f'Secondary quantity: mean fitted apparent EC50 <= 66 uM in {int((per_line.apparent_ec50_umol <= CTRP_TOP).sum())} of {int(per_line.apparent_ec50_umol.notna().sum())} lines; EC50 is a half-maximal-effect concentration and can lie within range for curves that never reach 50% viability')
    auc_row('CTRPv2 original', 'AUC (oxaliplatin, curve fits)', per_line.auc,
            'Mean experiment-level fitted AUC per line, original 2015 release scale')
    # CTRPv2 DepMap
    auc_row('CTRPv2 DepMap', 'AUC (oxaliplatin)', d.CTRP_AUC,
            'DepMap CTD^2 AUC matrix on its own scale; no curve parameters available, so within-range viability criteria are not derivable')

    # ---- Block B: pairwise oxaliplatin phenotype agreement ----
    vectors = {
        'GDSC2 ln IC50 (averaged)': d.LN_IC50,
        'GDSC2 AUC (averaged)': d.AUC,
        'GDSC2 1089 ln IC50': g1089.LN_IC50.reindex(d.index),
        'GDSC2 1089 AUC': g1089.AUC.reindex(d.index),
        'GDSC2 1806 ln IC50': g1806.LN_IC50.reindex(d.index),
        'GDSC2 1806 AUC': g1806.AUC.reindex(d.index),
        'PRISM AUC': ok.set_index('depmap_id').auc.reindex(d.index),
        'CTRPv2 DepMap AUC': d.CTRP_AUC,
        'CTRPv2 original AUC': per_line.auc.reindex(d.index),
    }
    B = []
    names = list(vectors)
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            z = pd.concat([vectors[names[i]].rename('a'), vectors[names[j]].rename('b')], axis=1).dropna()
            est = corr(z.assign(a=z.a), 'a', 'b')
            B.append(dict(block='B', screen_1=names[i], screen_2=names[j], n=est['n'],
                          rho=est['rho'], ci_low=est['ci_low'], ci_high=est['ci_high'], p=est['p'],
                          note='Spearman rho in shared cohort lines; Fisher z 95% CI (k=0); two-sided p'))
    triple = d.index[d.LN_IC50.notna() & d.AUC.notna()
                     & d.CTRP_AUC.notna()
                     & ok.set_index('depmap_id').auc.reindex(d.index).notna()]
    assert len(triple) == 41, len(triple)
    B3 = []
    for s1, s2 in [('GDSC2 AUC (averaged)', 'PRISM AUC'),
                   ('GDSC2 AUC (averaged)', 'CTRPv2 DepMap AUC'),
                   ('PRISM AUC', 'CTRPv2 DepMap AUC')]:
        z = pd.concat([vectors[s1].rename('a'), vectors[s2].rename('b')], axis=1).loc[triple].dropna()
        est = corr(z.assign(a=z.a), 'a', 'b')
        B3.append(dict(block='B', screen_1=s1, screen_2=s2, n=est['n'], rho=est['rho'],
                       ci_low=est['ci_low'], ci_high=est['ci_high'], p=est['p'],
                       note='Triple-overlap lines (41) with oxaliplatin AUC in all three screens'))

    # ---- Block C: MDM2-inhibitor phenotype agreement ----
    mdm2 = {
        'GDSC2 nutlin-3a ln IC50': scr['GDSC2 LN_IC50'].MDM2_PRIMARY.reindex(d.index),
        'GDSC2 nutlin-3a AUC': scr['GDSC2 AUC'].MDM2_PRIMARY.reindex(d.index),
        'PRISM idasanutlin AUC': scr['PRISM'].MDM2_PRIMARY.reindex(d.index),
        'CTRPv2 DepMap nutlin-3 AUC': scr['CTRP DepMap'].MDM2_PRIMARY.reindex(d.index),
        'CTRPv2 original nutlin-3 AUC': scr['CTRP original'].MDM2_PRIMARY.reindex(d.index),
    }
    C = []
    mnames = list(mdm2)
    for i in range(len(mnames)):
        for j in range(i+1, len(mnames)):
            z = pd.concat([mdm2[mnames[i]].rename('a'), mdm2[mnames[j]].rename('b')], axis=1).dropna()
            est = corr(z.assign(a=z.a), 'a', 'b')
            C.append(dict(block='C', screen_1=mnames[i], screen_2=mnames[j], n=est['n'],
                          rho=est['rho'], ci_low=est['ci_low'], ci_high=est['ci_high'], p=est['p'],
                          note='The MDM2 inhibitors differ between screens (nutlin-3a, idasanutlin, nutlin-3/rebemadlin); agreement is descriptive and not a like-for-like agent comparison'))
    result = dict(A=A, B=B, B_triple=B3, C=C,
                  prism_parameterization=dict(best_integration=best,
                                              max_abs_auc_difference=fit_quality[best],
                                              curves=int(len(ox)), missing_parameters=missing,
                                              validation=validation, curve_shape=shape),
                  triple_overlap_lines=len(triple))
    (ROOT/'phenotype_results.json').write_text(json.dumps(result, indent=2))
    return result

if __name__ == '__main__':
    r = run()
    print('A rows', len(r['A']), 'B pairs', len(r['B']), 'triple', len(r['B_triple']), 'C pairs', len(r['C']))
    print('PRISM parameterization check:', r['prism_parameterization'])
