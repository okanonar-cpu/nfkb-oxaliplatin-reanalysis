"""Export this-run phenotype analyses into the layout-only cell contract."""
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))
from sheet_output import Sheet

def main():
    r=json.loads((ROOT/'work/phenotype_results.json').read_text())
    s=Sheet('Phenotype_agreement')
    afields=['screen','endpoint','quantity','definition','note','n_lines','within_range_count','within_range_fraction',
             'viability_median','viability_q25','viability_q75','viability_p5','viability_p95','viability_le_0_5',
             'viability_le_0_7','viability_curves_evaluable','viability_curves_not_evaluable','auc_median','auc_q25',
             'auc_q75','auc_iqr','auc_min','auc_max','auc_sd','auc_iqr_median']
    for rn,rec in enumerate(r['A'],8):s.row(rn,[rec.get(k) for k in afields])
    fields=['block','screen_1','screen_2','n','rho','ci_low','ci_high','p','note']
    for rn,rec in enumerate(r['B']+r['B_triple'],26):s.row(rn,[rec.get(k) for k in fields])
    for rn,rec in enumerate(r['C'],68):s.row(rn,[rec.get(k) for k in fields])
    s.save()
if __name__=='__main__':main()
