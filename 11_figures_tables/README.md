# 11_figures_tables

Code that draws the figures and builds the Supplementary Information tables from
`Supplementary_Data.xlsx`. It performs no analyses: every plotted or tabulated value is read
from the Supplementary Data workbook produced by steps 00–10 of this repository.

## Contents

| File | Output | Supplementary Data sheets read |
|---|---|---|
| `figures/fig1_study_design.py` | Figure 1 (study design) | none |
| `figures/fig2_gdsc2.py` | Figure 2 | Fig2a_3_SourceData, Fig2b_LN_IC50, AUC_sensitivity |
| `figures/fig3_replication.py` | Figure 3 (a–d) | Replication_platforms, AUC_sensitivity, GLDS, GLDS_definitions, Replication_summary |
| `figures/fig4_patient_tissue.py` | Figure 4 (a–e) | Fig4, GEO_statistics, Deconv_variance, SingleCell_GSE132465, SingleCell_decomposition |
| `figures/export_formats.py` | PNG (300 dpi), TIFF (600 dpi, LZW, RGB), EPS (vector) for any figure script | — |
| `si_tables/build_si_data.py` | `si_data.json`: formatted values of Supplementary Tables S1–S6 | TableS1, TableS1_AUC, TableS2, TableS3, Positive_controls, Replication_controls, Replication_summary, Matched_line_comparison, Phenotype_agreement, GLDS_definitions, Patient_pooled, SingleCell_decomposition |
| `si_tables/si_text.json` | table legends (prose) | — |
| `si_tables/build_si.js` | `Supplementary_Information.docx` (Tables S1–S6) | — |
| `make_all.sh` | runs everything above | — |

## Requirements

- Python 3.13 with the packages pinned in `requirements.txt` (matplotlib 3.11.2, numpy 2.5.3,
  pandas 3.0.5, scipy 1.18.1, openpyxl 3.1.5, Pillow 12.3.0)
- Node.js 22 with the `docx` package 9.8.1, pinned in `package.json` and `package-lock.json`
- DejaVu Sans font (matplotlib default)

This is a separate environment from the analysis environment in `environment/`. Set it up once in
this folder:

```bash
python3.13 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
npm ci
```

`make_all.sh` stops with a message if the `docx` package is missing.

The figures are pixel-identical to the published files only with the versions above. Other
matplotlib versions or fonts change text metrics, and therefore the canvas size of some figures by
a few pixels; the plotted values and the Supplementary Information text are unaffected.

## Usage

```bash
bash make_all.sh path/to/Supplementary_Data.xlsx out/
```

Writes `Figure1–4` as `.png`, `.tif` and `.eps`, and `Supplementary_Information.docx`, to `out/`.

## Check against the published files

With the published Supplementary Data workbook, the PNG files are pixel-identical to the figures in the
published manuscript and Supplementary Information, and every table value in the generated
Supplementary Information is identical to the published version.

## Notes

- Displayed values use half-up rounding to two decimals; non-zero confidence bounds below 0.005 are shown with three decimals; p values below 0.001 in scientific notation.
- EPS does not support transparency; semi-transparent markers and lines (Figure 2b) are blended with white in the EPS files only.
