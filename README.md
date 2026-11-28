# NF-κB activity and oxaliplatin resistance: analysis code

Code for the reanalysis of public data reported in *Basal transcriptomic NF-κB
activity is not a consistent marker of oxaliplatin resistance across drug
screens and varies with composition in tumor tissue*. The workflow downloads
the public inputs, verifies them against pinned checksums, runs all analyses
and writes `Supplementary_Data.xlsx`. A separate step draws the figures and
builds the Supplementary Information tables from that workbook.

Definitions of all analyses are given in the Supplementary Methods; section
S11 lists the details that affect values beyond rounding.

## Contents

| Folder | Content |
|---|---|
| `00_download` | Download and checksum verification of the public inputs; regulon and gene-set resources; helper tables |
| `01_cohort_scores` | DepMap cell-line cohort and NF-κB scores (GSVA ssGSEA) |
| `02_gdsc2_primary` | Primary GDSC2 association, AUC analysis, regulon activities, gene-set overlap |
| `03_specificity_glds` | General level of drug sensitivity (GLDS), drug panels, Hallmark benchmark |
| `04_replication` | PRISM and CTRPv2 replication, positive controls, phenotype agreement, assay conditions, MSI |
| `05_protein_dependency` | CCLE RPPA and proteomics, RELA dependency, pan-cancer RPPA control |
| `06_geo` | GEO patient cohorts, consensus molecular subtypes, CPTAC proteomics |
| `07_single_cell` | GSE132465 single-cell atlas: AUCell, pseudobulk, dissociation and composition analyses |
| `08_tcga` | TCGA PAAD and COADREAD: sample sets, ESTIMATE variance partitioning, RPPA |
| `09_controls` | DepMap TP53 classification for the TP53–MDM2-inhibitor control |
| `10_assemble` | Assembly of `Supplementary_Data.xlsx` and its layout (titles, headers, notes) |
| `11_figures_tables` | Figures 1–4 and Supplementary Information tables, from `Supplementary_Data.xlsx` |
| `lib` | Shared statistics and output helpers |
| `environment` | Locked Conda, Python and R environments |

`workflow.py` lists every stage in execution order; `run_all.sh` is the entry point.

## Environment

Linux x86-64, Python 3.11.13 and R 4.4.2 with locked package versions
(GSVA 2.0.0, msigdbr 26.1.1, tidyestimate 1.1.0, CMScaller 2.0.1,
decoupler 2.2.0, NumPy 2.4.6, pandas 2.3.3, SciPy 1.17.1, statsmodels 0.15.0).

```bash
conda create --name nfkb-reanalysis --file environment/conda-linux-64.explicit.lock
conda activate nfkb-reanalysis
uv pip sync --python "$(which python)" --require-hashes environment/requirements.lock
Rscript environment/bootstrap_renv.R bootstrap
R_LIBS_USER="$PWD/bootstrap" Rscript environment/restore.R rlib
python environment/validate_python.py
```

`environment/validate_python.py` checks the Python versions against the lock
and stops if Bottleneck or numexpr is installed (they replace pandas' own
routines and change the last floating-point digits); `run_all.sh` repeats this
check as its first stage. `environment/bootstrap_renv.R` installs renv 1.3.1
by version (from CRAN or the CRAN archive), the version
`environment/restore.R` expects. `environment/Makevars` handles a compiler
setting needed by one Bioconductor 3.20 dependency. CMScaller is installed
from the commit recorded in `environment/renv.lock`.
`environment/environment.yml` is a portable alternative; solving it again may
select different native builds.

## Input data

All inputs are public. File names, sources, releases, byte counts and SHA-256
checksums are listed in `00_download/inputs_manifest.csv`,
`00_download/public_sources_manifest.csv` and
`00_download/cptac_raw_manifest.csv`. Raw data are not included in this
repository. Every input is checked against its checksum before any analysis
runs, and the workflow stops on a mismatch. Four sources are live services
whose files change between releases, so a changed file is accepted only if the
content the analysis uses is unchanged: Cellosaurus records (accession and MSI
call), the HGNC complete set and eight Ensembl alias lookups (the derived
gene-mapping tables must match their frozen SHA-256), and the OmniPath
DoRothEA query (the derived regulon files must match their frozen SHA-256).
The GDC project lists used to split COADREAD are checked against the published
counts (611 patients: 451 COAD, 160 READ). Text copied from Cellosaurus
records into `Line_annotations` (`Cellosaurus_raw`) can gain references in
later Cellosaurus releases.

Most inputs are downloaded automatically. Three need a manual step:

1. **CTRPv2 AUC matrix from DepMap** (`Drug_sensitivity_AUC_(CTD^2)_subsetted.csv`,
   SHA-256 `c0e7fd33eb37464c7093de98cc659056ae7c7bcd63f72f745efac9acf8039c2b`).
   This is a custom download of the dataset "Drug sensitivity AUC (CTD^2)"
   from the DepMap portal (https://depmap.org/portal/; custom downloads), and
   no direct file URL exists. Place it in `data/raw/`. A later download of
   the same dataset differed from this file in compound coverage (544 instead
   of 545 compounds) and in the number of written decimals, so it does not
   pass the checksum; the checksummed file is needed to reproduce the
   CTRPv2 results exactly.
2. **CPTAC proteomics from the Proteomic Data Commons** (PDC000270 and
   PDC000116). Downloading requires acceptance of the PDC data-use terms;
   pass `--accept-pdc-dua` only after you have accepted them. See
   `00_download/CPTAC_RETRIEVAL.md` for the queries and the alternative
   manual retrieval.
3. **Firewalled or rate-limited publisher sites.** If an automatic download
   fails, download the file from the URL in the manifest, place it in
   `data/raw/` under the manifest name and run with `--skip-download`.

## Running the analysis

```bash
bash run_all.sh --dry-run                    # list all stages
bash run_all.sh --accept-pdc-dua             # download, verify and run everything
bash run_all.sh --skip-download              # use inputs already placed in data/raw
```

The full run takes about 40 minutes on a 2-thread setting
(`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` default to 2
in `run_all.sh`). Output:

- `Supplementary_Data.xlsx` in the repository root;
- per-stage logs in `work/logs/` and a run receipt with return codes and
  run times in `work/workflow_receipt.json`;
- intermediate files in `work/`.

Each stage writes its result cells to `work/results/<sheet>.csv`;
`10_assemble/assemble.py` combines them into the workbook, and
`10_assemble/layout.py` places the rows, adds sheet titles, column headers
and notes (`layout_labels.csv`) and harmonizes spelling. The layout step
changes no numeric value. Generated files and environments are listed in
`.gitignore`.

## Figures and Supplementary Information tables

```bash
bash 11_figures_tables/make_all.sh Supplementary_Data.xlsx out/
```

This writes Figures 1–4 (PNG, TIFF, EPS) and `Supplementary_Information.docx`
to `out/`. This step uses its own Python 3.13 and Node.js environment
(`11_figures_tables/requirements.txt`, `package.json`, `package-lock.json`);
setup and details are in `11_figures_tables/README.md`.

## Reproducibility

- Random procedures use seed 20261030 (NumPy `default_rng` in Python,
  `set.seed` in R); CMScaller uses seed 42.
- Cell-line ssGSEA scores and regulon activities are computed on all 1,673
  expression-profiled DepMap lines and then restricted to each analysis, as
  described in Supplementary Methods S3 and S11.
- With the pinned inputs and the locked environment the workflow reproduces
  the published `Supplementary_Data.xlsx` cell for cell on the same processor
  family (verified twice on Intel x86-64). On another processor family the
  bundled OpenBLAS selects different kernels, so values can differ in the last
  floating-point digits: in an independent run on AMD x86-64 (WSL2), 2,436
  cells differed. All differences given here are relative: at most 3e-12,
  except the GLDS resampling summaries in `GLDS_definitions` (up to 3e-5
  relative), the mean-rank R² values in `MeanRank_sensitivity` (up to 7e-6
  relative) and the ESTIMATE scores in `Fig4` (up to 9e-9 relative, below
  1e-4 absolute on scores of about 9,000); no reported value changed.
  Different library versions or thread settings can have the same effect.
- GLDS line bootstrap and compound split-half resampling use a fixed (sorted)
  line and compound order, so their results do not depend on the row order of
  upstream tables.

## Optional input check

`00_download/verify_public_identities.py` downloads the public inputs again
and compares them with the pinned checksums without writing analysis inputs.

## License

The code in this repository is released under the MIT License (`LICENSE`).
The public input data are not part of the repository and remain subject to the
terms of their providers (DepMap, GDSC, PRISM, CTD², GEO, GDC/TCGA, CPTAC/PDC,
LinkedOmics, MSigDB).
