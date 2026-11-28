# CPTAC input retrieval and pinned byte identities

No PDC or LinkedOmics data files are included in this repository.
`cptac_raw_manifest.csv` gives every filename, exact byte count, SHA-256,
URL or GraphQL query, and JSON serialization rule.

## Required inputs

The current producers require **13 files / 235,295,199 uncompressed bytes**:

* Nine public LinkedOmics inputs: **196,557,002 bytes**. RNA, clinical tables,
  and site-level phosphoproteomics for the exact PDAC and COAD cohorts.
  Live downloads on 2026-11-19 matched the pinned sizes and SHA-256 values.
* Four PDC inputs: **38,738,197 bytes**. Proteome matrices and case/aliquot maps
  for PDC000270 (PDAC) and PDC000116 (COAD). Live downloads on 2026-11-20,
  after acceptance of the PDC data-use terms, matched the pinned byte counts
  and SHA-256 values.

Eight further PDC files listed in the manifest are optional and not used.
In particular, the PDC000271/PDC000117 phosphoproteome matrices are **not**
substitutes for the LinkedOmics RELA site-level inputs.

## Commands

Run from the repository root:

```bash
# Fetch only public LinkedOmics files and verify all required staged inputs.
# This stops if the required PDC matrices/maps have not been staged.
python 00_download/cptac_inputs.py --download-public

# After the person running this command has read and accepted PDC data-use
# terms through the PDC portal and met institutional requirements:
python 00_download/cptac_inputs.py --download-public --accept-pdc-dua

# Offline verification of all staged required files:
python 00_download/cptac_inputs.py

```

The PDC portal is https://pdc.cancer.gov/pdc/ and the API endpoint is
https://pdc.cancer.gov/graphql. No token or credential is stored or shipped.
`--accept-pdc-dua` is an explicit confirmation by the person running the
command; it is not enabled automatically by `run_all.sh`. The entry point
accepts `--accept-pdc-dua` and forwards it only when downloads are enabled.

Alternatively, run the exact GraphQL queries in the manifest in the PDC
interface and serialize the selected response fields exactly as specified:

* `quantDataMatrix`: save the field value using Python `json.dump(value)`.
* `case`: save the field value using Python `json.dump(value)`.
* Optional `study`: save its first record with `json.dump(value[0], indent=1)`.

Place the manifest-named files in `work/cptac/`. Filenames, uncompressed byte
counts and SHA-256 must match before any statistical producer is started.
Do not rename a different study, substitute gene-level phosphoproteomics for
site-level phosphoproteomics, or silently accept changed publisher content.
The helper leaves a mismatch explicit and does not overwrite a verified input.

## LinkedOmics selection

PDAC download page: https://linkedomics.org/data_download/CPTAC-PDAC/

* RNAseq, gene level, RSEM upper-quartile log2(TPM-like value + 1), tumor/normal.
* Phosphoproteome, **site level**, median-normalized abundance, tumor/normal.
* Clinical table `clinical_table_140.tsv`.

COAD download page: https://linkedomics.org/cptac-colon/

* UNC RNAseq RSEM upper-quartile log2 values.
* PNNL phosphoproteomics, **site level**, tumor and normal TMT log-ratio files.
* The prospective CPTAC COAD clinical table.

Use the manifest's exact file URLs rather than a similarly named pan-cancer
release. Gzip sources are decompressed without changing the text bytes.
Landing-page sample counts can exclude reference columns; downstream sample
identity and pairing are determined from the actual verified files.

## Remaining limitation

The pinned input hashes describe the analysis inputs.
They do not freeze the publisher API. If PDC currently returns different
matrix values, sample ordering, metadata ordering, or serialization bytes,
stop and document the difference; do not update hashes merely to pass a check.
