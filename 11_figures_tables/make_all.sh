#!/usr/bin/env bash
# Build all figures (PNG/TIFF/EPS) and Supplementary_Information.docx from Supplementary_Data.xlsx.
# Usage: bash make_all.sh path/to/Supplementary_Data.xlsx [output_dir]
set -euo pipefail
SD="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
OUT="${2:-out}"; mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
HERE="$(cd "$(dirname "$0")" && pwd)"
if ! (cd "$HERE/si_tables" && node -e "require.resolve('docx')" >/dev/null 2>&1); then
  echo "Node package docx not found: run 'npm ci' in $HERE (see README.md)" >&2; exit 1
fi
WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
X="$HERE/figures/export_formats.py"
python3 "$X" "$HERE/figures/fig1_study_design.py"    Figure1  "$OUT" x
python3 "$X" "$HERE/figures/fig2_gdsc2.py"           Figure2  "$OUT" "$SD" x
python3 "$X" "$HERE/figures/fig3_replication.py"     Figure3  "$OUT" "$SD" x
python3 "$X" "$HERE/figures/fig4_patient_tissue.py"  Figure4  "$OUT" "$SD" x
python3 "$HERE/si_tables/build_si_data.py" "$SD" "$HERE/si_tables/si_text.json" "$WORK/si_data.json"
node "$HERE/si_tables/build_si.js" "$WORK/si_data.json" "$OUT/Supplementary_Information.docx"
echo "done: $OUT"
