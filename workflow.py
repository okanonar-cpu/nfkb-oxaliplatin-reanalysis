"""Run all analysis stages in dependency order and assemble Supplementary_Data.xlsx.

Each stage runs as a separate process; a non-zero return code stops the workflow.
Logs are written to work/logs and a run receipt to work/workflow_receipt.json.
"""
from pathlib import Path
import argparse
import json
import shlex
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
# Stages that write the same sheet run after every stage they depend on.
STAGES = [
    ("cohort", "Rscript", "01_cohort_scores/cohort_ssgsea.R"),
    ("regulons", "python", "02_gdsc2_primary/regulons_assoc.py"),
    ("replication_inputs", "python", "04_replication/build_cohort.py"),
    ("binary_tp53", "python", "09_controls/tp53_wt_mutant.py"),
    ("msi", "python", "04_replication/msi_annotations.py"),
    ("glds_inputs", "python", "03_specificity_glds/build_glds_inputs.py"),
    ("primary", "python", "02_gdsc2_primary/primary_sheets.py"),
    ("auc", "python", "02_gdsc2_primary/auc_sensitivity.py"),
    ("glds_stability", "python", "03_specificity_glds/glds_stability.py"),
    ("glds_definitions", "python", "03_specificity_glds/analyse.py"),
    ("glds_panel", "python", "03_specificity_glds/glds_panel_replication.py"),
    ("glds_sensitivity", "python", "03_specificity_glds/glds_sensitivity_sheet.py"),
    ("hallmark_null", "python", "03_specificity_glds/benchmark_null.py"),
    ("phenotype_analysis", "python", "04_replication/phenotype_analysis.py"),
    ("phenotypes", "python", "04_replication/phenotype_sheets.py"),
    ("replication_controls", "python", "04_replication/replication_controls.py"),
    ("matched_lines", "python", "04_replication/matched_line_comparison.py"),
    ("assay_conditions", "python", "04_replication/assay_conditions.py"),
    ("protein_dependency", "python", "05_protein_dependency/protein_dependency.py"),
    ("pancancer_scores", "Rscript", "05_protein_dependency/score_pancancer.R"),
    ("pancancer_statistics", "python", "05_protein_dependency/pancancer_control.py"),
    ("protein_tables", "python", "05_protein_dependency/proteomics_sheets.py"),
    ("geo_preprocessing", "python", "06_geo/geo_preprocess.py"),
    ("geo_scores", "Rscript", "06_geo/geo_scores.R"),
    ("geo_rela", "python", "06_geo/geo_scores_py.py"),
    ("cms", "Rscript", "06_geo/cms_ntp.R"),
    ("geo_statistics", "python", "06_geo/geo_statistics.py"),
    ("gene_overlap", "python", "02_gdsc2_primary/gene_overlap.py"),
    ("cptac_load", "python", "06_geo/rela_cptac_main.py"),
    ("cptac_unadjusted", "python", "06_geo/rela_cptac_stage2.py"),
    ("cptac_estimate", "Rscript", "06_geo/s6_cptac_estimate.R"),
    ("cptac_composition", "python", "06_geo/rela_cptac_stage3.py"),
    ("cptac_models", "python", "06_geo/rela_cptac_stage4.py"),
    ("cptac_paired", "python", "06_geo/cptac_paired.py"),
    ("cptac_activity", "python", "06_geo/rela_cptac_stage5.py"),
    ("cptac_diagnostics", "python", "06_geo/rela_cptac_stage6.py"),
    ("singlecell_scores", "python", "07_single_cell/singlecell_scores.py"),
    ("singlecell_primary", "python", "07_single_cell/singlecell_sheets.py"),
    ("singlecell_sensitivities", "python", "07_single_cell/run_singlecell.py"),
    ("singlecell_extra_sheets", "python", "07_single_cell/sc_sheet_extras.py"),
    ("table_s3", "python", "05_protein_dependency/table_s3.py"),
    ("tcga_samples", "python", "08_tcga/tcga_samples.py"),
    ("tcga_pathology", "python", "08_tcga/paad_analysis_sets.py"),
    ("tcga_matrices", "python", "08_tcga/tcga_matrices.py"),
    ("tcga_scores", "Rscript", "08_tcga/tcga_scores.R"),
    ("tcga_statistics", "python", "08_tcga/tcga_statistics.py"),
    ("tcga_implementation", "python", "08_tcga/implementation_crosscheck.py"),
    ("tcga_sheets", "python", "08_tcga/tcga_sheets.py"),
    ("cptac_combined_sheets", "python", "06_geo/cptac_sheets.py"),
    ("assemble", "python", "10_assemble/assemble.py"),
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dry-run", action="store_true", help="Check script paths and print commands only")
    p.add_argument("--skip-download", action="store_true",
                   help="Use raw inputs already staged in data/raw (checksums are still verified)")
    p.add_argument("--accept-pdc-dua", action="store_true",
                   help="Confirm that you have accepted the PDC data-use terms (required to download PDC files)")
    a = p.parse_args()
    commands = []
    commands.append(("python_environment", [
        sys.executable, "environment/validate_python.py"]))
    commands.append(("raw_inputs", [
        sys.executable, "00_download/download.py",
        *(["--verify-only"] if a.skip_download else [])]))
    commands.append(("cptac_inputs", [
        sys.executable, "00_download/cptac_inputs.py",
        *([] if a.skip_download else ["--download-public"]),
        *(["--accept-pdc-dua"] if a.accept_pdc_dua and not a.skip_download else [])]))
    commands.append(("public_sources", [
        sys.executable, "00_download/download_sources.py",
        *(["--verify-only"] if a.skip_download else [])]))
    commands.append(("regenerate_resources", [
        sys.executable, "00_download/build_resources.py"]))
    commands.append(("publisher_metadata", [
        sys.executable, "00_download/public_metadata.py"]))
    commands.append(("source_helper_tables", [
        sys.executable, "00_download/source_tables.py"]))
    for name, language, script in STAGES:
        if not (ROOT / script).is_file():
            raise FileNotFoundError(script)
        commands.append((name, [sys.executable if language == "python" else language, script]))
    if a.dry_run:
        for name, cmd in commands:
            print(name + ": " + shlex.join(cmd))
        return
    (ROOT / "work/results").mkdir(parents=True, exist_ok=True)
    logs = ROOT / "work/logs"
    logs.mkdir(parents=True, exist_ok=True)
    receipt = []
    for name, cmd in commands:
        print(f"== {name} ==", flush=True)
        start = time.monotonic()
        result = subprocess.run(cmd, cwd=ROOT, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (logs / f"{name}.log").write_text(result.stdout)
        print(result.stdout[-2500:], flush=True)
        receipt.append(dict(stage=name, command=cmd, returncode=result.returncode,
                            elapsed_seconds=time.monotonic() - start))
        (ROOT / "work/workflow_receipt.json").write_text(json.dumps(receipt, indent=2))
        result.check_returncode()
    print("Workbook written: Supplementary_Data.xlsx")


if __name__ == "__main__":
    main()
