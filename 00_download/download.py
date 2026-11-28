"""Retrieve supported raw inputs and verify the complete raw-file manifest.

Usage (from the repository root):
    python 00_download/download.py

Reads 00_download/inputs_manifest.csv and places every file under
data/raw/. Each file is verified against its recorded SHA-256.

No source data files are shipped. The Raphael journal supplement is retrieved
from the verified publisher URL. The custom DepMap CTRP export remains a
separately staged input without a verified direct URL.
"""
import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
RAW = REPO / "data" / "raw"
MANIFEST = HERE / "inputs_manifest.csv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    failures = []
    receipt = []
    staging = REPO / "work/raw_download_staging"
    staging.mkdir(parents=True, exist_ok=True)
    with open(MANIFEST, newline="") as f:
        rows = list(csv.DictReader(f))

    for row in rows:
        name, fname, url, release, digest = (
            row["dataset"], row["file"], row["url"], row["release"], row["sha256"],
        )
        target = RAW / fname
        if target.exists() and sha256(target) == digest:
            if row.get("bytes") and target.stat().st_size != int(row["bytes"]):
                raise ValueError(f"Manifest byte count disagrees with matching SHA: {fname}")
            print(f"[ok] {fname} (already present, checksum verified)")
            receipt.append(dict(file=fname, bytes=target.stat().st_size,
                                sha256=digest, status="STAGED_BYTES_VERIFIED"))
            continue
        if args.verify_only:
            failures.append(f"{fname}: staged input missing or checksum mismatch")
            continue
        if fname == "Drug_sensitivity_AUC_(CTD^2)_subsetted.csv":
            failures.append(f"{fname}: place the DepMap custom download 'Drug sensitivity AUC (CTD^2)' "
                            "with the manifest checksum in data/raw/ (see README); "
                            "no direct file URL is available.")
            continue
        candidate = staging / fname
        if not url.startswith("https://"):
            failures.append(f"{fname}: manifest requires an explicit HTTPS data URL")
            continue
        print(f"[get] {fname} <- {url}")
        rc = subprocess.run(
            ["curl", "-L", "--fail", "--retry", "5", "--retry-all-errors",
             "-o", str(candidate), url],
        ).returncode
        if rc != 0:
            failures.append(f"{fname}: download failed (rc={rc})")
            continue
        got = sha256(candidate)
        if got != digest:
            failures.append(f"{fname}: checksum mismatch\n  expected {digest}\n  got      {got}")
        else:
            if row.get("bytes") and candidate.stat().st_size != int(row["bytes"]):
                raise ValueError(f"Manifest byte count disagrees with matching SHA: {fname}")
            shutil.copyfile(candidate, target)
            print(f"[ok] {fname} ({release})")
            receipt.append(dict(file=fname, bytes=target.stat().st_size,
                                sha256=digest, status="RETRIEVED_BYTES_VERIFIED"))

    (REPO / "work/raw_input_receipt.json").write_text(json.dumps(
        dict(files=receipt, failures=failures), indent=2))
    if failures:
        print("\nFAILURES:")
        for msg in failures:
            print(" -", msg)
        sys.exit(1)
    print("\nAll inputs present and verified.")


if __name__ == "__main__":
    main()
