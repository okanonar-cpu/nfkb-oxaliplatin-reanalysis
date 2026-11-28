"""Retrieve the verified public annotation/source catalog, never shipped data.

Each file is first checked against its frozen identity: exact bytes, or for
the eight Ensembl alias JSON responses a canonical-JSON SHA (object-key order
is not meaningful; the two-record Mt2 lookup also ignores record order).

Three sources are live services whose files change between releases
(column if_changed in the manifest):
- Cellosaurus records: accepted when the accession and the MSI call used by
  the analysis match expected_content (records gain references over time).
- HGNC complete set and Ensembl alias lookups: accepted; the tables derived
  from them are checked against their frozen SHA-256 by source_tables.py.
All other sources must match exactly.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import sys
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "lib"))
from cellosaurus import accession, msi_call  # noqa: E402


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def identity(path, row):
    """True if the file matches its frozen identity."""
    if not path.is_file():
        return False
    if row.verification in {"canonical JSON", "canonical JSON records"}:
        try:
            value = json.loads(path.read_text())
        except (ValueError, UnicodeError):
            return False
        if row.verification == "canonical JSON records":
            if not isinstance(value, list) or not all(isinstance(x, dict) for x in value):
                return False
            value = sorted(value, key=lambda x: json.dumps(x, sort_keys=True, separators=(",", ":")))
        canonical = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
        return hashlib.sha256(canonical).hexdigest() == row.semantic_sha256
    return path.stat().st_size == int(row.bytes) and digest(path) == row.sha256


def used_content(path, row):
    """True if a changed live file still carries the content the analysis uses."""
    if not path.is_file() or row.if_changed == "stop":
        return False
    if row.verification == "Cellosaurus accession and MSI call":
        text = path.read_text(errors="replace")
        cvcl, call = [x.strip() for x in row.expected_content.split(";")]
        if accession(text) != cvcl:
            return False
        return call == "MSI call not used" or msi_call(text)[0] == call
    # HGNC and Ensembl: the derived tables are checked by source_tables.py.
    return path.stat().st_size > 0


def check(path, row):
    if identity(path, row):
        return "VERIFIED"
    if used_content(path, row):
        return "CHANGED_UPSTREAM_USED_CONTENT_OK"
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument("--outdir", type=Path, default=ROOT / "data/sources")
    args = parser.parse_args()
    manifest = pd.read_csv(ROOT / "00_download/public_sources_manifest.csv").fillna("")
    args.outdir.mkdir(parents=True, exist_ok=True)
    staging = ROOT / "work/source_download_staging"
    staging.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(total=2, backoff_factor=1)))
    receipts = []
    failures = []
    for row in manifest.itertuples(index=False):
        path = args.outdir / row.file
        receipt = dict(file=row.file, url=row.url, verification=row.verification)
        if check(path, row) != "VERIFIED" and not args.verify_only:
            candidate = staging / row.file
            try:
                with session.get(row.url, stream=True, timeout=(20, 240)) as response:
                    response.raise_for_status()
                    with candidate.open("wb") as handle:
                        for block in response.iter_content(1024 * 1024):
                            if block:
                                handle.write(block)
                if not check(candidate, row):
                    raise ValueError("Publisher payload differs from frozen identity")
                if check(candidate, row) == "VERIFIED" or not check(path, row):
                    shutil.copyfile(candidate, path)
            except (requests.RequestException, ValueError) as error:
                if not check(path, row):
                    failures.append(f"{row.file}: {error}")
        status = check(path, row)
        if status:
            receipt.update(status=status, received_bytes=path.stat().st_size,
                           received_sha256=digest(path))
        else:
            receipt.update(status="MISSING_OR_MISMATCH")
            if not any(x.startswith(row.file + ":") for x in failures):
                failures.append(row.file + ": missing or identity mismatch")
        receipts.append(receipt)
        print(row.file, receipt["status"], row.verification, flush=True)
    changed = [r["file"] for r in receipts if r["status"].startswith("CHANGED_UPSTREAM")]
    if changed:
        print("Changed upstream, used content accepted:", ", ".join(changed), flush=True)
    (ROOT / "work/public_sources_receipt.json").write_text(json.dumps(receipts, indent=2))
    if failures:
        raise SystemExit("\n".join(failures))


if __name__ == "__main__":
    main()
