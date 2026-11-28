"""Fetch publisher release metadata and verify the selected frozen file IDs."""
from pathlib import Path
import argparse
import hashlib
import json
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RELEASES = [
    (27993248, "work/depmap_release_metadata.json",
     ["OmicsExpressionProteinCodingGenesTPMLogp1.csv", "OmicsSomaticMutations.csv",
      "Model.csv", "CRISPRGeneEffect.csv", "CRISPRInferredModelGrowthRate.csv"]),
    (9393293, "data/sources/PRISM_release_metadata.json",
     ["secondary-screen-dose-response-curve-parameters.csv",
      "secondary-screen-replicate-collapsed-treatment-info.csv"]),
]


def digest(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    manifest = pd.read_csv(ROOT / "00_download/inputs_manifest.csv").set_index("file")
    receipts = []
    for article, relative, filenames in RELEASES:
        path = ROOT / relative
        url = f"https://api.figshare.com/v2/articles/{article}"
        if not args.verify_only:
            response = requests.get(url, timeout=(20, 90))
            response.raise_for_status()
            record = response.json()
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(record, indent=2))
        else:
            record = json.loads(path.read_text())
        assert int(record["id"]) == article
        files = {row["name"]: row for row in record["files"]}
        for filename in filenames:
            row = files[filename]
            expected = manifest.loc[filename]
            file_id = int(expected.url.rstrip("/").split("/")[-1])
            raw = ROOT / "data/raw" / filename
            assert row["id"] == file_id and row["size"] == int(expected.bytes), filename
            assert raw.stat().st_size == row["size"], filename
            assert digest(raw, "md5") == row["computed_md5"], filename
            assert digest(raw, "sha256") == expected.sha256, filename
            receipts.append(dict(article_id=article, file=filename, file_id=file_id,
                                 bytes=row["size"], md5=row["computed_md5"],
                                 sha256=expected.sha256, status="PUBLISHER_FILE_IDENTITY_VERIFIED"))
    (ROOT / "work/publisher_metadata_receipt.json").write_text(json.dumps(receipts, indent=2))
    print(json.dumps(receipts, indent=2))


if __name__ == "__main__":
    main()
