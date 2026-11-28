"""Regenerate active Hallmark/DoRothEA/CollecTRI resources from public sources.

Pinned raw hashes detect source changes; the resource manifest checks the
exact exported bytes before installation. The OmniPath DoRothEA query is a live
service: a changed payload is accepted only if the exports derived from it
still match their frozen SHA-256 (the Zenodo CollecTRI record must match exactly).
Regulatory preprocessing implements the installed decoupler 2.2.0 resource
definitions, including confidence divisors and duplicate handling.
"""
from pathlib import Path
import argparse
import hashlib
import importlib.metadata
import json
import shutil
import subprocess
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
RAW_SOURCES = [
    dict(file="dorothea_omnipath_raw.tsv",
         url="https://omnipathdb.org/interactions/?genesymbols=1&datasets=dorothea&dorothea_levels=A,B,C&fields=dorothea_level&license=academic",
         bytes=2026239,
         sha256="3eb52fc66dec76f0503cdd728496089a80e22e237ad22b9380de04476b01e2c2",
         live=True),
    dict(file="CollecTRI_regulons.csv",
         url="https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv?download=1",
         bytes=4345649,
         sha256="4473c9189dd53dacc80297709ad1452dda1086a1cc2185f9a56146c261668701"),
]
ACTIVE = {
    "hallmark_gene_definitions.csv", "tnfa_genes_msigdbr.csv",
    "dorothea_decoupler22_AC.csv", "dorothea_RELA_NFKB1_frozen.csv",
    "collectri_RELA_frozen.csv",
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def retrieve(directory):
    receipts = []
    directory.mkdir(parents=True, exist_ok=True)
    for spec in RAW_SOURCES:
        path = directory / spec["file"]
        if not path.is_file() or sha(path) != spec["sha256"]:
            response = requests.get(spec["url"], timeout=(20, 180))
            response.raise_for_status()
            path.write_bytes(response.content)
        if path.stat().st_size == spec["bytes"] and sha(path) == spec["sha256"]:
            status = "PUBLIC_BYTES_VERIFIED"
        elif spec.get("live"):
            status = "CHANGED_UPSTREAM; derived exports checked"
            print(f"Live payload differs from the frozen bytes: {spec['file']}; "
                  "continuing, derived exports must match their frozen SHA-256", flush=True)
        else:
            raise ValueError(f"Public resource changed: {spec['url']}; stop, do not silently update")
        receipts.append(dict(spec, status=status, received_sha256=sha(path)))
    return receipts


def networks(public, output):
    # decoupler 2.2.0 op.dorothea rules, applied to the saved public payload.
    do = pd.read_csv(public / "dorothea_omnipath_raw.tsv", sep="\t")
    do = do[["source_genesymbol", "target_genesymbol", "is_stimulation",
             "is_inhibition", "consensus_direction", "consensus_stimulation",
             "consensus_inhibition", "dorothea_level"]]
    do = do.drop_duplicates(["source_genesymbol", "dorothea_level", "target_genesymbol"]).copy()
    do["dorothea_level"] = do.dorothea_level.str.split(";").str[0]
    mor = []
    for r in do.itertuples():
        if r.is_stimulation and r.is_inhibition:
            mor.append(1 if r.consensus_stimulation else -1)
        elif r.is_stimulation:
            mor.append(1)
        elif r.is_inhibition:
            mor.append(-1)
        else:
            mor.append(1)
    do["weight"] = [m / {"A": 1, "B": 2, "C": 3}[c]
                    for m, c in zip(mor, do.dorothea_level)]
    do = do.rename(columns={"source_genesymbol": "source",
                            "target_genesymbol": "target",
                            "dorothea_level": "confidence"})
    do = do[["source", "target", "weight", "confidence"]].sort_values("confidence")
    do = do[do.confidence.isin(["A", "B", "C"])]
    do = do.drop_duplicates(["source", "target"]).reset_index(drop=True)
    assert len(do) == 32286
    do.to_csv(output / "dorothea_decoupler22_AC.csv", index=False)
    sub = do[do.source.isin(["RELA", "NFKB1"])].copy()
    sub["sign"] = (sub.weight > 0).astype(int) * 2 - 1
    assert sub.source.value_counts().to_dict() == {"NFKB1": 250, "RELA": 243}
    sub[["source", "target", "sign", "weight", "confidence"]].to_csv(
        output / "dorothea_RELA_NFKB1_frozen.csv", index=False)
    # decoupler op.collectri filters missing records before edge deduplication.
    ct = pd.read_csv(public / "CollecTRI_regulons.csv")
    ct["resources"] = [
        ";".join(sorted(x.replace("_", "") for x in s.replace("CollecTRI", "").split(";") if x))
        for s in ct.resources
    ]
    ct["references"] = ct.references.str.replace("CollecTRI:", "", regex=False)
    ct = ct.dropna().drop_duplicates(["source", "target"])
    ct = ct[ct.source.isin(["RELA", "NFKB1"])].copy()
    ct["weight"] = ct.weight.astype(float)
    ct["sign"] = ct.weight.astype(int)
    assert ct.source.value_counts().to_dict() == {"RELA": 560, "NFKB1": 428}
    ct[["source", "target", "sign", "weight"]].to_csv(
        output / "collectri_RELA_frozen.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=ROOT / "data")
    parser.add_argument("--verify-only", action="store_true",
                        help="Verify existing exports; no public retrieval or generation")
    args = parser.parse_args()
    manifest = pd.read_csv(ROOT / "00_download/resources_manifest.csv")
    manifest = manifest[manifest.file.isin(ACTIVE)]
    assert set(manifest.file) == ACTIVE
    receipts = []
    if not args.verify_only:
        assert importlib.metadata.version("decoupler") == "2.2.0"
        public = ROOT / "data/sources"
        receipts.extend(retrieve(public))
        staging = ROOT / "work/resource_staging"
        staging.mkdir(parents=True, exist_ok=True)
        networks(public, staging)
        subprocess.run(["Rscript", "00_download/hallmark_resources.R", str(staging)],
                       cwd=ROOT, check=True)
        for row in manifest.itertuples(index=False):
            generated = staging / row.file
            if sha(generated) != row.sha256:
                raise ValueError(f"Regenerated resource differs from frozen definition: {row.file}")
        args.outdir.mkdir(parents=True, exist_ok=True)
        for row in manifest.itertuples(index=False):
            shutil.copyfile(staging / row.file, args.outdir / row.file)
    for row in manifest.itertuples(index=False):
        path = args.outdir / row.file
        if sha(path) != row.sha256:
            raise ValueError(f"Resource verification failed: {row.file}")
        receipts.append(dict(file=row.file, bytes=path.stat().st_size,
                             sha256=sha(path), status="EXPORTED_BYTES_VERIFIED"))
    (ROOT / "work").mkdir(exist_ok=True)
    (ROOT / "work/resource_regeneration_receipt.json").write_text(json.dumps(receipts, indent=2))
    print(json.dumps(receipts, indent=2))


if __name__ == "__main__":
    main()
