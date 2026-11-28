"""Build the dissociation-signature and dose helper tables from verified sources.

Only the published supplementary tables, author CSV, Ensembl orthology/aliases,
HGNC and the Hallmark resource are read. The derived tables are checked against
their frozen SHA-256 in sources_manifest.csv; this is the identity check for
the live HGNC and Ensembl alias sources (see download_sources.py).
"""
from pathlib import Path
import argparse
import hashlib
import json
import re
import subprocess
import zipfile
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def canonicalizer(hgnc):
    current = set(hgnc.symbol)
    aliases = {}
    for row in hgnc.itertuples(index=False):
        for alias in (row.prev_symbol + "|" + row.alias_symbol).split("|"):
            if alias:
                aliases.setdefault(alias, set()).add(row.symbol)
    def canonical(gene):
        if gene in current:
            return gene
        choices = aliases.get(gene, set())
        return next(iter(choices)) if len(choices) == 1 else gene
    return canonical


def build(sources, resources, output):
    output.mkdir(parents=True, exist_ok=True)
    text_path = output / "van_den_Brink_supplement.txt"
    subprocess.run(["pdftotext", "-layout", str(sources / "van_den_Brink_supplement.pdf"),
                    str(text_path)], check=True)
    text = text_path.read_text()
    assert "10.1038/nmeth.4437" in text
    block = text.split("Supplementary table 5.")[1].split("Supplementary table 6.")[0]
    mouse = [line.strip() for line in block.splitlines()
             if re.fullmatch(r"\s*[A-Za-z0-9-]+\s*", line) and line.strip() != "change"]
    assert len(mouse) == 140 and len(set(mouse)) == 140
    ortho = pd.read_csv(sources / "ensembl_human_mouse_orthology.tsv",
                        sep="\t", dtype=str).fillna("")
    mappings = []
    for gene in mouse:
        selected = ortho[ortho["Mouse gene name"].eq(gene)]
        ids = []
        alias_file = sources / f"ensembl_alias_{gene}.json"
        if selected.empty and alias_file.exists():
            aliases = json.loads(alias_file.read_text())
            ids = [row["id"] for row in aliases if row.get("type") == "gene"]
            if len(ids) == 1:
                selected = ortho[ortho["Mouse gene stable ID"].eq(ids[0])]
        if selected.empty:
            mappings.append(dict(mouse_original=gene, mouse_id="", mouse_current="",
                                 human_id="", human_symbol="", orthology_type="",
                                 status="no orthology record", alias_ids=";".join(sorted(ids))))
        else:
            for _, row in selected.iterrows():
                typ = row["Mouse homology type"]
                mappings.append(dict(mouse_original=gene,
                                     mouse_id=row["Mouse gene stable ID"],
                                     mouse_current=row["Mouse gene name"],
                                     human_id=row["Gene stable ID"],
                                     human_symbol=row["Gene name"], orthology_type=typ,
                                     status="included" if typ == "ortholog_one2one"
                                     else "excluded non-one-to-one", alias_ids=""))
    mapping = pd.DataFrame(mappings)
    assert len(mapping) == 142
    assert mapping.status.value_counts().to_dict() == {
        "included": 129, "excluded non-one-to-one": 8, "no orthology record": 5}
    mapping.to_csv(output / "van_den_Brink_orthology_mapping.csv", index=False)
    hgnc = pd.read_csv(sources / "hgnc_complete_set.txt", sep="\t", dtype=str).fillna("")
    canonical = canonicalizer(hgnc)
    vdb = {canonical(g) for g in mapping.loc[mapping.status.eq("included"), "human_symbol"]}
    author = pd.read_csv(sources / "OFlanagan_coregene.csv")
    assert len(author) == 512
    of = {canonical(g) for g in author.gene_symbol.dropna()}
    assert len(vdb) == 129 and len(of) == 509
    signature = pd.read_csv(resources / "tnfa_genes_msigdbr.csv").iloc[:, 0].tolist()
    assert len(signature) == 200
    table = pd.DataFrame(dict(signature_gene=signature,
                              hgnc_canonical=[canonical(g) for g in signature]))
    table["van_den_Brink_remove"] = table.hgnc_canonical.isin(vdb)
    table["OFlanagan_remove"] = table.hgnc_canonical.isin(of)
    assert table.van_den_Brink_remove.sum() == 52 and table.OFlanagan_remove.sum() == 93
    table.to_csv(output / "signature_gene_mapping.csv", index=False)
    print("Published source helpers regenerated: 140 mouse genes, 129 one-to-one human "
          "genes, 512 author core rows, 509 canonical symbols, TNFA overlaps 52/93.")


def ctrp_records(raw, output):
    """Extract the well-level oxaliplatin doses from the CTRPv2 2015 archive."""
    parts = []
    with zipfile.ZipFile(raw / "CTRPv2.0_2015_ctd2_ExpandedDataset.zip") as archive:
        for chunk in pd.read_csv(archive.open("v20.data.per_cpd_well.txt"), sep="\t",
                                 usecols=["experiment_id", "cpd_conc_umol", "master_cpd_id"],
                                 chunksize=500000):
            parts.append(chunk[chunk.master_cpd_id.eq(375582)])
    result = pd.concat(parts, ignore_index=True)
    assert len(result) == 25771
    result.to_csv(output / "CTRP_oxaliplatin_dose_records.csv", index=False)
    print("CTRP oxaliplatin well-level dose records:", len(result))


DERIVED = ["van_den_Brink_orthology_mapping.csv", "signature_gene_mapping.csv",
           "CTRP_oxaliplatin_dose_records.csv"]


def verify_derived(output):
    frozen = pd.read_csv(ROOT / "00_download/sources_manifest.csv").set_index("file").sha256
    for name in DERIVED:
        observed = hashlib.sha256((output / name).read_bytes()).hexdigest()
        if observed != frozen[name]:
            raise SystemExit(f"Derived table differs from its frozen identity: {name} "
                             f"({observed}); an upstream source changed content used here")
    print("Derived tables match their frozen SHA-256:", ", ".join(DERIVED))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources", type=Path, default=ROOT / "data/sources")
    parser.add_argument("--resources", type=Path, default=ROOT / "data")
    parser.add_argument("--outdir", type=Path, default=ROOT / "data/sources")
    parser.add_argument("--raw", type=Path, default=ROOT / "data/raw")
    args = parser.parse_args()
    build(args.sources, args.resources, args.outdir)
    ctrp_records(args.raw, args.outdir)
    verify_derived(args.outdir)


if __name__ == "__main__":
    main()
