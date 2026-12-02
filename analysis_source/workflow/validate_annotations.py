"""Rebuild and check the three annotation tables used by the public RNA pipeline."""

import argparse
import collections
import csv
import gzip
import json
import re
import subprocess
from pathlib import Path
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    output.mkdir(exist_ok=True, parents=True)
    gff = args.data_dir / "GCF_000001405.39_GRCh38.p13_genomic.gff.gz"
    features = collections.defaultdict(list)
    with gzip.open(gff, "rt") as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#"):
                continue
            seq, _, kind, start, end, _, strand, _, attributes = line.rstrip("\r\n").split("\t")
            if kind not in {"gene", "pseudogene", "gene_segment"} and not kind.endswith("_gene_segment"):
                continue
            attr = collections.defaultdict(list)
            for token in attributes.split(";"):
                k, _, v = token.partition("=")
                attr[k].extend(unquote(i) for i in (v.split(",") if k == "Dbxref" else [v]))
            ids = {v[7:] for v in attr["Dbxref"] if re.fullmatch(r"GeneID:\d+", v)}
            for gid in ids:
                features[gid].append((len(ids), (seq, start, end, strand), set(attr["gene"]) - {"", "-"}))
    counts = {}
    with gzip.open(ROOT / "config/GSE137832_annotation.tsv.gz", "rt") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            evidence = features[row["feature_id"]]
            loci = {r[1] for r in evidence}
            symbols = {s for r in evidence for s in r[2]}
            accepted = any(r[0] == 1 for r in evidence) and len(loci) == 1 and len(symbols) == 1
            symbol = next(iter(symbols)) if accepted else ""
            if (symbol, accepted) != (row["symbol"], row["mapping_admissible"].upper() == "TRUE"):
                raise ValueError("NCBI mapping differs at GeneID " + row["feature_id"])
            counts["NCBI_GSE137832"] = counts.get("NCBI_GSE137832", 0) + 1
    with (ROOT / "config/GSE184951_sample_keys.tsv").open(newline="") as handle:
        accessions = sorted(row["sample_id"] for row in csv.DictReader(handle, delimiter="\t"))
    inputs = json.loads((ROOT / "config/public_inputs.json").read_text())
    matches = [row["file"] for row in inputs
               if row["file"].split("_", 1)[0] == accessions[0]
               and row["file"].endswith(".geneCounts.txt.gz")]
    if len(matches) != 1:
        raise ValueError("Expected one registered GSE184951 count file for the first profiled library.")
    original = args.data_dir / matches[0]
    with gzip.open(original, "rt") as stream:
        symbols = {r[0]: r[1] for r in csv.reader(stream, delimiter="\t") if r[0].startswith("ENSG")}
    with gzip.open(ROOT / "config/GSE184951_annotation.tsv.gz", "rt") as stream:
        frozen = {r["feature_id"]: r["symbol"] for r in csv.DictReader(stream, delimiter="\t")}
    if symbols != frozen:
        raise ValueError("Author gene symbols differ in GSE184951")
    counts["original_GSE184951"] = len(frozen)
    subprocess.run(
        [
            args.rscript,
            str(ROOT / "analysis/verify_annotation.R"),
            str(ROOT / "config/GSE208639_annotation.tsv.gz"),
            str(output / "GSE208639_reference_check.txt"),
        ],
        check=True,
    )
    (output / "source_annotations.json").write_text(json.dumps(counts, indent=2) + "\n")


if __name__ == "__main__":
    main()
