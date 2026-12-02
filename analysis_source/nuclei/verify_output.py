"""Check a completed nuclear replay against the published reference dimensions and matrix hashes."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

EXPECTED={
    "primary_review_refined":("76054c286899d8e5ded7345d923a7617b4691c8d02b5ad0165f1f67e0139646a",6437633,908575060),
    "strict_review_refined":("f6bd069e76b757b5c4b1d587538ec36c5945a4b1b350e9e4f228608a35a2fc18",6240098,838146057),
    "no_doublet_exclusion_review_refined":("20eb8d291c532f018474095ad3b42b6d7064e5395c4e11585b14a74612d12e1e",6895642,1152630567),
}


def load_table(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def sha(path,decompress=False):
    h=hashlib.sha256()
    with (gzip.open(path,"rb") if decompress else path.open("rb")) as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--pseudobulk-only",action="store_true")
    args=parser.parse_args()
    root=args.directory
    raw=load_table(root/"raw_h5_sha256.tsv")
    checks=load_table(root/"review_evidence_comparison.tsv")
    assert len(raw)==38 and len({row["file"] for row in raw})==38
    assert len(checks)==450 and all(row["matched"]=="True" for row in checks)
    results={"raw_files":len(raw),"manual_cluster_evidence_files_matched":len(checks),"matrices":{}}
    config=Path(__file__).resolve().parent/"config"
    refs=load_table(config/"pseudobulk_reference.tsv")
    results["all_13_layers"]=[]
    for row in refs:
        mat=root/"pseudobulk"/row["matrix"]
        meta=root/"pseudobulk"/row["metadata"]
        actual_matrix=sha(mat); actual_metadata=sha(meta)
        results["all_13_layers"].append({"matrix":mat.name,"matrix_sha256":actual_matrix,
                                         "metadata":meta.name,"metadata_sha256":actual_metadata,
                                         "matrix_match":actual_matrix==row["matrix_sha256"],
                                         "metadata_match":actual_metadata==row["metadata_sha256"]})
    if len(refs)!=13 or not all(r["matrix_match"] and r["metadata_match"] for r in results["all_13_layers"]):
        (root/"pseudobulk_comparison_diagnostic.json").write_text(json.dumps(results,indent=2))
        raise ValueError("A pseudobulk matrix or column metadata file differs from the reference")
    for scenario,(expected,n_nonzero,expected_umi) in EXPECTED.items():
        path=root/"pseudobulk"/("raw_counts_"+scenario+".mtx")
        actual=sha(path)
        with path.open(encoding="ascii") as source:
            assert source.readline().startswith("%%MatrixMarket matrix coordinate integer general")
            dims=list(map(int,next(line for line in source if not line.startswith("%")).split()))
        meta=load_table(root/"pseudobulk"/("metadata_"+scenario+".tsv"))
        umi=sum(int(row["library_umi"]) for row in meta)
        assert (dims,umi)==([36601,319,n_nonzero],expected_umi)
        results["matrices"][scenario]={"shape":dims[:2],"nonzero":dims[2],"total_umi":umi,
                                      "sha256":actual,"reference_sha256":expected,"byte_match":actual==expected}
        if actual!=expected: raise ValueError(f"Matrix bytes differ for {scenario}")
    if not args.pseudobulk_only:
        atlas=json.loads((root/"atlas/COMPLETE.json").read_text())
        assert [atlas[k] for k in ("n_nuclei","n_samples","n_donors","n_labels")]==[207581,36,18,12]
        coordinates=load_table(root/"atlas/all_retained_nuclei_umap.tsv.gz")
        assert len(coordinates)==len({r["cell_id"] for r in coordinates})==207581
        assert len({r["sample_id"] for r in coordinates})==36 and len({r["donor_id"] for r in coordinates})==18
        assert __import__("os").environ["ATLAS_EXCLUDED_DONOR"] not in {r["donor_id"] for r in coordinates}
        results["atlas"]=atlas
        results["atlas_source_hashes"]=[]
        for row in load_table(config/"atlas_reference.tsv"):
            digest=sha(root/"atlas"/row["file"],row["hash_layer"]=="uncompressed")
            results["atlas_source_hashes"].append(dict(file=row["file"],hash_layer=row["hash_layer"],
                                                       sha256=digest,match=digest==row["sha256"]))
        if not all(row["match"] for row in results["atlas_source_hashes"]):
            (root/"atlas_comparison_diagnostic.json").write_text(json.dumps(results,indent=2))
            raise ValueError("An atlas source differs from its published reference digest")
    dest=root/("verified_pseudobulk.json" if args.pseudobulk_only else "verified_nuclear_replay.json")
    dest.write_text(json.dumps(results,indent=2)+"\n")
    print(dest)


if __name__=="__main__":
    main()
