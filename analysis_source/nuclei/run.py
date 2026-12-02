"""Rebuild the E-MTAB-15009 nuclear atlas from the deposited H5 files and reviewed labels."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CODE=Path(__file__).resolve().parent
CONFIG=CODE/"config"


def read_rows(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def write_rows(path,rows):
    fd,pending=tempfile.mkstemp(prefix=path.name+".",dir=path.parent)
    os.close(fd)
    try:
        def emit(stream):
            writer=csv.DictWriter(stream,fieldnames=rows[0],delimiter="\t",lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
        if path.suffix==".gz":
            with open(pending,"wb") as raw, gzip.GzipFile(filename="",mode="wb",fileobj=raw,mtime=0) as packed:
                with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
                    emit(stream)
        else:
            with open(pending,"wt",encoding="utf-8",newline="") as stream: emit(stream)
        os.replace(pending,path)
    finally:
        Path(pending).unlink(missing_ok=True)


def sha256(path):
    hasher=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            hasher.update(block)
    return hasher.hexdigest()


def prepare(data,out,workers):
    manifest=json.loads((CODE.parent/"config/public_inputs.json").read_text())
    sources={r["file"]:r for r in manifest if r["scope"]=="atlas"}
    samples=read_rows(CONFIG/"samples.tsv")
    if len(samples)!=38 or set(sources)!={r["filename"] for r in samples}:
        raise ValueError("The sample sheet and registered 38 H5 objects disagree")
    def verify(row):
        path=data/row["filename"]
        actual=sha256(path)
        if sources[path.name]["method"]!="sha256" or sources[path.name]["digest"]!=actual:
            raise ValueError(f"Raw H5 hash mismatch: {path.name}")
        return dict(row,h5_path=str(path)),dict(sample_id=row["sample_id"],file=path.name,sha256=actual)
    with ThreadPoolExecutor(max_workers=min(workers,4)) as pool:
        checked=list(pool.map(verify,samples))
    write_rows(out/"sample_sheet.tsv",[item[0] for item in checked])
    write_rows(out/"raw_h5_sha256.tsv",[item[1] for item in checked])
    return [r["sample_id"] for r in samples]


def run_r(out,rscript,script,log,args=()):
    env=dict(os.environ,NUCLEI_CODE_DIR=str(CODE),NUCLEI_PYTHON=sys.executable)
    if script=="atlas.R":
        for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
            env[key]="16"
    with (out/"logs"/log).open("w",encoding="utf-8") as stream:
        subprocess.run([rscript,str(CODE/script),str(out),*args],stdout=stream,
                       stderr=subprocess.STDOUT,check=True,env=env)


def call(out,rscript,sids,workers):
    def library(sid):
        folder=out/"samples"/sid
        if not (folder/"sample_complete.tsv").is_file():
            run_r(out,rscript,"call_library.R",sid+"_calling.log",[sid])
        run_r(out,rscript,"marker_evidence.R",sid+"_markers.log",[sid])
        print("Library complete",sid,flush=True)
    failures=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(library,sid):sid for sid in sids}
        for task in as_completed(futures):
            try: task.result()
            except Exception as error: failures.append((futures[task],str(error)))
    if failures: raise RuntimeError(f"Library failures: {failures}")


def ambient(out,rscript,sids,workers):
    def library(sid):
        folder=out/"samples"/sid
        expected=[folder/f"ambient_model_diagnostic_{model}.tsv" for model in ("DM","Multinomial")]
        if not all(path.is_file() for path in expected):
            run_r(out,rscript,"heldout_ambient.R",sid+"_ambient.log",[sid])
        return [read_rows(path)[0] for path in expected]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        batches=list(pool.map(library,sids))
    rows=[row for batch in batches for row in batch]
    if len(rows)!=76 or any(int(r["n_ambient_holdout"])!=2000 for r in rows):
        raise ValueError("Unexpected ambient diagnostic coverage")
    write_rows(out/"heldout_ambient_models.tsv",rows)


def apply_review(out,sids):
    rules=sha256(CONFIG/"review_rules.json")
    rows=read_rows(CONFIG/"cluster_review.tsv")
    groups=defaultdict(dict)
    for row in rows:
        sid=row["sample_id"]
        if row["rules_sha256"]!=rules or row["qc_version"]!="v3" or row["cluster"] in groups[sid]:
            raise ValueError("Review version, rule digest or cluster identifier mismatch")
        groups[sid][row["cluster"]]=row
    if set(sids)!=set(groups): raise ValueError("Review does not cover all technical samples")
    checks=[]
    for sid in sids:
        folder=out/"samples"/sid
        for cluster,row in groups[sid].items():
            files=json.loads(row["marker_files_and_sha256"])
            digest=hashlib.sha256(json.dumps(files,sort_keys=True,separators=(",",":")).encode()).hexdigest()
            if not files or digest!=row["marker_sha256"]:
                raise ValueError("Invalid evidence digest")
            for name,expected in files.items():
                if Path(name).name!=name: raise ValueError("Unexpected review file name")
                observed=sha256(folder/name)
                checks.append(dict(sample_id=sid,cluster=cluster,file=name,expected=expected,
                                   observed=observed,matched=observed==expected))
    write_rows(out/"review_evidence_comparison.tsv",checks)
    mismatches=sum(not row["matched"] for row in checks)
    if mismatches: raise ValueError(f"{mismatches} marker digests differ; review_evidence_comparison.tsv identifies them")
    formats={row["sample_id"]:row for row in read_rows(CONFIG/"review_export_format.tsv")}
    receipts=[]
    for sid in sids:
        folder=out/"samples"/sid
        cells=read_rows(folder/"nuclei_qc_annotations.tsv.gz")
        membership=[]
        for cell in cells:
            if cell["primary_keep"].upper()!="TRUE": continue
            row=groups[sid][cell["cluster"]]
            if row["original_label"]!=cell["cell_type"]: raise ValueError(f"Cluster identity changed in {sid}")
            allowed={cell["cell_type"],"Unknown"}
            if cell["broad_type"]=="Myonuclei":allowed.add("Myonuclei_unresolved")
            if row["reviewed_label"] not in allowed: raise ValueError(f"Unregistered label change in {sid}")
            membership.append(dict(sample_id=sid,barcode=cell["barcode"],global_barcode=sid+"::"+cell["barcode"],
                                   cluster=cell["cluster"],original_label=cell["cell_type"],reviewed_label=row["reviewed_label"],
                                   cluster_decision=row["cluster_decision"],reason=row["reason"],qc_version="v3",
                                   marker_sha256=row["marker_sha256"],rules_sha256=rules,strict_keep=cell["strict_keep"]))
        content=io.StringIO(newline="")
        writer=csv.DictWriter(content,fieldnames=membership[0],delimiter="\t",lineterminator="\r\n")
        writer.writeheader();writer.writerows(membership)
        raw=content.getvalue().encode("utf-8")
        fmt=formats[sid]
        plain_sha=hashlib.sha256(raw).hexdigest()
        if plain_sha!=fmt["uncompressed_tsv_sha256"]: raise ValueError(f"Reviewed barcode assignments differ for {sid}")
        dest=folder/"review_refined_primary_membership.tsv.gz"
        pending=dest.with_suffix(".pending")
        with pending.open("wb") as stream, gzip.GzipFile(filename=dest.stem,mode="wb",fileobj=stream,
                                                         mtime=int(fmt["archived_gzip_mtime"])) as zipped:
            with io.TextIOWrapper(zipped,encoding="utf-8",newline="") as text_stream:
                text_stream.write(content.getvalue())
        pending.replace(dest)
        packed_sha=sha256(dest)
        receipts.append(dict(sample_id=sid,primary_nuclei=len(membership),plaintext_sha256=plain_sha,
                             gzip_sha256=packed_sha,gzip_byte_match=packed_sha==fmt["archived_gzip_sha256"]))
    write_rows(out/"reviewed_membership_integrity.tsv",receipts)
    return len(checks)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir",type=Path,required=True,help="Flat collection of registered H5 downloads")
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--stage",choices=["all","calling","ambient","pseudobulk","atlas"],default="all")
    args=parser.parse_args()
    if not 1<=args.workers<=8:parser.error("--workers must be 1–8")
    out=args.output_dir.resolve();out.mkdir(parents=True,exist_ok=True);(out/"logs").mkdir(exist_ok=True)
    for var in ("QC_THREADS","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
        os.environ[var]="2"
    sids=prepare(args.data_dir.resolve(),out,args.workers)
    if args.stage in ("all","calling"):
        call(out,args.rscript,sids,args.workers)
    if args.stage in ("all","ambient"):
        ambient(out,args.rscript,sids,args.workers)
    if args.stage in ("all","pseudobulk"):
        run_r(out,args.rscript,"reviewed_counts.R","reviewed_counts.log")
        run_r(out,args.rscript,"merge_counts.R","merge_counts.log")
        print("Rebuilt reviewed pseudobulk matrices",flush=True)
    if args.stage in ("all","atlas"):
        completion=out/"atlas/COMPLETE.json"
        if completion.exists():
            files=("all_retained_nuclei_umap.tsv.gz","display_gene_expression.tsv.gz",
                   "display_HVG2000.tsv","marker_dotplot_data.tsv","composition_all_retained.tsv",
                   "embedding_small_components.rds","input_manifest.tsv","sessionInfo.txt")
            if not all((completion.parent/name).is_file() and (completion.parent/name).stat().st_size
                       for name in files):
                raise ValueError("The completed atlas is missing an expected output file")
        else:
            run_r(out,args.rscript,"atlas.R","atlas.log")
        print(completion.read_text(),flush=True)


if __name__=="__main__":
    main()
