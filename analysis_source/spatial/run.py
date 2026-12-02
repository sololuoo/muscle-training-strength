"""Recreate slide-level count aggregation, optical masks and paired models."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic
here=Path(__file__).resolve().parent

def run(data,output,rscript,whole_only):
    start=monotonic()
    output.mkdir(parents=True,exist_ok=True)
    meta=output/"metadata"
    meta.mkdir(exist_ok=True)
    raw=output/"raw"
    raw.mkdir(exist_ok=True)
    shutil.copyfile(here/"slides.tsv",meta/"spatial_files.tsv")
    inputs = json.loads((here.parent / "config" / "public_inputs.json").read_text())
    registered = {item["file"] for item in inputs}
    with (meta/"spatial_files.tsv").open(newline="") as handle:
        files_by_slide = {}
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["file"] in registered:
                files_by_slide.setdefault(row["GSM"], set()).add(row["file"])
    if len(files_by_slide) != 10 or any(len(files) != 7 for files in files_by_slide.values()):
        raise ValueError("Expected seven registered molecular and image inputs for each of ten slides.")
    filenames = sorted(set().union(*files_by_slide.values()))
    for filename in filenames:
        source = data / filename
        if source.name != filename or not source.is_file():
            raise ValueError("A registered spatial source file is missing or misspecified.")
        if not (raw/source.name).exists():
            shutil.copyfile(source,raw/source.name)
    wanted=set((here/"display_sets.txt").read_text().splitlines())
    with (meta/"display_membership.tsv").open("w") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["pathway","library","gene_symbol"])
        found=set()
        for lib,name in (("Hallmark","h.all"),("Reactome","c2.cp.reactome")):
            for line in (data/(name+".v2025.1.Hs.symbols.gmt")).read_text().splitlines():
                term,_,*genes=line.split("\t")
                if term in wanted:
                    found.add(term)
                    writer.writerows((term,lib,g) for g in sorted(set(genes)))
        assert found==wanted
    def py(file,*args):
        env=dict(os.environ, OPENBLAS_NUM_THREADS="8", OMP_NUM_THREADS="8",
                 MKL_NUM_THREADS="8", NUMBA_NUM_THREADS="8")
        subprocess.run([sys.executable,str(here/file),str(output),*args],check=True,env=env)
    py("spatial_pipeline.py","counts" if whole_only else "all")
    py("spatial_image_diagnostic.py")
    if not whole_only:py("spatial_mask_localization.py")
    py("stats_adapter.py")
    env=dict(os.environ, OPENBLAS_NUM_THREADS="4", OMP_NUM_THREADS="4", MKL_NUM_THREADS="4")
    subprocess.run([rscript,str(here/"stats_analysis.R"),str(output),str(data)],check=True,env=env)
    (output/"execution.json").write_text(json.dumps(dict(seconds=monotonic()-start,region_models=not whole_only),indent=2))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir",required=True,type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--whole-only",action="store_true",help="Skip additional region-specific secondary models")
    args=parser.parse_args()
    run(args.data_dir.resolve(),args.output_dir.resolve(),args.rscript,args.whole_only)

