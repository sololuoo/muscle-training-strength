"""Rebuild the four paired training contrasts from the study matrix columns."""
import argparse
from pathlib import Path
import subprocess

from prepare import prepare

if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir",required=True,type=Path)
    parser.add_argument("--output-dir",required=True,type=Path)
    parser.add_argument("--rscript",default="Rscript")
    args=parser.parse_args()
    data,out=args.data_dir.resolve(),args.output_dir.resolve()
    scripts=Path(__file__).resolve().parent
    prepare(data,out/"input")
    for block in ("GSE157585_placebo","GSE97084_RT18","GSE117525_healthy_placebo","GSE117525_frail_placebo"):
        subprocess.run([args.rscript,scripts/"differential.R",out,block],check=True)
        subprocess.run([args.rscript,scripts/"pathways.R",out,data,block],check=True)

