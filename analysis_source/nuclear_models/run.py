"""Fit the reviewed nuclear and interstitial donor models and complete gene-set families."""
from pathlib import Path
import argparse
import subprocess
import os
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from nuclear_pairs import donor_table

def run(pseudobulk,resources,output,rscript):
    output.mkdir(parents=True,exist_ok=True)
    scripts=Path(__file__).resolve().parent
    commands=[
        ["myonuclei.R",output,pseudobulk,donor_table(pseudobulk,os.environ.get("ATLAS_EXCLUDED_DONOR"),output/"metadata/input_donor_pairs.tsv")],
        ["cell_models.R",output,pseudobulk,resources],
        ["five_cell_pathways.R",output,resources],
        ["myonuclear_pathways.R",output,pseudobulk,resources]]
    for script,*args in commands:
        subprocess.run([rscript,scripts/script,*args],check=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pseudobulk-dir",type=Path,required=True)
    p.add_argument("--data-dir",type=Path,required=True)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--rscript",default="Rscript")
    a=p.parse_args()
    run(a.pseudobulk_dir.resolve(),a.data_dir.resolve(),a.output_dir.resolve(),a.rscript)

