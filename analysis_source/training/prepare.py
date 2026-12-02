"""Map deposited expression columns to the adjudicated training design."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

design=Path(__file__).resolve().parent/"design"
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda:f.read(4194304),b""):h.update(buf)
    return h.hexdigest()

def prepare(data,out):
    out.mkdir(exist_ok=True,parents=True)
    masters=pd.read_csv(data/"GSE157585_raw_counts.txt.gz",sep="\t",index_col=0)
    chunks=[]
    for name in ("GSE97084_GeneCount_raw.tsv.gz","GSE97084_GeneCount_raw_2.tsv.gz"):
        with gzip.open(data/name,"rt") as f:
            reader=csv.reader(f,delimiter="\t")
            header=next(reader)
            body=list(reader)
        width=len(body[0])
        assert all(len(row)==width for row in body)
        chunks.append(pd.DataFrame(body,columns=header[:width]).set_index("GeneID"))
    assert chunks[0].index.equals(chunks[1].index)
    resistance=pd.concat([chunk.iloc[:,5:].apply(pd.to_numeric) for chunk in chunks],axis=1)
    with gzip.open(data/"GSE117525_series_matrix.txt.gz","rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):break
        reader=csv.reader(f,delimiter="\t")
        header=next(reader)
        values=[]
        for row in reader:
            if row[0].startswith("!series_matrix_table_end"):break
            values.append(row)
    array=pd.DataFrame(values,columns=header).set_index(header[0]).apply(pd.to_numeric)
    annotation=pd.read_csv(design/"array_annotation.tsv",sep="\t",dtype=str,keep_default_na=False).set_index("feature_id")
    records=[]
    for samples in sorted(design.glob("GSE*.tsv")):
        block=samples.stem
        meta=pd.read_csv(samples,sep="\t")
        if block.startswith("GSE157585"):
            x=masters
            f=pd.DataFrame(dict(feature_id=x.index,gene_id=[s.split('_',1)[0].split('.')[0] for s in x.index],symbol=[s.partition('_')[2] for s in x.index]))
            scale="raw_estimated_counts"
        elif block.startswith("GSE97084"):
            x=resistance
            f=pd.DataFrame(dict(feature_id=x.index,gene_id=x.index.str.replace(r"\.[0-9]+$","",regex=True),symbol=chunks[0].GeneName.values))
            scale="raw_integer_counts"
        else:
            x=array
            f=annotation.loc[x.index].rename_axis("feature_id").reset_index()
            scale="array_log2_RMA"
        selected=x.loc[:,meta.source_matrix_column].copy()
        selected.columns=meta.sample_id
        assert x.index.is_unique and selected.columns.is_unique
        assert meta.groupby("donor_id").timepoint.apply(lambda s: sorted(s)==["post","pre"]).all()
        mp,fp=out/(block+"_expression.tsv.gz"),out/(block+"_features.tsv")
        selected.to_csv(mp,sep="\t",index_label="feature_id")
        f.to_csv(fp,sep="\t",index=False,na_rep="NA")
        records.append(dict(block_id=block,scale=scale,RNA_donors=meta.donor_id.nunique(),
            matrix_path=str(mp.resolve()),matrix_sha256=sha(mp),feature_path=str(fp.resolve()),
            feature_sha256=sha(fp),sample_sheet_path=str(samples),sample_sha256=sha(samples)))
    (out/"training_assets_manifest.json").write_text(json.dumps(dict(assets=records),indent=2))
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    prepare(args.data,args.output)

