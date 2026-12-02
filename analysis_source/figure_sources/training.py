"""Build atlas and training figure inputs from regenerated donor models."""
import argparse
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
from training_overview import family_summary

CELLS=["Type_I","Type_IIA","FAP","Endothelial","Pericyte","Satellite","Immune"]
BULK=["GSE157585_placebo","GSE97084_RT18","GSE117525_healthy_placebo","GSE117525_frail_placebo"]
SETS=["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
def rd(p):
    return pd.read_csv(p,sep="\t",low_memory=False)
def save(df,path,index=False):
    df.to_csv(path,sep="\t",index=index)

def build(nuc,bulk,resources,atlas,out):
    s=out/"source_data"; f=s/"fig12"; f.mkdir(parents=True,exist_ok=True)
    save(family_summary(nuc,bulk),f/"training_complete_family_summary.tsv")
    (out/"atlas").mkdir(exist_ok=True)
    for name in ("all_retained_nuclei_umap.tsv.gz","display_gene_expression.tsv.gz","marker_dotplot_data.tsv","composition_all_retained.tsv"):
        shutil.copyfile(atlas/name,out/"atlas"/name)
    donors=sorted(rd(atlas/"composition_all_retained.tsv").donor_id.unique())
    genes=[]; pairs=[]; cameras=[]; ranks=[]; means=[]
    with (resources/"h.all.v2025.1.Hs.symbols.gmt").open() as stream:
        sets={z[0]:set(z[2:]) for z in (line.rstrip("\n").split("\t") for line in stream)}
    for cell in CELLS:
        samples=rd(nuc/"results/cell"/(cell+"_samples.tsv"))
        nlegs=samples.groupby("donor_id").trained_status.nunique()
        pairs.extend(dict(cell_type=cell,donor_id=d,available_pair=nlegs.get(d,0)==2) for d in donors)
        gene=rd(nuc/"results/cell"/(cell+"_all_gene_results.tsv"))
        genes.append(gene[["cell_type","feature_id","gene_symbol","logFC","PValue","BH_within","n_pairs"]])
    save(pd.concat(genes),s/"S_all_training_volcano.tsv.gz")
    save(pd.DataFrame(pairs),f/"Fig1_pair_coverage.tsv")
    for block in CELLS+BULK:
        if block in CELLS[2:]:
            c=rd(nuc/"results/pathways"/block/"Hallmark_camera.tsv.gz").rename(columns={"method":"scenario"})
        else:
            folder=((nuc/"results/rna/training") if block in CELLS else (bulk/"results/training"))/block/"existing_QC"
            c=rd(folder/"Hallmark_camera.tsv.gz")
            z=rd(folder/"unique_symbol_DE.tsv.gz")[["feature_id","symbol","log2FC","PValue"]].rename(columns={"symbol":"gene"})
            z["signed_evidence"]=np.sign(z.log2FC)*-np.log10(z.PValue.clip(lower=np.finfo(float).tiny))
            z=z.sort_values(["signed_evidence","gene"])
            z["rank_fraction"]=(np.arange(len(z))+.5)/len(z)
            z["block"]=block
            for name in SETS:z[name]=z.gene.isin(sets[name])
            ranks.append(z)
            m=rd(folder/"Hallmark_donor_mean.tsv.gz").assign(block=block)
            means.append(m[m.pathway.isin(SETS)])
        cameras.append(c.assign(block=block,library="Hallmark"))
    camera=pd.concat(cameras,ignore_index=True)
    focus=camera[camera.pathway.isin(SETS)&camera.block.isin(CELLS[:2]+BULK)]
    save(focus,f/"Fig2_CAMERA_scenarios.tsv")
    hallmark=camera[camera.scenario.eq("estimated_residual_correlation")].copy()
    hallmark["signed_log10P"]=np.where(hallmark.Direction.eq("Up"),1,-1)*-np.log10(hallmark.PValue.clip(lower=1e-300))
    save(hallmark,s/"S2_Hallmark_all.tsv.gz")
    save(pd.concat(ranks),f/"Fig2_full_gene_rankings.tsv.gz")
    save(pd.concat(means),f/"Fig2_donor_mean.tsv")
    summary=rd(nuc/"results/pathways/completion_summary.tsv")
    counts=summary.groupby("cell_type")[["estimated_BH05","fixed001_BH05","fixed005_BH05"]].sum().loc[CELLS[2:]].T
    counts["Total"]=counts.sum(axis=1)
    save(counts,f/"Fig2_nonmyonuclear_BH_counts.tsv",True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("nuclear-models","training","data-dir","atlas","render-inputs"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    build(a.nuclear_models,a.training,a.data_dir,a.atlas,a.render_inputs)

