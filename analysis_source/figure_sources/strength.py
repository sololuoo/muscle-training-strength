"""Recreate plotting tables from fitted RNA and protein models."""
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
ENDPOINTS=["GSE137832_1RM","GSE184951_knee","GSE208639_1RM","GSE167186_legpress","GSE167186_grip"]

def read(path,**kw):
    return pd.read_csv(path,sep="\t",low_memory=False,**kw)
def save(x,path):
    x.to_csv(path,sep="\t",index=False,na_rep="NA")
def residual(x,design):
    return x-design@np.linalg.lstsq(design,x,rcond=None)[0]

def proteins(base,out):
    base=base/"results/protein"
    t=read(base/"training_all.tsv").query('layer=="expanded"').copy()
    s=read(base/"strength_all.tsv").query('layer=="expanded"').copy()
    primary=s[s.variant=="primary"]
    cols=["feature_id","gene_symbol","fiber","n","status","beta","BH_both_fibers","wild_BH_both_fibers"]
    z=t.loc[t.contrast=="II",["feature_id","logFC","CI_low","CI_high","n","BH_within","status"]].merge(primary.loc[primary.fiber=="II",cols],on="feature_id",validate="one_to_one",suffixes=("_training","_strength"))
    save(z,out/"Fig5_B_mean_and_strength_type_II.tsv")
    fid="P35637"
    save(s[s.feature_id==fid],out/"Fig5_E_FUS_models.tsv")
    save(t[t.feature_id==fid],out/"Fig5_C_FUS_mean_intervals.tsv")
    rows=[]
    for fibre in ("I","II"):
        a,b=[read(base/f"expanded_{fibre}_{visit}.tsv.gz",index_col=0).loc[fid] for visit in ("pre","post")]
        rows.extend(dict(fiber=fibre,donor_id=k,pre=a[k],post=b[k]) for k in a.index)
    save(pd.DataFrame(rows),out/"protein_FUS_all_paired_values.tsv")
    loo=read(base/"strength_LOO.tsv.gz").query('layer=="expanded" and fiber=="II" and feature_id==@fid').copy()
    loo["percent_effect"]=100*np.expm1(loo.beta)
    save(loo,out/"Fig5_F_FUS_leave_one.tsv")
    fi=read(base/"strength_influence.tsv.gz").query('layer=="expanded" and fiber=="II" and feature_id==@fid').copy()
    design=np.c_[np.ones(len(fi)),fi.logF0,fi.sex_male]
    coords=pd.DataFrame(dict(donor_id=fi["id"] if "id" in fi else fi.index,
                             x_residual=residual(fi.x_standardized.to_numpy(),design),
                             y_residual=residual(fi.logF1.to_numpy(),design),sex_male=fi.sex_male))
    save(coords,out/"Fig5_D_FUS_partial.tsv")

def transcript(base,out):
    root=base/"results/rna"
    genes=[]
    for ep in ENDPOINTS:
        x=read(root/"strength/existing_QC_reviewed"/ep/"primary.tsv.gz")
        cols=["endpoint_id","feature_id","n","beta","PValue","BH_endpoint_layer","CI_low","CI_high"]
        genes.append(x.loc[(x.layer=="Gene") & (x.variant=="primary"),cols])
    save(pd.concat(genes),out/"S_all_strength_volcano.tsv.gz")
    d=root/"unsigned_regulon_supplement/existing_QC/GSE208639_1RM"
    arr=np.load(d/"primary_model_arrays.npz",allow_pickle=False)
    meta=read(d/"model_sample_identity.tsv")
    assert list(meta.donor_id)==list(arr["donors"])
    primary,baseline=read(d/"primary.tsv.gz"),read(d/"baseline_RNA_adjusted.tsv.gz")
    expr=read(base/"expression/existing_QC/GSE208639/unique_symbol_logCPM.tsv.gz",index_col=0)
    model=[];coords=[];changes=[]
    for name in ("MTF1","TFAM"):
        row=primary.loc[primary.name.eq(name)].iloc[0]
        model.extend([row,baseline.loc[baseline.name.eq(name)].iloc[0]])
        idx=list(arr["features"]).index("UnsignedRegulon:"+name)
        xr=residual(arr["x_standardized"][idx],arr["Z"])
        yr=residual(arr["y"],arr["Z"])
        assert np.isclose(xr@yr/(xr@xr),row.beta)
        coords.extend(dict(name=name,donor_id=k,x_residual=x,y_residual=y) for k,x,y in zip(meta.donor_id,xr,yr))
        members=row.measured_targets.split(";")
        delta=expr.loc[members,meta.post_sample_id].to_numpy()-expr.loc[members,meta.pre_sample_id].to_numpy()
        changes.append(pd.DataFrame(delta,index=pd.MultiIndex.from_product([[name],members],names=["resource","gene"]),columns=meta.donor_id).reset_index())
    save(pd.DataFrame(model),out/"Fig4_D_model_intervals.tsv")
    save(pd.DataFrame(coords),out/"Fig4_C_donor_coordinates.tsv")
    save(pd.concat(changes),out/"Fig4_E_log2_expression_changes.tsv")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--protein",type=Path)
    p.add_argument("--rna",type=Path)
    p.add_argument("--render-inputs",type=Path,required=True)
    a=p.parse_args()
    out=a.render_inputs/"source_data/fig45"
    out.mkdir(parents=True,exist_ok=True)
    if a.protein:proteins(a.protein,out)
    if a.rna:transcript(a.rna,out)
    sources=[dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in sorted(out.glob("*.tsv*")) if f.name!="source_manifest.tsv"]
    save(pd.DataFrame(sources),out/"source_manifest.tsv")

