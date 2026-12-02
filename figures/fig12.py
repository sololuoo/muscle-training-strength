"""Compose the cell atlas and training-pathway figures from frozen display inputs."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
from submission_layout import require_matplotlib_panel_alignment

WIDTH = 180
INK, MUTED, FAINT = "#22343e", "#49616c", "#d0dade"
ORANGE, BLUE = "#ad522c", "#356e93"
CELL = ["Type_I", "Type_IIA", "Type_IIX", "Myonuclei_unresolved", "FAP", "Endothelial",
        "Pericyte", "Smooth_muscle", "Satellite", "Immune", "Adipocyte", "Unknown"]
NAMES = ["Type I", "Type IIA", "Type IIX", "Unresolved myonuclei", "FAP", "Endothelial",
         "Pericyte", "Smooth muscle", "Satellite", "Immune", "Adipocyte", "Unknown"]
COLORS = ["#317b83", "#e08852", "#bb533d", "#98a8af", "#688b54", "#4875ad",
          "#9471a8", "#86644f", "#bc6695", "#d3aa43", "#638e81", "#ced1d2"]
COLOR, CELL_NAME = dict(zip(CELL, COLORS)), dict(zip(CELL, NAMES))
FITTED = ["Type_I","Type_IIA","FAP","Endothelial","Pericyte","Satellite","Immune"]
GENES = ["MYH7", "TNNT1", "MYH2", "TNNT3", "MYH1", "PDGFRA", "DCN", "PECAM1",
         "VWF", "RGS5", "PDGFRB", "ACTA2", "MYH11", "PAX7", "PTPRC", "ADIPOQ"]
SETS = ["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
BLOCKS = ["Type_I","Type_IIA","GSE157585_placebo","GSE97084_RT18","GSE117525_healthy_placebo","GSE117525_frail_placebo"]
LABELS = ["Type I myonuclei (18)", "Type IIA myonuclei (16)", "MASTERS · placebo RT (24)",
          "GSE97084 · RT (18)", "Healthy older · placebo RT (18)", "(Pre-)frail older · placebo RT (14)"]
METHODS = ["estimated_residual_correlation","fixed_0.01","fixed_0.05"]
METHOD_NAMES = ["Estimated", "Fixed 0.01", "Fixed 0.05"]
ROW_Y = np.array([0, 1, 2.3, 3.3, 4.3, 5.3])
mpl.rcParams.update({"font.family":"sans-serif", "font.sans-serif":["Liberation Sans","Arial","DejaVu Sans"],
    "font.size":7, "axes.labelsize":7, "xtick.labelsize":7,"ytick.labelsize":7, "legend.fontsize":7,
    "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.5,"axes.edgecolor":"#798a93",
    "text.color":INK,"axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK,
    "xtick.major.size":2,"ytick.major.size":2,"xtick.major.width":.5,"ytick.major.width":.5,
    "pdf.fonttype":42,"svg.fonttype":"none","savefig.facecolor":"white","figure.facecolor":"white"})

def read(path): return pd.read_csv(path,sep="\t",low_memory=False)
def page(h): return plt.figure(figsize=(170/25.4,h/25.4))
def axes(f,x,y,w,h):
    height=f.get_figheight()*25.4
    return f.add_axes((x/WIDTH,1-(y+h)/height,w/WIDTH,h/height))
def text_at(f,x,y,text,**kw):
    return f.text(x/WIDTH,1-y/(f.get_figheight()*25.4),text,va="center",**kw)
def panel_letter(f,x,y,letter):
    text_at(f,x,y,letter,fontsize=8,weight="bold",color="#17262e")
def line(f,x0,x1,y):
    h=f.get_figheight()*25.4
    f.add_artist(Line2D([x0/WIDTH,x1/WIDTH],[1-y/h]*2,transform=f.transFigure,lw=.45,c=FAINT))
def export(f,out,name):
    for suffix in ("pdf","svg","png"):
        f.savefig(out/"figures"/f"{name}.{suffix}",dpi=600)
    f.savefig(out/"qa"/f"{name}_proof.png",dpi=150)
    plt.close(f)

def base_map(ax,data,colors,xlim,ylim,size):
    ax.scatter(data.UMAP1,data.UMAP2,c=colors,s=size,lw=0,rasterized=True)
    ax.set(xlim=xlim,ylim=ylim,aspect="equal")
    ax.set_axis_off()

def atlas(src,out,tables):
    raw=read(src/"atlas/all_retained_nuclei_umap.tsv.gz")
    anchors=read(src/"source_data/fig12/Fig1_label_anchors.tsv").set_index("cell_type")
    markers=read(src/"source_data/fig12/Fig1_marker_summary.tsv")
    coverage=read(src/"source_data/fig12/Fig1_pair_coverage.tsv")
    assert (len(raw),raw.donor_id.nunique(),raw.sample_id.nunique(),raw.cell_type.nunique())==(207581,18,36,12)
    assert raw.cell_id.is_unique and all(raw.cell_type.isin(CELL))
    data=raw.iloc[np.random.default_rng(20261101).permutation(len(raw))]
    colors=data.cell_type.map(COLOR)
    xlim=(min(data.UMAP1.min(),-9)-.4,data.UMAP1.max()+.25)
    ylim=(data.UMAP2.min()-.25,data.UMAP2.max()+.25)
    f=page(135)
    panel_letter(f,3,3.7,"a")
    main=axes(f,27,12,56,64)
    base_map(main,data,colors,xlim,ylim,.40)
    anchor_groups=[["Endothelial","Myonuclei_unresolved","Unknown","Type_IIX","Type_IIA","Type_I"],
                   ["Smooth_muscle","Pericyte","Satellite","Immune","Adipocyte","FAP"]]
    fig_height=f.get_figheight()*25.4
    for j,group in enumerate(anchor_groups):
        x=24 if j==0 else 87.7
        for ct,y in zip(group,[15,25.7,36.4,47.1,57.8,68.5]):
            r=anchors.loc[ct]
            lab=CELL_NAME[ct].replace("Unresolved myonuclei","Unresolved\nmyonuclei")
            if pd.notna(r.marker):
                lab+="\n"+r.marker
            line_end=x+(1.0 if j==0 else -1.0)
            main.annotate("",(r.UMAP1,r.UMAP2),xytext=(line_end/WIDTH,1-y/fig_height),
                          textcoords=f.transFigure,arrowprops={"arrowstyle":"-","color":"#69787f","lw":.5,
                          "shrinkA":0,"shrinkB":1.2},annotation_clip=False,zorder=5)
            f.text(x/WIDTH,1-y/fig_height,lab,ha="right" if j==0 else "left",va="center",
                   linespacing=1.36,fontsize=7,color=INK)
            main.scatter(r.UMAP1,r.UMAP2,s=5,facecolor="white",edgecolor=INK,lw=.55,zorder=6)
    panel_letter(f,111,3.7,"b")
    split=[]
    for key,lab,x in [("Untrained","Contralateral",112),("Trained","Trained",146.3)]:
        sel=data.trained_status.eq(key)
        ax=axes(f,x,10.3,30.4,25.8);split.append(ax)
        base_map(ax,data.loc[sel],colors[sel],xlim,ylim,.29)
        text_at(f,x+15.2,38.8,lab,ha="center")
    panel_letter(f,111,45.4,"c")
    ax=axes(f,134,50,41,21)
    donors=list(coverage.loc[coverage.cell_type.eq(FITTED[0]),"donor_id"])
    mat=coverage.pivot(index="cell_type",columns="donor_id",values="available_pair").loc[FITTED,donors]
    assert list(mat.sum(axis=1))==[18,16,18,18,8,17,13]
    for i,ct in enumerate(FITTED):
        vals=mat.loc[ct].values.astype(bool)
        ax.scatter(np.arange(18),[i]*18,s=10,marker="s",lw=0,c=np.where(vals,COLOR[ct],"#dce2e5"))
        ax.text(18.15,i,str(int(sum(vals))),va="center",ha="left",fontsize=7)
    ax.set(xlim=(-.5,19.7),ylim=(6.6,-.6),yticks=range(7),yticklabels=[CELL_NAME[c] for c in FITTED],
           xticks=[0,5,11,17],xticklabels=["1","6","12","18"])
    ax.tick_params(length=0,pad=1.4);ax.spines[:].set_visible(False)
    ax.set_xlabel("Donor index",labelpad=.5)
    line(f,3,177,81.2)
    panel_letter(f,3,85,"d")
    a=axes(f,29.3,89.5,110,34)
    cmap=LinearSegmentedColormap.from_list("marker-expression",["#dce8e7","#378585","#114552"])
    mt=markers.copy()
    assert len(mt)==len(GENES)*len(CELL)
    mappable=a.scatter(mt.gene_symbol.map(dict(zip(GENES,range(len(GENES))))),mt.cell_type.map(dict(zip(CELL,range(len(CELL))))),
          s=26*mt.fraction_detected,c=mt.relative_mean,cmap=cmap,norm=Normalize(0,1),lw=0)
    a.set(yticks=range(12),yticklabels=NAMES,xticks=range(len(GENES)),xticklabels=GENES,
          xlim=(-.65,len(GENES)-.5),ylim=(11.55,-.55))
    a.tick_params(axis="x",length=0,rotation=90,pad=1.5);a.tick_params(axis="y",length=0,pad=3)
    a.spines[:].set_visible(False)
    for i,ct in enumerate(CELL):a.scatter(-.57,i,marker="s",s=8,c=COLOR[ct],lw=0)
    text_at(f,145,91,"Nuclei expressing gene")
    leg=axes(f,145,94,31,11);leg.set_xlim(0,3);leg.set_ylim(0,1);leg.set_axis_off()
    for j,v in enumerate([.25,.5,1.]):
        leg.scatter(j+.27,.68,s=26*v,color="#387f80",lw=0);leg.text(j+.27,.16,f"{v:.0%}",ha="center",va="center")
    text_at(f,145,112,"Relative mean")
    cb=f.colorbar(mappable,cax=axes(f,145,115.8,24,2.1),orientation="horizontal",ticks=[0,1])
    cb.outline.set_visible(False);cb.ax.tick_params(length=1.5,pad=.6)
    require_matplotlib_panel_alignment(f,axes=split,panel_ids=["contralateral","trained"],row_groups=[["contralateral","trained"]],
                                      json_out=out/"qa/Fig1_split_alignment.json")
    anchors.to_csv(tables/"Fig1_direct_marker_labels.tsv",sep="\t")
    coverage.to_csv(tables/"Fig1_eligible_pairs.tsv",sep="\t",index=False)
    mt.to_csv(tables/"Fig1_marker_dot_values.tsv",sep="\t",index=False)
    export(f,out,"Fig1_Atlas")

def groups(ax,left):
    ax.set(ylim=(5.83,-.5),yticks=ROW_Y,yticklabels=LABELS if left else [])
    ax.tick_params(axis="y",length=0,pad=2.3)
    ax.axhline(1.65,color="#a6b3ba",lw=.45,ls=(0,(1.5,1.5)),zorder=-1)
    ax.spines[["right","top","left"]].set_visible(False)

def formatq(q):
    if q<.001: return "<0.001"
    return f"{q:.3f}".rstrip("0").rstrip(".")

def pathways(src,out,tables):
    frozen=src/"source_data/fig12"
    ranks=read(frozen/"Fig2_full_gene_rankings.tsv.gz");means=read(frozen/"Fig2_donor_mean.tsv")
    camera=read(frozen/"Fig2_CAMERA_scenarios.tsv")
    counts=read(frozen/"Fig2_nonmyonuclear_BH_counts.tsv").set_index("Unnamed: 0")
    assert list(counts.Total)==[0,238,1]
    f=page(162)
    text_at(f,3,3.8,"Donor pairs (n)",weight="bold")
    text_at(f,47,3.8,"Matrix-related genes (Hallmark EMT)",weight="bold")
    text_at(f,117,3.8,"Oxidative phosphorylation",weight="bold")
    # One physical left label column for each pair of plots; the two pathway columns share exact y positions.
    xs=[47,116]; widths=[60,60]
    compare={}
    for j,(x,width,resource) in enumerate(zip(xs,widths,SETS)):
        block_data=[ranks.loc[ranks.block.eq(b)&ranks[resource]] for b in BLOCKS]
        a=axes(f,x,16.7,width,20);compare["ab"[j]]=a
        panel_letter(f,x,13.1,"ab"[j])
        for y,rows in zip(ROW_Y,block_data):
            vals=rows.rank_fraction
            ticks=np.array([np.column_stack([vals,np.repeat(y-.31,len(vals))]),np.column_stack([vals,np.repeat(y+.31,len(vals))])]).transpose(1,0,2)
            a.add_collection(LineCollection(ticks,linewidths=.30,colors=np.where(rows.log2FC<0,BLUE,ORANGE),alpha=.77,rasterized=True))
            a.plot(vals.median(),y+.38,marker="v",ms=2.3,color=INK)
        a.axvline(.5,color="#92a2aa",ls="--",lw=.50)
        groups(a,j==0)
        a.set(xlim=(0,1),xticks=[0,.5,1],xticklabels=["Lower","Middle","Higher"])
        a.tick_params(axis="x",pad=1.1)
        a.set_xlabel("Genome-wide rank",labelpad=.6)
        a=axes(f,x,47.1,width,20);compare["cd"[j]]=a
        panel_letter(f,x,43.6,"cd"[j])
        values=[rows.log2FC.values for rows in block_data]
        grid=np.linspace(min(np.min(v) for v in values),max(np.max(v) for v in values),250)
        for y,v in zip(ROW_Y,values):
            d=gaussian_kde(v)(grid);curve=y+.24-.70*d/d.max()
            for mask,c in [(grid<0,BLUE),(grid>=0,ORANGE)]:
                a.fill_between(grid,curve,y+.24,where=mask,interpolate=True,color=c,lw=.32,alpha=.72)
            a.plot(np.median(v),y+.24,marker="|",ms=4,color=INK)
        a.axvline(0,color="#92a2aa",ls="--",lw=.55);groups(a,j==0)
        a.set(xlim=(grid[0],grid[-1]));a.tick_params(axis="x",pad=1.1)
        a.set_xlabel("log₂ fold change",labelpad=.6)
        a=axes(f,x,77.5,width,20);compare["ef"[j]]=a
        panel_letter(f,x,74,"ef"[j])
        for y,r in zip(ROW_Y,means.loc[means.pathway.eq(resource)].set_index("block").loc[BLOCKS].itertuples()):
            color=ORANGE if r.mean_change>=0 else BLUE
            a.plot([r.CI_low,r.CI_high],[y,y],lw=1.05,c=color)
            a.scatter(r.mean_change,y,s=15,facecolor=color if r.BH_declared_library<.05 else "white",edgecolor=color,lw=.9)
        a.axvline(0,color="#92a2aa",ls="--",lw=.55);groups(a,j==0)
        a.set_xlim(-.26,.41);a.set_xticks([-.2,0,.2,.4]);a.tick_params(axis="x",pad=1.1)
        a.set_xlabel("Mean difference (log₂ units)",labelpad=.6)
        a=axes(f,x,107.9,width,20);compare["gh"[j]]=a
        panel_letter(f,x,104.4,"gh"[j])
        qvals=camera.loc[camera.pathway.eq(resource)].pivot(index="block",columns="scenario",values="BH_declared_library").loc[BLOCKS,METHODS]
        cmap=plt.get_cmap("Blues")
        for i,y in enumerate(ROW_Y):
            for k,q in enumerate(qvals.iloc[i]):
                col=cmap(float(np.clip(-np.log10(max(q,1e-300))/4,0.,1.)))
                a.add_patch(plt.Rectangle((k-.49,y-.46),.98,.92,facecolor=col,lw=0))
                a.text(k,y,formatq(q),ha="center",va="center",fontsize=7,color="white" if sum(col[:3])/3<.48 else INK)
        a.set(xlim=(-.5,2.5),xticks=[0,1,2],xticklabels=METHOD_NAMES)
        groups(a,j==0);a.tick_params(axis="x",length=0,pad=1.4);a.spines[:].set_visible(False)
        a.set_xlabel("Within-set correlation",labelpad=.6)
    line(f,3,177,138.2)
    panel_letter(f,3,142.0,"i")
    a=axes(f,29,149.5,147,11)
    a.imshow(np.log1p(counts),aspect="auto",cmap="Blues",vmin=0,vmax=np.log(239),interpolation="none")
    a.set(yticks=range(3),yticklabels=METHOD_NAMES,xticks=range(6),xticklabels=counts.columns)
    a.tick_params(length=0,pad=1.2);a.xaxis.tick_top();a.spines[:].set_visible(False)
    for i,k in np.ndindex(counts.shape):
        v=counts.iloc[i,k]
        a.text(k,i,str(v),ha="center",va="center",color="white" if v>=20 else INK,weight="bold" if k==5 else "normal")
    ordered="abcdefgh"
    require_matplotlib_panel_alignment(f,axes=[compare[k] for k in ordered],panel_ids=list(ordered),
        row_groups=[list(x) for x in ["ab","cd","ef","gh"]],column_groups=[list(x) for x in ["aceg","bdfh"]],
        json_out=out/"qa/Fig2_pathway_alignment.json")
    pd.DataFrame({"block":BLOCKS,"display_label":LABELS,"n_pairs":[18,16,24,18,18,14],
        "study":["E-MTAB-15009","E-MTAB-15009","GSE157585","GSE97084","GSE117525","GSE117525"],
        "contrast":["terminal trained minus contralateral"]*2+["post minus pre"]*4,
        "protocol":["unilateral interval cycling"]*2+["placebo + resistance","resistance","healthy placebo, three sessions per week","(pre-)frail placebo, two sessions per week"]}).to_csv(tables/"Fig2_comparisons.tsv",sep="\t",index=False)
    selected=ranks.loc[ranks[SETS].any(axis=1)].copy()
    selected.to_csv(tables/"Fig2_plotted_rank_and_effect_values.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
    for frame,file in [(means,"Fig2_paired_means"),(camera,"Fig2_competitive_tests"),(counts.reset_index(),"Fig2_nonmyonuclear_counts")]:
        frame.to_csv(tables/(file+".tsv"),sep="\t",index=False)
    export(f,out,"Fig2_Enrichment")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",required=True,type=Path);ap.add_argument("--out",required=True,type=Path)
    options=ap.parse_args(); src=options.inputs.resolve();out=options.out.resolve()
    tables=out/"source_data/fig12"
    for p in (out/"figures",out/"qa",tables):p.mkdir(parents=True,exist_ok=True)
    atlas(src,out,tables);pathways(src,out,tables)
    inputs=["atlas/all_retained_nuclei_umap.tsv.gz","source_data/fig12/Fig1_label_anchors.tsv",
            "source_data/fig12/Fig1_marker_summary.tsv","source_data/fig12/Fig1_pair_coverage.tsv",
            "source_data/fig12/Fig2_full_gene_rankings.tsv.gz","source_data/fig12/Fig2_donor_mean.tsv",
            "source_data/fig12/Fig2_CAMERA_scenarios.tsv","source_data/fig12/Fig2_nonmyonuclear_BH_counts.tsv"]
    rows=[]
    for key in inputs:
        path=src/key
        with path.open("rb") as fh: digest=hashlib.sha256(fh.read()).hexdigest()
        rows.append(dict(source_path=key,size_bytes=path.stat().st_size,sha256=digest))
    pd.DataFrame(rows).to_csv(tables/"Fig12_input_manifest.tsv",sep="\t",index=False)

if __name__=="__main__":main()
