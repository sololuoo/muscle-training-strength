"""Draw the marker, Hallmark, member-atlas, volcano and donor covariance pages (S1–S5, S11)."""
import argparse
import hashlib
import os
import string
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("SOURCE_DATE_EPOCH", "1795219200")

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
from matplotlib.ticker import FuncFormatter, MaxNLocator

MM = 25.4
W = 182
INK, QUIET = "#203540", "#435c67"
NEG, POS = "#39749a", "#b95131"
GRAY = "#c6cdd0"
CM = LinearSegmentedColormap.from_list("direction", [NEG, "#f7f7f2", POS])
CM.set_bad(GRAY)
MARKER = LinearSegmentedColormap.from_list("marker", ["#e6ebea", "#abd2c5", "#33888b", "#154e60"])
SEVEN = ["Type_I", "Type_IIA", "FAP", "Endothelial", "Pericyte", "Satellite", "Immune"]
TRAIN = SEVEN + ["GSE157585_placebo", "GSE97084_RT18", "GSE117525_healthy_placebo", "GSE117525_frail_placebo"]
TRAIN_NAMES = ["Type I", "Type IIA", "FAP", "Endothelial", "Pericyte", "Satellite", "Immune",
               "MASTERS", "GSE97084", "Healthy", "Frail"]
FORCE = ["GSE137832_1RM", "GSE184951_knee", "GSE208639_1RM", "GSE167186_legpress", "GSE167186_grip"]
TERMS = ["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
ATLAS = "atlas"
HALL = "source_data/S2_Hallmark_all.tsv.gz"
TITLE = {1:"Marker expression across the paired-leg nuclear atlas", 2:"Hallmark responses across eleven training contrasts",
         3:"Gene-level training and strength estimates", 4:"Gene-wise training effects in seven nuclear populations",
         5:"Gene-wise associations with five strength outcomes", 11:"Sensitivity of 24 donor-level expression relationships"}
mpl.rcParams.update({"font.family":"DejaVu Sans", "font.size":8, "axes.labelsize":8,
    "xtick.labelsize":7.3, "ytick.labelsize":7.3, "axes.linewidth":.65, "text.color":INK,
    "axes.labelcolor":INK, "xtick.color":INK, "ytick.color":INK, "axes.edgecolor":QUIET,
    "axes.spines.top":False, "axes.spines.right":False, "svg.fonttype":"none", "pdf.fonttype":42,
    "svg.hashsalt":"muscle-training-supplement-20261121", "savefig.facecolor":"white"})


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for buffer in iter(lambda: stream.read(1048576), b""):
            h.update(buffer)
    return h.hexdigest()


def tsv(data, path):
    pd.DataFrame(data).to_csv(path, sep="\t", index=False)


class Inputs:
    def __init__(self, root):
        self.root = root
        self.records = {}

    def path(self, name, figure):
        path = self.root / name
        if name not in self.records:
            self.records[name] = {"source_path":name, "sha256":digest(path),
                                  "bytes":path.stat().st_size, "figures":set()}
        self.records[name]["figures"].add(figure)
        return path

    def read(self, name, figure, **kwargs):
        return pd.read_csv(self.path(name, figure), sep="\t", low_memory=False, **kwargs)

    def src(self, name, figure):
        return self.read("source_data/" + name, figure)

    def spatial(self, name, figure):
        return self.src("fig6/" + name + ".tsv", figure)


def txt(fig, x, y, value, size=8, weight="normal", color=INK, ha="left", va="top"):
    return fig.text(x/W, 1-y/(fig.get_figheight()*MM), value, fontsize=size, weight=weight,
                    ha=ha, va=va, color=color, linespacing=1.18)


def wrapped(fig, x, y, value, width=W-16, size=8, color=QUIET):
    font = FontProperties(family="DejaVu Sans", size=size)
    measure = TextToPath()
    lines, words = [], []
    for word in value.split():
        test = " ".join(words + [word])
        if words and measure.get_text_width_height_descent(test, font, False)[0] > width / MM * 72:
            lines.append(" ".join(words))
            words = []
        words.append(word)
    lines.append(" ".join(words))
    return txt(fig, x, y, "\n".join(lines), size=size, color=color)


def axes(fig, x, y, w, h):
    height = fig.get_figheight()*MM
    return fig.add_axes([x/W, 1-(y+h)/height, w/W, h/height])


def page(num, height, subtitle):
    fig = plt.figure(figsize=(W/MM, height/MM))
    txt(fig, 7, 5, "SUPPLEMENTARY FIGURE S" + str(num), 8, "bold", "#386d73")
    txt(fig, 7, 11, TITLE[num], 13, "bold")
    txt(fig, 7, 20, subtitle, 8.1, color=QUIET)
    return fig


def noframe(ax):
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)


class Release:
    def __init__(self, output):
        self.dest = output
        self.dest.mkdir(parents=True, exist_ok=True)

    def finish(self, fig, num, legends, groups=(), page_id='', page_label=''):
        # All panels in a comparison use the same physical axes dimensions.
        fig.canvas.draw()
        for group in groups:
            boxes = [ax.get_window_extent().transformed(fig.dpi_scale_trans.inverted()).bounds for ax in group]
            if any(np.ptp([box[dimension] * 72 for box in boxes]) > 1.5 for dimension in (2, 3)):
                raise ValueError(f'Misaligned panels in S{num}')
        suffix = '_' + page_id if page_id else ''
        fig.savefig(self.dest / f'S{num:02d}{suffix}.pdf', dpi=300)
        plt.close(fig)


def markers(inp, out):
    coords = inp.read(ATLAS+"/all_retained_nuclei_umap.tsv.gz",1)
    genes=["MYH7","MYH2","PDGFRA","PECAM1","NDUFS2","PDLIM3"]
    exp = inp.read(ATLAS+"/display_gene_expression.tsv.gz",1, usecols=["cell_id"]+genes)
    assert len(coords)==207581 and coords.cell_id.is_unique and exp.cell_id.is_unique
    exp=exp.set_index("cell_id").reindex(coords.cell_id)
    assert exp.notna().all().all() and coords.donor_id.nunique()==18 and coords.sample_id.nunique()==36
    descriptions=["Type I myonuclear marker","Type IIA myonuclear marker","Fibro-adipogenic progenitor marker",
                  "Endothelial marker","Mitochondrial complex I transcript","Muscle structural transcript"]
    fig=page(1,167,"E-MTAB-15009   ·   207,581 nuclei from 36 biopsies in 18 donors")
    xlim=(min(coords.UMAP1.min(),-9)-.4,coords.UMAP1.max()+.25)
    ylim=(coords.UMAP2.min()-.25,coords.UMAP2.max()+.25)
    axs=[]; legends=[]
    for j,(gene,desc) in enumerate(zip(genes,descriptions)):
        x=7+57*(j%3); y=33+53*(j//3)
        v=exp[gene].to_numpy(); cap=max(np.quantile(v,.99),.1)
        idx=np.argsort(v,kind="stable")
        ax=axes(fig,x,y,52,35)
        ax.scatter(coords.UMAP1.to_numpy()[idx],coords.UMAP2.to_numpy()[idx],c=v[idx],s=.34,
                   cmap=MARKER,norm=Normalize(0,cap),rasterized=True,linewidths=0)
        ax.set(xlim=xlim,ylim=ylim,aspect="equal"); ax.set_axis_off()
        tag=string.ascii_lowercase[j]
        txt(fig,x,y-4.7,f"{tag}   {gene}",8.7,"bold")
        wrapped(fig,x,y+35.5,desc+".",width=53,size=7.4)
        txt(fig,x,y+43.5,f"Display range 0–{cap:.2g}",7.4,color=QUIET)
        axs.append(ax); legends.append((tag,f"{gene}. {desc}. Display range 0–{cap:.2g} log-normalized expression."))
    common=("All panels share nuclear coordinates. Darker points indicate higher log-normalized expression for the labelled gene. "
            "Each colour range ends at that gene’s 99th percentile; nuclei above the limit retain the darkest shade.")
    wrapped(fig,7,143,common)
    out.finish(fig,1,legends+[("All panels",common)],[axs])


def hallway(inp,out):
    dat=inp.read(HALL,2); assert len(dat)==550 and dat.pathway.nunique()==50
    val=dat.pivot(index="pathway",columns="block",values="signed_log10P").reindex(columns=TRAIN)
    q=dat.pivot(index="pathway",columns="block",values="BH_declared_library").reindex_like(val)
    fig=page(2,245,"Fifty Hallmark sets   ·   seven nuclear contrasts and four whole-muscle contrasts")
    ax=axes(fig,82,31,90,163)
    im=ax.imshow(val,aspect="auto",interpolation="none",cmap=CM,vmin=-5,vmax=5)
    ax.set_yticks(range(50),[s.removeprefix("HALLMARK_").replace("_"," ").capitalize() for s in val.index],fontsize=7)
    ax.set_xticks(range(11),TRAIN_NAMES,rotation=90,ha="center",fontsize=7.1);noframe(ax)
    yy,xx=np.where(q<.05);ax.scatter(xx,yy,s=6,c=INK,linewidths=0);ax.axvline(6.5,c="white",lw=2)
    ca=axes(fig,10,211,43,2.4);fig.colorbar(im,cax=ca,orientation="horizontal",ticks=[-5,0,5])
    txt(fig,59,210,"Signed −log₁₀(P)",7.8)
    cap=("Colour gives the signed two-sided CAMERA P value on a −log₁₀ scale, with positive values for upregulated sets "
         "and saturation at ±5. Dots mark q < 0.05 across the Hallmark library within each contrast. The analysis estimated "
         "residual inter-gene correlation. GSE117525 contains the placebo groups from two training protocols.")
    wrapped(fig,7,222,cap)
    out.finish(fig,2,[("Heat map",cap)])


def members(inp,out):
    dat=inp.src("Fig3_two_pathways_all_members.tsv.gz",3)
    assert len(dat)==6400 and not dat.duplicated(["pathway","symbol","block"]).any()
    page_map=[]
    ftitles=["b  Leg press\nPost-training","c  Knee torque\nPost-training","d  Composite\n1RM change",
             "e  Leg press\nlevel","f  Grip\nlevel"]
    short=["Adjusted\npost level","Adjusted\npost torque","Percentage-\npoint change","Cross-sectional\nlevel","Cross-sectional\nlevel"]
    cap=("a, Training effects are log₂ fold changes. Blue denotes lower expression, red higher expression and grey an unavailable "
         "estimate. The colour limits are ±0.5. Healthy and frail are two placebo strata of GSE117525. "
         "b–f, Dots and bars give original point estimates and pointwise 95% HC3 t intervals per SD of expression change "
         "(b–d) or level (e–f). A cross marks an unavailable estimate. Each printed ± value gives the limits of that column on this page.")
    for k,term in enumerate(TERMS):
        block=dat.loc[dat.pathway.eq(term)]
        symbols=sorted(block.symbol.unique()); assert len(symbols)==200
        name=["Epithelial–mesenchymal transition","Oxidative phosphorylation"][k]
        for start in range(0,200,32):
            subset=symbols[start:start+32]
            label=f"{name}, members {start+1}–{start+len(subset)}"
            atlas_page=1+k*7+start//32
            for row,gene in enumerate(subset):
                page_map.append({"gene":gene,"gene_set":term,"member_number":start+row+1,
                                 "S3_atlas_page":atlas_page,"S1_to_S12_book_page":atlas_page+2})
            fig=page(3,237,label+" of 200   ·   alphabetical order")
            ax=axes(fig,24,40,52,135)
            matrix=block.pivot(index="symbol",columns="block",values="effect").reindex(index=subset,columns=TRAIN)
            ax.imshow(np.ma.masked_invalid(matrix.to_numpy()),cmap=CM,vmin=-.5,vmax=.5,aspect="auto",interpolation="nearest")
            ax.set_yticks(range(len(subset)),subset,fontsize=7);ax.set_xticks(range(11),TRAIN_NAMES,rotation=90,ha="center",fontsize=7)
            noframe(ax);txt(fig,24,31,"a   Training RNA",8.5,"bold")
            axs=[]; legends=[("a","Training RNA across seven paired nuclear and four bulk contrasts, shown as log₂ fold change.")]
            for j,ep in enumerate(FORCE):
                x=81+19.6*j
                a=axes(fig,x,40,16.4,135)
                e=block.loc[block.block.eq(ep)].set_index("symbol").reindex(subset)
                bounds=e[["ci_low","ci_high"]].abs().to_numpy()
                peak=np.nanmax(bounds) if np.isfinite(bounds).any() else 1.
                step=10**np.floor(np.log10(max(peak,1e-8)))/2
                limit=max(step,np.ceil(peak/step)*step)
                a.axvline(0,c="#87969b",lw=.55,ls=":")
                for i,(eff,lo,hi) in enumerate(e[["effect","ci_low","ci_high"]].itertuples(index=False,name=None)):
                    if np.isfinite([eff,lo,hi]).all():
                        colour=POS if eff>0 else NEG
                        a.hlines(i,lo,hi,color=colour,lw=.75); a.plot(eff,i,"o",color=colour,ms=2.25)
                    else:
                        a.plot(0,i,"x",color="#7f8e94",ms=3)
                a.set(xlim=(-limit,limit),ylim=(len(subset)-.5,-.5),yticks=[],xticks=[0])
                a.spines["left"].set_visible(False);a.tick_params(length=1.5,pad=1)
                unit="pp" if j==2 else "%"
                txt(fig,x+8.2,31,ftitles[j],7.15,"bold",ha="center")
                txt(fig,x+8.2,181,f"±{limit:g} {unit}",7.1,ha="center")
                txt(fig,x+8.2,188,short[j],7,ha="center",color=QUIET)
                legends.append((string.ascii_lowercase[j+1],ftitles[j][3:].replace("\n"," ") + f". {ep}. Page-specific limits ±{limit:g} {unit}."))
                axs.append(a)
            txt(fig,24,196,"Seven nuclear populations and four bulk contrasts.",7.05,color=QUIET)
            wrapped(fig,7,206,cap,size=7.8)
            out.finish(fig,3,legends+[("All panels",cap)],[axs],f"{k+1}_{start//32+1:02}",label)
    tsv(page_map,out.dest/"Supplementary_Figure_S3_gene_index.tsv")


def volcano(inp,out,num):
    strength=num==5
    file="fig45/S_all_strength_volcano.tsv.gz" if strength else "S_all_training_volcano.tsv.gz"
    dat=inp.src(file,num); groups=FORCE if strength else SEVEN
    labels=(["Adjusted post-training leg press","Adjusted post-training knee torque","Composite 1RM change",
             "Cross-sectional leg press","Cross-sectional grip"] if strength else TRAIN_NAMES[:7])
    fig=page(num,220 if strength else 268,
             "Original gene-level models   ·   complete endpoint-specific tests" if strength else
             "E-MTAB-15009   ·   trained minus contralateral leg at the terminal biopsy")
    axs=[]; legends=[]
    for j,group in enumerate(groups):
        sub=dat.loc[dat["endpoint_id" if strength else "cell_type"].eq(group)]
        beta=sub["beta" if strength else "logFC"]
        p=sub.PValue; q=sub["BH_endpoint_layer" if strength else "BH_within"]
        keep=np.isfinite(beta)&np.isfinite(p); beta,p,q=beta[keep],p[keep],q[keep]
        assert len(beta)>0
        ncol=j%2;nrow=j//2;x=16+ncol*85;y=36+55*nrow
        ax=axes(fig,x,y,68,29)
        yval=-np.log10(p.clip(lower=np.finfo(float).tiny));hit=q<.05
        ax.scatter(beta[~hit],yval[~hit],s=2,c="#8196a1",alpha=.40,linewidths=0,rasterized=True)
        ax.scatter(beta[hit],yval[hit],s=7,c=np.where(beta[hit]>=0,POS,NEG),linewidths=0)
        ax.axvline(0,lw=.5,c=QUIET);ax.set_ylabel("−log₁₀(P)")
        ax.yaxis.set_major_locator(MaxNLocator(3)); ax.xaxis.set_major_locator(MaxNLocator(4))
        if strength:
            ax.set_xscale("symlog",linthresh=10 if j==2 else .05)
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_:f"{v:g}"))
            ax.set_xlabel("Percentage points per SD" if j==2 else "Log strength per SD",labelpad=.4)
            sample=f"Up to {int(sub.n.max())} participants"
        else:
            ax.set_xlabel("Trained − contralateral log₂ FC",labelpad=.4)
            sample=f"{int(sub.n_pairs.max())} donor pairs"
        tag=string.ascii_lowercase[j]
        txt(fig,x-2,y-7,tag+"   "+labels[j],8.2,"bold")
        note=f"{sample}. {len(beta):,} tested, {int(hit.sum())} with q < 0.05."
        wrapped(fig,x-3,y+40,note,width=76,size=7.4)
        legends.append((tag,labels[j]+". "+note));axs.append(ax)
    if strength:
        cap=("Each point is one gene under the original expression filter. Colour identifies endpoint-specific BH q < 0.05. "
             "Horizontal axes use symmetric log scaling. Models a and b adjust for baseline strength; a also adjusts for training arm. "
             "Panel c uses a composite percentage change including estimated 1RM values. Panels d and e adjust for age and share 49 participants. "
             "These are the same frozen gene models displayed in the main RNA figure.")
        base=201
    else:
        cap=("Each point is a gene from the paired pseudobulk model. Blue and red identify negative and positive effects with "
             "BH q < 0.05 across the tested genes of that nuclear population. The vertical axis shows −log₁₀(P) for two-sided tests.")
        base=246
    wrapped(fig,7,base,cap,size=7.7)
    out.finish(fig,num,legends+[("All panels",cap)],[axs])


def relationships(inp,out):
    overall=inp.spatial("regulatory_all24_relations_unchanged",11).sort_values("relation_id")
    orig=inp.spatial("regulatory_all24_five_variants",11)
    assert len(overall)==24 and (overall.r<0).sum()==7
    assert (overall.n==18).sum()==23 and overall.loc[overall.relation_id.eq("R16"),"n"].item()==17
    variants=["LR_raw","LR_disease_partial","LR_receptor_removed_TF","ligand_only","ligand_disease_partial"]
    r=np.full((24,6),np.nan);q=r.copy();labels=[]
    for i,(_,row) in enumerate(overall.iterrows()):
        vals=orig.loc[orig.pair.eq(row.pair)&orig.lr_id.eq(row.lr_id)&orig.tf_id.eq(row.tf_id)].set_index("variant")
        assert vals.index.is_unique
        for j,v in enumerate(variants):
            if v in vals.index: r[i,j],q[i,j]=vals.loc[v,["r","q_planned"]]
        r[i,-1],q[i,-1]=row.r,row.BH_planned
        labels.append(f"{row.relation_id}  {row.ligand}–{row.receptor} / {row.source}")
    fig=page(11,193,"E-MTAB-15009   ·   23 relationships included 18 paired donors; R16 included 17")
    ax=axes(fig,79,35,60,110);im=ax.imshow(np.ma.masked_invalid(r),cmap=CM,vmin=-1,vmax=1,
                                            aspect="auto",interpolation="none")
    ax.set_yticks(range(24),labels,fontsize=7.2)
    ax.set_xticks(range(6),["LR","Disease","Rec.\nout","Ligand","Lig. +\ndisease","Shared\nout"],fontsize=7.05);noframe(ax)
    yy,xx=np.where(q<.05);ax.scatter(xx,yy,s=6,c=np.where(np.abs(r[yy,xx])>.55,"white",INK),edgecolors="none")
    yy,xx=np.where(~np.isfinite(r));ax.scatter(xx,yy,marker="x",c=QUIET,s=8,linewidths=.65)
    txt(fig,148,29,"Targets",7.7,"bold",ha="center");txt(fig,166,29,"Shared q",7.7,"bold",ha="center")
    for i,(_,row) in enumerate(overall.iterrows()):
        cy=35+(i+.5)*110/24
        txt(fig,148,cy,str(int(row.signed_targets_after)),7.3,ha="center",va="center")
        txt(fig,166,cy,f"{row.BH_planned:.2g}",7.3,ha="center",va="center")
    ca=axes(fig,9,153,38,2.4);fig.colorbar(im,cax=ca,ticks=[-1,0,1],orientation="horizontal")
    txt(fig,52,152,"Donor-level Pearson r",7.7)
    cap=("Rows list ligand–receptor pairs and the receiver target source. Columns show the original pair, disease adjustment, "
         "receptor removal from the target score, ligand alone, disease-adjusted ligand and shared-input removal. Dots mark "
         "q < 0.05 in each model’s complete test family. A cross marks an unavailable relationship. Right columns give retained "
         "signed targets and the BH q across all 49 directed cell-type combinations after shared-input removal.")
    wrapped(fig,8,165,cap,size=7.7)
    out.finish(fig,11,[("Relationship matrix",cap)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    inp = Inputs(args.inputs)
    out = Release(args.out)
    markers(inp, out)
    hallway(inp, out)
    members(inp, out)
    volcano(inp, out, 4)
    volcano(inp, out, 5)
    relationships(inp, out)


if __name__ == '__main__':
    main()
