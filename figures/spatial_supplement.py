"""Draw Supplementary Figures S6–S10 using measured coordinates and frozen outcomes."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

MM = 25.4
ECM = "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"
INK = "#1c3039"
PAIRS = ["#006e75", "#a9512b", "#7061a5", "#476886", "#896325"]
BG = "#faf9f6"
STYLE = {"font.family":"DejaVu Sans", "font.size":8, "axes.labelsize":8,
         "xtick.labelsize":7.5,"ytick.labelsize":7.5,"axes.spines.top":False,
         "axes.spines.right":False,"axes.linewidth":.55,"pdf.fonttype":42,
         "text.color":INK, "axes.labelcolor":INK,"xtick.color":INK,"ytick.color":INK}

def start(num, title, line):
    fig = plt.figure(figsize=(170/MM,145/MM))
    fig.text(.033,.966,f"SUPPLEMENTARY FIGURE S{num}",fontsize=8.5,color="#456f7a",weight="bold")
    fig.text(.033,.915,title,fontsize=13,weight="bold")
    fig.text(.033,.871,line,fontsize=8.4)
    return fig

def caption(fig, text):
    fig.text(.033,.087,text,fontsize=7.8,linespacing=1.4,va="top")

def read(base, name):
    return pd.read_csv(base/(name+".tsv"),sep="\t")

def paired(spots, models, donors):
    f = start(6,"Spatial expression across five donor pairs",
              "GSE270703   ·   10 paired biopsies   ·   7,674 capture spots")
    xs = [.12,.61]
    for index, key in enumerate(("NDUFS2","PDLIM3")):
        a=f.add_axes([xs[index],.565,.29,.183])
        a.set_title(f"{chr(97+index)}   {key}",loc="left",weight="bold",fontsize=9)
        means=spots.groupby(["donor","time"])[key].mean().unstack().loc[donors]
        for row,col in zip(means.itertuples(),PAIRS):
            a.plot([0,1],[row.PRE,row.POST],color=col,lw=1,marker="o",ms=3.5)
        a.set(xlim=(-.15,1.15),xticks=[0,1],xticklabels=["Pre","Post"],ylabel="Mean spot log1p(CP10K)")
    f.text(.035,.458,"c   Donor-paired pseudobulk estimates",weight="bold",fontsize=9.5)
    scenarios=["primary","if_mask_sensitivity",next(i for i in models.scenario.unique() if i.startswith("exclude_"))]
    headers=["Whole section","Optical region","Omit flagged pair"]
    for j,(name,scenario) in enumerate(zip(headers,scenarios)):
        x=.36+j*.24
        subset=models[models.scenario.eq(scenario)].set_index("gene_symbol")
        f.text(x,.385,name,ha="center",weight="bold",fontsize=8.4)
        for i,gene in enumerate(["NDUFS2","PDLIM3"]):
            row=subset.loc[gene]
            assert int(row.n_pairs)==[5,5,4][j]
            f.text(x,.325-i*.065,f"{row.logFC:+.3f} (q {row.BH:.3f})".replace("-","−"),ha="center")
    for i,gene in enumerate(["NDUFS2","PDLIM3"]):
        f.text(.043,.325-i*.065,gene,weight="bold")
    f.text(.033,.177,"Each coloured line joins the pre- and post-training section from one donor.",fontsize=8)
    caption(f,"Section means average log1p(counts per 10,000) across measured spots. Panel c gives post-minus-pre log₂ fold\nchange and gene-family BH q. The three models included 5, 5 and 4 pairs and tested 12,461, 12,447 and 11,702 genes.")
    return f

def spatial(num,feature,slides,spots,scales,donors):
    title = {7:"Measured capture spots and optical-mask coverage",
             8:"Extracellular matrix expression across ten biopsies",
             9:"NDUFS2 expression across ten biopsies",10:"PDLIM3 expression across ten biopsies"}[num]
    fig = start(num,title,"GSE270703   ·   Five paired participants   ·   Each column follows one participant")
    items={}
    for row in slides.itertuples():
        g=spots[spots["sample"].eq(row.sample)]
        assert len(g)==row.n_spots
        xy=g[["x_lowres","y_lowres"]].to_numpy()*row.um_per_lowpx
        items[(row.donor,row.time)]=(g,xy,row)
    side=max(np.ptp(xy,axis=0).max() for _,xy,_ in items.values())*1.13
    if num!=7:
        scale=scales.loc[feature]
        norm=Normalize(scale["min"],scale["max"])
    for col,d in enumerate(donors):
        x=.032+.189*col
        fig.text(x+.088,.812,f"Pair {col+1}",ha="center",weight="bold",fontsize=8)
        for rid,t in enumerate(("PRE","POST")):
            g,xy,row=items[d,t]
            low=.59-rid*.28
            ax=fig.add_axes([x,low,.175,.205]);ax.set_facecolor("#112028")
            cx,cy=(xy.min(axis=0)+xy.max(axis=0))/2.
            ax.set(xlim=(cx-side/2,cx+side/2),ylim=(cy+side/2,cy-side/2),aspect="equal",
                   xticks=[],yticks=[])
            assert int(g.if_mask_keep.sum())==row.n_if_mask
            dot_size=(row.spot_diameter_lowpx*row.um_per_lowpx/side*170*.175/MM*72)**2
            if num==7:
                colors=np.where(g.if_mask_keep,"#75c9c7","#d98d56")
                ax.scatter(xy[:,0],xy[:,1],c=colors,s=dot_size,lw=0,rasterized=True)
            else:
                ax.scatter(xy[:,0],xy[:,1],c=g[feature],norm=norm,cmap="cividis",s=dot_size,lw=0,rasterized=True)
            x0,y0=cx-side*.44,cy+side*.44
            ax.plot([x0,x0+500],[y0,y0],color="white",lw=1.1,solid_capstyle="butt")
            for spine in ax.spines.values():spine.set_visible(False)
            fig.text(x,low-.03,f"{chr(97+rid*5+col)}   {'Pre' if rid==0 else 'Post'}-training",fontsize=7.8)
    if num==7:
        for x,color,label in [(.035,"#389595","Retained in optical mask"),(.47,"#bf7445","Outside mask")]:
            fig.add_artist(Line2D([x+.006],[.20],transform=fig.transFigure,marker="o",ms=7,color=color,linewidth=0))
            fig.text(x+.022,.20,label,va="center",fontsize=8)
        caption(fig,"Each point is one measured capture spot. Colours indicate membership in the archived optical region of interest.\nPre- and post-training biopsies sample different sections. All panels use the same physical scale. Scale bars, 500 µm.")
    else:
        ax=fig.add_axes([.05,.205,.29,.016]);cb=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap="cividis"),cax=ax,orientation="horizontal")
        cb.set_ticks([scale["min"],scale["max"]]);cb.set_ticklabels([f"{scale['min']:.2f}",f"{scale['max']:.2f}"])
        cb.outline.set_visible(False)
        fig.text(.40,.208,"Mean member log1p(CP10K)" if feature==ECM else f"{feature} log1p(CP10K)",fontsize=8)
        first="The matrix score averages 315 measured members from 321 defined genes." if feature==ECM else f"The colour scale represents measured {feature} transcript abundance."
        caption(fig,first+" All ten sections share one colour scale.\nPoints are shown at their measured tissue coordinates and panels share one physical scale. Scale bars, 500 µm.")
    return fig

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--inputs",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);args=ap.parse_args()
    root=args.inputs/"source_data"/"fig6";args.out.parent.mkdir(parents=True,exist_ok=True)
    mpl.rcParams.update(STYLE)
    spots=read(root,"spatial_spot_plot_sources");slides=read(root,"spatial_slides_and_coordinate_bounds")
    models=read(root,"spatial_existing_gene_model_results");scales=read(root,"spatial_feature_coverage_and_scales").set_index("feature")
    donors=sorted(slides.donor.unique())
    assert len(donors)==5 and slides.shape[0]==10 and len(spots)==7674
    with PdfPages(args.out, metadata={"Title":"Spatial summaries, Supplementary Figures S6–S10","Author":""}) as writer:
        f=paired(spots,models,donors);writer.savefig(f,dpi=400);plt.close(f)
        for num,feature in [(7,None),(8,ECM),(9,"NDUFS2"),(10,"PDLIM3")]:
            f=spatial(num,feature,slides,spots,scales,donors);writer.savefig(f,dpi=400);plt.close(f)
if __name__=="__main__":
    main()

