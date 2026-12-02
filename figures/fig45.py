"""Draw Figures 4 and 5 from the published, frozen point estimates and intervals."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

from submission_layout import require_matplotlib_panel_alignment

INK, GREY, RULE = "#253644", "#516570", "#B3BFC3"
BLUE, ORANGE, PURPLE = "#286382", "#B45137", "#6D5589"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.55,
    "axes.edgecolor": GREY, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.55,
    "ytick.major.width": 0.55, "xtick.major.size": 2, "ytick.major.size": 2,
    "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2,
    "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "strength-reader",
    "savefig.facecolor": "white", "axes.unicode_minus": True,
})

class Plate:
    def __init__(self, height):
        self.height=height
        self.fig=plt.figure(figsize=(170/25.4,height/25.4),facecolor="white")
        self.panels={}
    def text(self,x,y,value,**style):
        self.fig.text(x/180,1-y/self.height,value,ha=style.pop("ha","left"),va="top",**style)
    def panel_letter(self,x,y,letter):
        self.text(x,y,letter,fontsize=8,weight="bold")
    def line(self,x1,x2,y):
        self.fig.add_artist(Line2D([x1/180,x2/180],[1-y/self.height]*2,transform=self.fig.transFigure,lw=.6,color=RULE))
    def axes(self,name,x,y,w,h):
        ax=self.fig.add_axes([x/180,1-(y+h)/self.height,w/180,h/self.height])
        if name:self.panels[name]=ax
        return ax
    def finish(self,name,out,rows,cols,trim_top_mm=0):
        require_matplotlib_panel_alignment(
            self.fig,axes=list(self.panels.values()),panel_ids=list(self.panels),
            row_groups=rows,column_groups=cols,strict=True,
            json_out=out/"qa"/(name+"_alignment.json"))
        for ext in ("pdf","png","svg"):
            metadata={"Date":None} if ext=="svg" else {"CreationDate":None,"ModDate":None} if ext=="pdf" else {}
            path=out/"figures"/(name+"."+ext)
            if trim_top_mm and ext!="pdf":
                box=Bbox.from_bounds(0,0,self.fig.get_figwidth(),(self.height-trim_top_mm)/25.4)
                self.fig.savefig(path,dpi=450,metadata=metadata,bbox_inches=box)
            else:
                self.fig.savefig(path,dpi=450,metadata=metadata)
            if trim_top_mm and ext=="pdf":
                subprocess.run([os.environ.get("PDF_PYTHON",sys.executable),
                                str(Path(__file__).with_name("compact_figure5.py")),
                                "--pdf",str(path),"--out-pdf",str(path)],check=True)
        proof_kwargs={}
        if trim_top_mm:
            proof_kwargs["bbox_inches"]=Bbox.from_bounds(0,0,self.fig.get_figwidth(),(self.height-trim_top_mm)/25.4)
        self.fig.savefig(out/"qa"/(name+"_proof.png"),dpi=160,**proof_kwargs)
        plt.close(self.fig)

def hc3(ax,rows,ylabels,colors):
    for i,((_,r),color) in enumerate(zip(rows.iterrows(),colors)):
        y=len(rows)-1-i
        ax.plot([r.effect_CI_low,r.effect_CI_high],[y,y],color=color,lw=1.15)
        ax.plot(r.effect,y,"o",ms=4,mec=color,mfc=color if r.variant=="primary" else "white")
    ax.axvline(0,color=GREY,ls=":",lw=.7)
    ax.set(yticks=list(reversed(range(len(rows)))),yticklabels=ylabels,ylim=(-.6,len(rows)-.4))

def draw_protein(read,out):
    p=Plate(153)
    p.text(2,6.2,"PXD056664  ·  n = 23",color=GREY)
    p.line(2,178,11)
    p.panel_letter(2,13,"a")
    p.panel_letter(94,13,"b")
    a=p.axes("a",21,21,62,25); b=p.axes("b",113,21,62,25)
    u=read("Fig5_B_mean_and_strength_type_II.tsv").dropna(subset=["logFC","beta"])
    a.hexbin(u.logFC,u.beta,gridsize=33,mincnt=1,bins="log",cmap="Blues",linewidths=0)
    a.axvline(0,color=RULE,lw=.55); a.axhline(0,color=RULE,lw=.55)
    fus=u.loc[u.feature_id=="P35637"].iloc[0]
    a.plot(fus.logFC,fus.beta,"o",ms=4,mec=ORANGE,mfc="white")
    a.annotate("FUS",(fus.logFC,fus.beta),xytext=(6,7),textcoords="offset points",weight="bold",arrowprops=dict(arrowstyle="-",color=ORANGE,lw=.65))
    a.set(xlabel="Mean change (log₂ abundance)",ylabel="Log-strength slope / SD")
    coords=read("Fig5_D_FUS_partial.tsv")
    mod=read("Fig5_E_FUS_models.tsv")
    primary=mod[(mod.fiber=="II")&(mod.variant=="primary")].iloc[0]
    for val,mark in [(False,"o"),(True,"^")]:
        part=coords[coords.sex_male==val]
        b.scatter(part.x_residual,part.y_residual,s=12,marker=mark,facecolor="white",edgecolor=INK,lw=.8)
    xx=np.array([coords.x_residual.min(),coords.x_residual.max()])
    b.plot(xx,primary.beta*xx,color=ORANGE,lw=1.05)
    b.axvline(0,lw=.5,color=RULE,ls=":");b.axhline(0,lw=.5,color=RULE,ls=":")
    b.set(xlabel="FUS change (SD, residual)",ylabel="Post-training log 1RM\n(residual)")
    p.text(21,17.4,"Type II  ·  2,895 groups",color=GREY)
    p.text(113,17.4,"n = 22   ·   ○ women   △ men",color=GREY)
    paired=read("protein_FUS_all_paired_values.tsv")
    averages=read("Fig5_C_FUS_mean_intervals.tsv")
    for i,fibre in enumerate(("I","II")):
        x=21+92*i
        p.panel_letter(2+92*i,57.5,("c","d")[i])
        q=averages.loc[averages.contrast==fibre,"BH_within"].iloc[0]
        p.text(x,62.3,f"Type {fibre}  ·  22 pairs  ·  q = {q:.4f}",color=GREY)
        ax=p.axes(("c","d")[i],x,67,62,21)
        sub=paired[paired.fiber==fibre].sort_values("donor_id")
        for j,r in enumerate(sub.itertuples()):
            off=(j%7-3)*.018
            if pd.isna(r.pre) or pd.isna(r.post):
                t=0 if pd.notna(r.pre) else 1
                ax.scatter(t+off,(r.pre,r.post)[t],s=17,marker="D",color=INK,zorder=4)
            else:
                col=ORANGE if r.post>=r.pre else BLUE
                ax.plot([off,1+off],[r.pre,r.post],marker="o",ms=2.3,lw=.65,color=col,alpha=.72)
        ax.set(xlim=(-.2,1.2),ylim=(10.3,13.48),xticks=[0,1],xticklabels=["Pre","Post"],yticks=[11,12,13],ylabel="Median-scaled\nlog₂ abundance")
        assert len(sub)==23 and len(sub.dropna(subset=["pre","post"]))==22
    p.panel_letter(2,100,"e")
    p.panel_letter(94,100,"f")
    e=p.axes("e",35,109,48,24);f=p.axes("f",113,109,62,24)
    key=[("I","primary"),("I","baseline_protein"),("II","primary"),("II","baseline_protein")]
    mod=mod.set_index(["fiber","variant"]).loc[key].reset_index()
    hc3(e,mod,["I · primary","I · + baseline FUS","II · primary","II · + baseline FUS"],[BLUE,BLUE,ORANGE,ORANGE])
    e.set(xlabel="Strength difference (% per SD)")
    loo=read("Fig5_F_FUS_leave_one.tsv").sort_values("percent_effect")
    f.plot(np.arange(1,len(loo)+1),loo.percent_effect,"o",ms=2.6,color=ORANGE)
    f.axhline(primary.effect,color=GREY,ls="--",lw=.75)
    f.set(xlabel="Omitted participant, ranked by estimate",ylabel="Strength difference (%)",xticks=[1,11,22])
    p.line(2,178,144)
    p.text(2,146,"Type II   ·   Primary +10.21% (95% CI 6.64 to 13.91), joint q = 0.0486   ·   + baseline FUS +6.37%   ·   wild-bootstrap joint q = 0.9591")
    assert len(u)==2895 and len(coords)==22 and len(loo)==22 and abs(primary.effect-10.21306)<1e-5
    p.finish("Fig4_FUS",out,[["a","b"],["c","d"],["e","f"]],[["a","c"],["b","d","f"]])

def draw_rna(read,out):
    p=Plate(166)
    genes=read("S_all_strength_volcano.tsv.gz")
    eps=["GSE137832_1RM","GSE184951_knee","GSE208639_1RM","GSE167186_legpress","GSE167186_grip"]
    axis_labels=["Leg press\n(log slope)", "Knee torque\n(log slope)", "Composite 1RM\nchange (pp)",
                 "Leg press level\n(log slope)", "Grip level\n(log slope)"]
    counts=[11684,13972,11998,10562,10562]
    ns=[18,11,8,51,51]
    for i,ep in enumerate(eps):
        x=12+34.5*i
        letter="abcde"[i]
        p.panel_letter(x-8,20,letter)
        p.text(x-4,25,f"{ep.split('_')[0]} · n = {ns[i]}",color=GREY)
        z=genes[genes.endpoint_id==ep].dropna(subset=["beta","PValue"])
        hit=z.BH_endpoint_layer<.05
        p.text(x-4,30,f"{len(z):,} genes · {sum(hit)} "+("hit" if sum(hit)==1 else "hits"),color=GREY)
        a=p.axes(letter,x,37,25.5,25)
        y=-np.log10(z.PValue.clip(lower=np.finfo(float).tiny))
        a.scatter(z.loc[~hit,"beta"],y[~hit],s=1.4,c="#7592A0",alpha=.34,linewidths=0,rasterized=True)
        a.scatter(z.loc[hit,"beta"],y[hit],s=14,color=ORANGE,lw=0)
        a.axvline(0,color=RULE,lw=.55)
        a.set_xscale("symlog",linthresh=10 if i==2 else .05)
        tick=40 if i==2 else (.05 if i==0 else .1)
        a.set(ylim=(-.13,6.5),yticks=[0,3,6],xticks=[-tick,0,tick],xlabel=axis_labels[i])
        a.xaxis.set_major_formatter(FuncFormatter(lambda val,pos:f"{val:g}".replace("-","−")))
        if i==0:a.set_ylabel("−log₁₀(P)")
        else:a.tick_params(axis="y",labelleft=False)
        assert len(z)==counts[i] and int(hit.sum())==int(i==1)
    p.text(2,80,"Primary q = 0.0408   ·   Across endpoints q = 0.2038   ·   Alternative filter and wild bootstrap q = 1",color=GREY)
    p.line(2,178,84)
    p.panel_letter(2,85.7,"f")
    p.panel_letter(97,85.7,"g")
    a=p.axes("f",17,92,58,24); g=p.axes("g",131,92,44,24)
    coords=read("Fig4_C_donor_coordinates.tsv");mod=read("Fig4_D_model_intervals.tsv")
    for name,col,mark in [("MTF1",BLUE,"o"),("TFAM",PURPLE,"D")]:
        z=coords[coords.name==name]
        v=mod[(mod.name==name)&(mod.variant=="primary")].iloc[0]
        a.scatter(z.x_residual,z.y_residual,s=13,marker=mark,edgecolor=col,facecolor="white",label=name,lw=.85)
        xx=np.array([z.x_residual.min(),z.x_residual.max()])
        a.plot(xx,v.beta*xx,color=col,ls="-" if mark=="o" else "--",lw=.8)
        assert len(z)==8 and abs(v.BH_endpoint_layer-.0407575)<1e-6
    a.set(xlabel="Target-score change (SD, centred)",ylabel="1RM change\n(pp, centred)")
    a.legend(loc="upper right",frameon=False,borderpad=0,handletextpad=.12,labelspacing=.15)
    labels=[v.name+(" · primary" if v.variant=="primary" else " · + baseline RNA") for v in mod.itertuples()]
    hc3(g,mod,labels,[BLUE if v.name=="MTF1" else PURPLE for v in mod.itertuples()])
    g.set(xlabel="1RM change (pp per SD)")
    p.panel_letter(2,128,"h")
    e=read("Fig4_E_log2_expression_changes.tsv")
    matrix=e.iloc[:,2:].T
    assert len(matrix)==8 and list(e.groupby("resource",sort=False).size())==[23,7]
    hm=p.axes("h",15,137,141,14)
    im=hm.imshow(matrix,cmap="RdBu_r",vmin=-2.7,vmax=2.7,aspect="auto",interpolation="nearest")
    hm.axvline(22.5,color="white",lw=1.5)
    hm.set(yticks=[0,7],yticklabels=["1","8"],ylabel="Donor",xticks=np.arange(len(e)),xticklabels=e.gene)
    hm.tick_params(axis="x",length=0,pad=1)
    plt.setp(hm.get_xticklabels(),rotation=90,ha="center",va="top",rotation_mode="default")
    p.text(15,133,"MTF1 · 23/32 targets",color=BLUE)
    p.text(124,133,"TFAM · 7/15",color=PURPLE)
    ca=p.axes(None,163,137,2.8,14);p.fig.colorbar(im,cax=ca,ticks=[-2.7,0,2.7])
    p.text(161,131.8,"Δ log₂ CPM",color=GREY)
    p.finish("Fig5_RNA",out,[list("abcde"),["f","g"]],[],trim_top_mm=17)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    for sub in ["figures","qa","source_data/fig45"]:(args.out/sub).mkdir(exist_ok=True,parents=True)
    root=args.inputs/"source_data"/"fig45"
    used={}
    registry=pd.read_csv(root/"source_manifest.tsv",sep="\t").set_index("file").sha256
    def read(name):
        f=root/name
        sha=hashlib.sha256(f.read_bytes()).hexdigest()
        assert sha==registry[name],name
        used[name]=sha
        dest=args.out/"source_data"/"fig45"/name
        if dest.resolve()!=f.resolve():shutil.copyfile(f,dest)
        return pd.read_csv(f,sep="\t")
    draw_protein(read,args.out);draw_rna(read,args.out)
    pd.DataFrame(sorted(used.items()),columns=["file","sha256"]).to_csv(args.out/"source_data/fig45/source_manifest.tsv",sep="\t",index=False)

if __name__=="__main__":main()
