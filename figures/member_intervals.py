"""Draw the three Figure S12 interval pages from the same estimates as Figure 3."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from fig3 import (INK, MUTED, LINE, LONG, LEVEL, ORIGINAL, ENDPOINT, axis, data_tables,
                  forest_rows, inspect_type, page, text)

def supp_header(fig, tag, title, desc):
    text(fig,4,5.4,f"Supplementary Figure S12{tag}",size=10.5,weight="bold")
    text(fig,4,13.2,title,size=9.4,weight="bold")
    text(fig,4,19.0,desc,size=7.3,color=MUTED)


def original_supp(refs):
    f=page(108)
    supp_header(f,"a","Three illustrated members across five strength outcomes",
                "Each column is a different outcome. Relative effects and percentage-point changes retain their original scales.")
    xx=[24.5,55.7,86.9,118.1,149.3]; ww=[23.0]*5
    table=refs.set_index(["symbol","block"])
    hdr=["Adjusted post\\nleg press","Adjusted post\\nknee torque","Composite\\n1RM change","Cross-sectional\\nleg press","Cross-sectional\\ngrip strength"]
    for i,e in enumerate(LONG+LEVEL):
        b=160 if e==LONG[2] else 20
        a=axis(f,xx[i],38.5,ww[i],21.3,e)
        a.set_xlim(-b,b);a.set_ylim(2.5,-.5);a.set_yticks([])
        a.set_xticks([-b,0,b],[f"−{b}","0",f"+{b}"]);a.tick_params(axis="x",length=2,pad=1.5,colors=MUTED)
        a.spines[["top","right","left"]].set_visible(False);a.spines["bottom"].set_color(LINE)
        a.axvline(0,color=LINE,lw=.75,ls="--")
        text(f,xx[i]+ww[i]/2,29,hdr[i].replace("\\n","\n"),ha="center",size=7.1,weight="bold",linespacing=1.05)
        text(f,xx[i]+ww[i]/2,35.5,f"{ENDPOINT[e][1]}  ·  {ENDPOINT[e][2]}",ha="center",size=7.1,color=MUTED)
        for j,g in enumerate(ORIGINAL):
            v=table.loc[g,e]
            if not v.has_interval:
                a.text(0,j,"—",va="center",ha="center",color=MUTED,backgroundcolor="white",size=7.2)
                val="Unavailable"
            else:
                assert -b<=v.ci_low<=v.effect<=v.ci_high<=b
                a.hlines(j,v.ci_low,v.ci_high,color=INK,lw=1)
                a.scatter([v.effect],[j],s=14,c=INK,marker="s" if e==LONG[2] else "o",zorder=3)
                val=f"{v.effect:+.2f}\n[{v.ci_low:+.2f}, {v.ci_high:+.2f}]".replace("-","−")
            text(f,xx[i]+ww[i]/2,71.8+j*8,val,ha="center",size=7,linespacing=1.04)
    for j,g in enumerate(ORIGINAL):
        text(f,4,38.5+(j+.5)*21.3/3,g,style="italic",size=7.4)
        text(f,4,71.8+j*8,g,style="italic",size=7.2)
    text(f,4,95.0,"Points give slopes per SD of RNA. Bars show pointwise HC3+t 95% CIs. The table gives each estimate and interval.",size=7.1)
    text(f,4,100.0,"Longitudinal leg press and knee torque are conditional on baseline. Composite 1RM change is in percentage points.",size=7.1)
    text(f,4,104.0,"The cross-sectional endpoints share 49 older men. CD44 was unavailable in the 18-participant leg press cohort.",size=7.1)
    return f


def selected_supp(selected, ordered, cross_sectional):
    f=page(129)
    if cross_sectional:
        supp_header(f,"c","Cross-sectional strength estimates for the same 12 genes",
                    "Older men with age-adjusted log strength as the outcome. Each endpoint includes 51 men, with 49 men in both.")
        eps=LEVEL; xs=[42,115]; widths=[53,53]; bounds=[20,20]
    else:
        supp_header(f,"b","Longitudinal strength estimates for all 12 interval-selected genes",
                    "All confidence limits fit the linear axes. The full composite 1RM axis extends to ±225 percentage points.")
        eps=LONG; xs=[37,86,135]; widths=[40,40,40]; bounds=[25,25,225]
    top=36
    text(f,8.7,top-2.7,"Gene",weight="bold")
    text(f,27.8,top-2.7,"Train.",ha="center",weight="bold",size=7)
    forest_rows(f,selected,ordered,eps,top,65,xs,widths,bounds,False)
    text(f,4,111.0,"Bars give pointwise HC3+t 95% CIs for strength slopes. Filled points mark intervals excluding zero.",size=7.15)
    text(f,4,116.1,"The paired training signs refer to the MASTERS placebo arm and the GSE97084 resistance training arm, respectively.",size=7.15)
    text(f,4,121.2,"Selection used three longitudinal endpoints across both 200-member sets. None of the 12 genes passed gene-family BH.",size=7.15)
    return f


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.2,'axes.linewidth':.56,
                         'xtick.labelsize':7,'ytick.labelsize':7,'pdf.fonttype':42,
                         'svg.fonttype':'none','svg.hashsalt':'member-interval-figure',
                         'text.color':INK,'axes.labelcolor':INK})
    _, _, selected, reference, ordered = data_tables(args.inputs / 'source_data/Fig3_two_pathways_all_members.tsv.gz')
    with PdfPages(args.out, metadata={'Title':'Supplementary Figure S12. Gene-wise strength intervals','Author':''}) as pdf:
        for fig in (original_supp(reference), selected_supp(selected, ordered, False), selected_supp(selected, ordered, True)):
            inspect_type(fig)
            pdf.savefig(fig, dpi=400, facecolor='white')
            plt.close(fig)


if __name__ == '__main__':
    main()
