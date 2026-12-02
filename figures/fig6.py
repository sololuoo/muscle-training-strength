"""Render spatial expression and paired-leg covariation from the published estimates."""
from pathlib import Path
import argparse
import json

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.cm import ScalarMappable
import numpy as np
import pandas as pd
from submission_layout import require_matplotlib_panel_alignment

WIDTH, HEIGHT = 180, 156
PAGE_WIDTH_MM = 170
MM = 25.4
INK = "#172b34"
MUTED = "#445963"
RULE = "#bac5c9"
POS, NEG = "#96512c", "#2f6586"
GENE_COLORS = {"NDUFS2": "#315d74", "PDLIM3": "#8b5d43"}
ECM = "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"
CELLS = {"FAP": "FAP", "Type_I": "Type I myonuclei", "Endothelial": "Endothelial", "Satellite": "Satellite"}
STEM = "Fig6_SpatialNetwork"


def read_tsv(path):
    return pd.read_csv(path, sep="\t")


def label(fig, x, y, text, **options):
    style = dict(ha="left", va="center", fontsize=7.5, color=INK)
    style.update(options)
    return fig.text(x / WIDTH, 1 - y / HEIGHT, text, **style)


def axis(fig, x, y, width, height):
    return fig.add_axes([x / WIDTH, 1 - (y + height) / HEIGHT, width / WIDTH, height / HEIGHT])


def rule(fig, x0, x1, y, **options):
    style = dict(color=RULE, linewidth=0.5)
    style.update(options)
    fig.add_artist(Line2D([x0 / WIDTH, x1 / WIDTH], [1 - y / HEIGHT] * 2,
                          transform=fig.transFigure, **style))


def panel_letter(fig, x, y, letter):
    label(fig, x, y, letter, weight="bold", fontsize=10.3)


def cohort_key(fig, y, study):
    label(fig, 3, y, study, fontsize=7.6, color=MUTED)


def tissue_maps(fig, base, tables, qa):
    slides = read_tsv(base / "spatial_slides_and_coordinate_bounds.tsv")
    spots = read_tsv(base / "spatial_spot_plot_sources.tsv")
    scales = read_tsv(base / "spatial_feature_coverage_and_scales.tsv").set_index("feature")
    assert len(spots) == 7674 and slides.donor.nunique() == 5
    pairs = slides.groupby("donor")["display_mode"].agg(lambda s: len(s) == 2 and s.eq("IF_overlay").all())
    donor = sorted(pairs[pairs].index)[0]
    selected = slides[slides.donor.eq(donor)].set_index("time").loc[["PRE", "POST"]].copy()
    bounds = scales.loc[ECM]
    assert (bounds["n_measured"], bounds["n_resource"]) == (315, 321)
    norm = Normalize(bounds["min"], bounds["max"])
    times = ["PRE", "POST"]
    groups = [spots[spots["sample"].eq(selected.loc[t, "sample"])].copy() for t in times]
    # Centre each view on all captured spots. Both frames have the same physical field width.
    # The crop covers every displayed spot, with identical proportional padding in both frames.
    side_um = max(max(np.ptp(g.x_lowres), np.ptp(g.y_lowres)) * selected.loc[t, "um_per_lowpx"]
                  for g, t in zip(groups, times)) * 1.24
    selected["frame_width_um"] = side_um
    panel_letter(fig, 3, 17.6, "a")
    axs = []
    for idx, (g, t) in enumerate(zip(groups, times)):
        row = selected.loc[t]
        x = 3.0 + 41.0 * idx
        label(fig, x + 19.6, 23.1, ("Before" if idx == 0 else "After") + " training",
              ha="center")
        ax = axis(fig, x, 26.5, 39.2, 39.2)
        axs.append(ax)
        ax.set_facecolor("#071118")
        cx = (g.x_lowres.min() + g.x_lowres.max()) / 2.0
        cy = (g.y_lowres.min() + g.y_lowres.max()) / 2.0
        side = side_um / row.um_per_lowpx
        x0, y0 = cx - side / 2.0, cy - side / 2.0
        ax.set_xlim(x0, x0 + side)
        ax.set_ylim(y0 + side, y0)
        ax.set_aspect("equal")
        size = (row.spot_diameter_lowpx * 39.2 * PAGE_WIDTH_MM / WIDTH / side / MM * 72) ** 2
        ax.scatter(g.x_lowres, g.y_lowres, c=g[ECM], s=size, cmap="cividis", norm=norm,
                   rasterized=True, linewidths=0, edgecolors="none")
        bx, by = x0 + 0.065 * side, y0 + 0.925 * side
        ax.plot([bx, bx + 500 / row.um_per_lowpx], [by, by], color="white",
                lw=1.4, solid_capstyle="butt")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        selected.loc[t, ["crop_xlow", "crop_xhigh", "crop_ylow", "crop_yhigh"]] = [
            x0, x0 + side, y0, y0 + side]
        assert g.x_lowres.between(x0, x0 + side).all() and g.y_lowres.between(y0, y0 + side).all()
    label(fig, 3.0, 69.2, "500 µm  ·  315/321 ECM genes", fontsize=7.2)
    label(fig, 3.0, 74.2, "ECM RNA, mean log1p(CP10K)", fontsize=7.2)
    cax = axis(fig, 53.0, 68.1, 28.3, 2.0)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap="cividis"), cax=cax, orientation="horizontal")
    cb.set_ticks([bounds["min"], bounds["max"]])
    cb.set_ticklabels([f"{bounds['min']:.2f}", f"{bounds['max']:.2f}"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=1.8, pad=1.1, labelsize=7)
    selected.reset_index().to_csv(tables / "spatial_map_fields.tsv", sep="\t", index=False)
    pd.concat(groups)[["spot_id", "sample", "donor", "time", "x_lowres","y_lowres",ECM]].to_csv(
        tables / "spatial_map_spots.tsv", sep="\t", index=False)
    qa["ECM"] = dict(displayed_donor=donor,spot_count=sum(map(len,groups)),
                     all_sections=len(slides),all_spots=len(spots),feature=ECM,
                     measured=315,defined=321,scale=bounds["scale"],
                     limits=[float(bounds["min"]),float(bounds["max"])],field_width_um=float(side_um))
    return axs


def spatial_effects(fig, base, tables):
    records = read_tsv(base / "spatial_existing_gene_model_results.tsv")
    omitted, = [scenario for scenario in records.scenario.unique() if scenario.startswith("exclude_")]
    names = {"primary": "Whole tissue", "if_mask_sensitivity": "Tissue mask", omitted: "Omit one pair"}
    m = records.set_index(["gene_symbol", "scenario"])
    panel_letter(fig, 89, 17.6, "b")
    label(fig, 89.3, 23.1, "Model", color=MUTED, fontsize=7.0)
    label(fig, 118.5, 23.1, "Pairs", color=MUTED, ha="center", fontsize=7.0)
    label(fig, 145.5, 23.1, "Post − pre", color=MUTED, ha="center", fontsize=7.0)
    label(fig, 172.1, 23.1, "BH q", color=MUTED, ha="center", fontsize=7.0)
    ax = axis(fig, 126.5, 27.3, 35.8, 41.5)
    ax.set_xlim(-.36, .024)
    ax.set_ylim(68.8, 27.3)
    ax.axvline(0, lw=.9, color=MUTED)
    ax.set_xticks([-.3,-.2,-.1,0])
    ax.set_xticklabels(["−0.3","−0.2","−0.1","0"])
    ax.set_yticks([])
    ax.set_xlabel("log₂ fold change", labelpad=1.8)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x", pad=1.3)
    for idx, (gene, title_y, ys) in enumerate([("NDUFS2", 28.4, [33.2,37.7,42.2]),
                                              ("PDLIM3", 49.6, [54.4,58.9,63.4])]):
        label(fig, 89.3, title_y, gene, fontsize=7.6, weight="bold", color=GENE_COLORS[gene])
        for scenario, y in zip(names, ys):
            r = m.loc[(gene, scenario)]
            assert not isinstance(r,pd.DataFrame)
            label(fig, 89.3, y, names[scenario], fontsize=7.15)
            label(fig, 118.5, y, str(int(r.n_pairs)), ha="center", fontsize=7.15)
            ax.scatter(r.logFC, y, marker=["o","s"][idx],s=21,facecolor=GENE_COLORS[gene],
                       edgecolor="white",linewidth=.4,zorder=3)
            label(fig, 172.1, y, f"{r.BH:.3f}", ha="center", fontsize=7.15)
    records[records.scenario.isin(names)].to_csv(tables/"paired_spatial_models.tsv",sep="\t",index=False)


def signed_counts(fig, base, tables, qa):
    panel_letter(fig, 3, 100.0, "c")
    d = read_tsv(base / "regulatory_all24_relations_unchanged.tsv")
    assert d.relation_id.nunique() == len(d) == 24
    cases=[("FAP","FAP"),("Type_I","Type_I"),("Endothelial","FAP"),
           ("FAP","Type_I"),("Type_I","Satellite")]
    agg = read_tsv(base/"Fig6B_grouped_edges.tsv")
    count = agg.pivot_table(index=["sender","receiver"],columns="sign",values="n",aggfunc="sum",fill_value=0)
    assert set(cases)==set(count.index)
    rows=count.loc[cases].astype(int)
    assert rows.positive.sum()==17 and rows.negative.sum()==7
    check=d.assign(positive=d.r.gt(0),negative=d.r.lt(0)).groupby("pair")[["positive","negative"]].sum()
    assert all(check.loc[s+"__"+r].equals(rows.loc[(s,r),["positive","negative"]]) for s,r in cases)
    posx,negx=65.9,80.3
    label(fig,3.5,106.3,"Sender",color=MUTED,fontsize=7.15)
    label(fig,31,106.3,"Receiver",color=MUTED,fontsize=7.15)
    label(fig,posx,106.3,"Positive",color=POS,fontsize=7.15,ha="right")
    label(fig,negx+2,106.3,"Negative",color=NEG,fontsize=7.15,ha="right")
    rule(fig,3,83,109.2)
    y_positions=[113.4,119.4,125.4,131.4,137.4]
    for (sender,receiver),y in zip(cases,y_positions):
        point=rows.loc[(sender,receiver)]
        label(fig,3.5,y,CELLS[sender],fontsize=7.15)
        label(fig,31,y,CELLS[receiver],fontsize=7.15)
        for key,x,color in [("positive",posx,POS),("negative",negx+2,NEG)]:
            value=int(point[key])
            if value:
                span=value*1.03
                fig.add_artist(Rectangle(((x-3-span)/WIDTH,1-(y+0.7)/HEIGHT),
                                         span/WIDTH,1.4/HEIGHT,transform=fig.transFigure,
                                         color=color,linewidth=0,alpha=.65))
            label(fig,x,y,str(value),ha="right",fontsize=7.6)
    rule(fig,3,83,141)
    label(fig,3.5,145,"All 24 associations",weight="bold")
    label(fig,posx,145,"17",color=POS,ha="right",weight="bold")
    label(fig,negx+2,145,"7",color=NEG,ha="right",weight="bold")
    rows.reset_index().to_csv(tables/"cell_context_directions.tsv",sep="\t",index=False)
    qa["relations"] = dict(total=24,positive=17,negative=7,
                           per_donor_counts=dict(d.n.value_counts().sort_index().items()),
                           targets_1_to_4=int(d.signed_targets_after.between(1,4).sum()))


def donor_association(fig,base,tables,qa):
    panel_letter(fig,89,100.0,"d")
    d = read_tsv(base/"regulatory_all24_relations_unchanged.tsv").set_index("relation_id")
    r = d.loc["R04"]
    assert r.variant=="self_ligand_receptor_removed_TF" and r.signed_targets_after==113
    points = read_tsv(base/"regulatory_illustrative_donor_coordinates.tsv")
    key="|".join([r.pair,r.ligand,r.receptor,r.source])
    points=points[points.relation.eq(key)].copy()
    assert points.donor_id.nunique()==int(r.n)==18
    assert len(points)==18 and points.disease.value_counts().to_dict()=={"Control":10,"T2D":8}
    ax=axis(fig,106,106.7,68.5,26)
    ax.axhline(0,color=RULE,lw=.65,zorder=0)
    ax.axvline(0,color=RULE,lw=.65,zorder=0)
    for g,marker,fill,name in [("Control","o","white","Control (10)"),("T2D","^",INK,"T2D (8)")]:
        a=points[points.disease.eq(g)]
        ax.scatter(a.LR_expression_potential_change,a.receiver_target_response_change,
                   s=21,marker=marker,facecolors=fill,edgecolors=INK,linewidth=.75,label=name,zorder=3)
    ax.set_xlim(-2.5,1.95)
    ax.set_ylim(-2.55,3.15)
    assert points.LR_expression_potential_change.between(*ax.get_xlim()).all()
    assert points.receiver_target_response_change.between(*ax.get_ylim()).all()
    ax.set_xticks([-2,-1,0,1]);ax.set_yticks([-2,0,2])
    ax.set_xlabel("Mean leg difference in FN1 and CD44 (log₂ CPM)",labelpad=1.35)
    ax.set_ylabel("SMAD3 target score\ndifference (t units)",labelpad=1.6)
    ax.tick_params(pad=1.5)
    for x, mk, fill, lab in [(108.5, "o", "white", "Control (10)"), (137.0, "^", INK, "T2D (8)")]:
        fig.add_artist(Line2D([x/WIDTH], [1-104.4/HEIGHT], transform=fig.transFigure,
                              marker=mk, markerfacecolor=fill, markeredgecolor=INK,
                              markeredgewidth=.75, markersize=4, linestyle="none"))
        label(fig, x + 2.0, 104.4, lab, fontsize=7.0)
    variants=read_tsv(base/"regulatory_all24_five_variants.tsv")
    v=variants[(variants.lr_id==r.lr_id)&(variants.tf_id==r.tf_id)&(variants.pair==r.pair)&
               (variants.variant=="ligand_only")].iloc[0]
    label(fig,89.3,146.1,f"Shared inputs removed: r = {r.r:.3f} (95% CI {r.CI_low:.3f}–{r.CI_high:.3f})",
          fontsize=7.05)
    label(fig,89.3,151.3,f"BH q = {r.BH_planned:.4f}  ·  Ligand-only sensitivity q = {v.q_planned:.4f}",
          fontsize=7.05)
    points.to_csv(tables/"FAP_R04_donor_coordinates.tsv",sep="\t",index=False)
    qa["R04"] = dict(n=int(r.n),r=float(r.r),approximate_pointwise_95_CI=[float(r.CI_low),float(r.CI_high)],
                     primary_q=float(r.BH_planned),primary_variant=r.variant,signed_targets=int(r.signed_targets_after),
                     ligand_only_r=float(v.r),ligand_only_q=float(v.q_planned))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    base=args.inputs/"source_data"/"fig6"
    figures=args.out/"figures";tables=args.out/"source_data"/"fig6";qa_dir=args.out/"qa"
    for folder in [figures,tables,qa_dir]:
        folder.mkdir(parents=True,exist_ok=True)
    mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":7.4,"axes.labelsize":7.35,
                         "xtick.labelsize":7.0,"ytick.labelsize":7.0,"axes.linewidth":.55,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":INK,
                         "axes.edgecolor":MUTED,"text.color":INK,"xtick.color":INK,"ytick.color":INK,
                         "xtick.major.width":.55,"ytick.major.width":.55,"xtick.major.size":2.25,
                         "ytick.major.size":2.25,"legend.frameon":False,"pdf.fonttype":42,
                         "svg.fonttype":"none","svg.hashsalt":"paired-muscle-spatial-covariation"})
    fig=plt.figure(figsize=(PAGE_WIDTH_MM/MM,HEIGHT/MM),facecolor="white")
    qa={}
    cohort_key(fig,9.5,"GSE270703  ·  5 donors  ·  10 sections")
    maps=tissue_maps(fig,base,tables,qa)
    spatial_effects(fig,base,tables)
    rule(fig,3,176,81.1,color="#8297a0",linewidth=.7)
    cohort_key(fig,91.7,"E-MTAB-15009  ·  18 donors")
    signed_counts(fig,base,tables,qa)
    donor_association(fig,base,tables,qa)
    fig.canvas.draw()
    md=[[x*WIDTH,y*HEIGHT,a*WIDTH,b*HEIGHT] for x,y,a,b in [ax.get_position().bounds for ax in maps]]
    assert np.allclose(md[0][1:],md[1][1:],atol=.05)
    alignment_path=qa_dir/(STEM+".alignment.json")
    require_matplotlib_panel_alignment(fig,axes=maps,panel_ids=["pre","post"],row_groups=[["pre","post"]],
                                       json_out=alignment_path,tolerance_pt=1.5)
    qa["figure_mm"]=[PAGE_WIDTH_MM,HEIGHT]
    qa["spatial_ranges_note"]="No model confidence limits were available in the deposited three-contrast table."
    for extension in ["pdf","svg","png"]:
        fig.savefig(figures/(STEM+"."+extension),format=extension,dpi=600,facecolor="white")
    (qa_dir/"fig6_sources.json").write_text(json.dumps(qa,indent=2,default=int)+"\n")
    plt.close(fig)


if __name__=="__main__":
    main()
