"""Draw the main Figure 3 from the published, frozen gene-level estimates."""
import argparse
import hashlib
import json
import platform
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd


MATRIX = "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
OXIDATIVE = "HALLMARK_OXIDATIVE_PHOSPHORYLATION"
SETS = [MATRIX, OXIDATIVE]
TRAIN = ["GSE157585_placebo", "GSE97084_RT18"]
LONG = ["GSE137832_1RM", "GSE184951_knee", "GSE208639_1RM"]
LEVEL = ["GSE167186_legpress", "GSE167186_grip"]
BLOCKS = ["Type_I", "Type_IIA", "FAP", "Endothelial", "Pericyte", "Satellite", "Immune",
          *TRAIN, "GSE117525_healthy_placebo", "GSE117525_frail_placebo", *LONG, *LEVEL]
ROW_LABELS = [
    "Type I myonuclei", "Type IIA myonuclei", "FAP", "Endothelial",
    "Pericyte", "Satellite", "Immune", "MASTERS · placebo", "GSE97084 · resistance",
    "GSE117525 · healthy", "GSE117525 · (pre-)frail",
    "Adjusted leg press (18)", "Adjusted knee torque (11)", "Composite 1RM change (8)",
    "Leg press level (51)", "Grip strength level (51)",
]
ENDPOINT = {
    LONG[0]: ("Adjusted post leg press", "n = 18", "%"),
    LONG[1]: ("Adjusted post knee torque", "n = 11", "%"),
    LONG[2]: ("Composite 1RM change", "n = 8", "pp"),
    LEVEL[0]: ("Leg press level", "n = 51", "%"),
    LEVEL[1]: ("Grip strength level", "n = 51", "%"),
}
EXPECTED = {
    LONG[0]: {"GJA1", "GAS1", "NNMT", "PCOLCE2", "COX7C", "NDUFA4", "NDUFB6"},
    LONG[1]: set(),
    LONG[2]: {"GPX7", "CPT1A", "ITGAV", "PFN2", "SLC25A5"},
}
ORIGINAL = ["FN1", "CD44", "NDUFS2"]
INK, MUTED, LINE = "#233641", "#536570", "#B9C4C8"
NEG, POS, MISSING = "#326E98", "#B65334", "#C4CBD0"
WHITE = "#FFFFFF"
CMAP = LinearSegmentedColormap.from_list("member_effect", [NEG, "#A5C6D9", "#FBFAF6", "#E1A58B", POS])
CMAP.set_bad(MISSING)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fp:
        for chunk in iter(lambda: fp.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def page(height):
    return plt.figure(figsize=(170 / 25.4, height / 25.4), facecolor=WHITE)


def inspect_type(fig):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    frame = fig.bbox
    labels = [v for v in fig.findobj(matplotlib.text.Text) if v.get_visible() and v.get_text().strip()]
    outside = []
    for label in labels:
        box = label.get_window_extent(renderer)
        if box.width == 0 or box.height == 0:
            continue
        if min(box.x0-frame.x0, box.y0-frame.y0, frame.x1-box.x1, frame.y1-box.y1) < -0.5:
            outside.append(label.get_text())
    assert not outside, outside
    smallest = min(label.get_fontsize() for label in labels)
    assert smallest >= 7
    return {"minimum_type_pt": smallest, "visible_text_objects": len(labels), "clipped_text": outside}


def size_mm(fig):
    return 180, fig.get_figheight() * 25.4


def text(fig, x, y, content, *, size=7.2, color=INK, **kw):
    w, h = size_mm(fig)
    return fig.text(x / w, 1 - y / h, content, va="center", fontsize=size,
                    color=color, **kw)


def axis(fig, x, y, width, height, name):
    w, h = size_mm(fig)
    return fig.add_axes([x / w, 1 - (y + height) / h, width / w, height / h], label=name)


def panel_letter(fig, tag, y):
    text(fig, 2.0, y, tag, weight="bold", size=10.4)


def data_tables(src):
    d = pd.read_csv(src, sep="\t", dtype={"symbol": str})
    assert len(d) == 6400 and not d.duplicated(["pathway", "symbol", "block"]).any()
    assert set(d.block) == set(BLOCKS) and set(d.pathway) == set(SETS)
    assert d.groupby("pathway").symbol.nunique().tolist() == [200, 200]
    assert d.symbol.nunique() == 400
    tr = d.loc[d.block.isin(TRAIN)].pivot(index=["pathway", "symbol"], columns="block", values="effect")
    tr = tr.rename(columns=dict(zip(TRAIN, ["masters_log2FC", "gse97084_log2FC"])))
    tr["jointly_estimable_training"] = tr.notna().all(axis=1)
    tr["positive_in_both_training_studies"] = tr["jointly_estimable_training"] & (tr["masters_log2FC"] > 0) & (tr["gse97084_log2FC"] > 0)
    strength = d[d.block.isin(LONG + LEVEL)].merge(tr.reset_index(), on=["pathway", "symbol"], validate="many_to_one")
    strength["has_interval"] = strength.ci_low.notna() & strength.ci_high.notna()
    assert strength.has_interval.equals(strength.effect.notna())
    strength["interval_side"] = np.select(
        [~strength.has_interval, strength.ci_low.gt(0), strength.ci_high.lt(0)],
        ["unavailable", "above_zero", "below_zero"], default="includes_zero")
    hits = strength[strength.block.isin(LONG) & strength.interval_side.isin(["above_zero", "below_zero"])]
    assert {e: set(hits.loc[hits.block.eq(e), "symbol"]) for e in LONG} == EXPECTED
    assert hits.symbol.nunique() == len(hits) == 12
    selected = strength[strength.symbol.isin(hits.symbol)].copy()
    selected["trigger_endpoint"] = selected.symbol.map(hits.set_index("symbol")["block"])
    selected["selected_in_this_endpoint"] = selected.block.eq(selected.trigger_endpoint)
    selected["training_direction"] = np.where(selected.positive_in_both_training_studies, "+/+", "−/+")
    assert (selected.shape[0] == 60 and selected.has_interval.all()
            and (selected.q > 0.05).all() and (selected.gse97084_log2FC > 0).all())
    assert set(selected.loc[selected.masters_log2FC.lt(0), "symbol"]) == {"NNMT", "PCOLCE2", "PFN2"}
    forest_order = selected[["pathway", "symbol"]].drop_duplicates().sort_values(["pathway", "symbol"]).symbol.to_list()
    summary = []
    for term in SETS:
        t = tr.loc[term]
        for e in LONG:
            sub = strength[strength.pathway.eq(term) & strength.block.eq(e)]
            for scope, v in [("whole_set", sub), ("both_training_positive", sub[sub.positive_in_both_training_studies])]:
                summary.append(dict(pathway=term, endpoint=e, scope=scope,
                                    jointly_estimable=int(t.jointly_estimable_training.sum()),
                                    both_positive=int(t.positive_in_both_training_studies.sum()), defined=len(v),
                                    positive=int(v.effect.gt(0).sum()), negative=int(v.effect.lt(0).sum()),
                                    unavailable=int((~v.has_interval).sum()), intervals=int(v.has_interval.sum()),
                                    ci_above=int(v.ci_low.gt(0).sum()), ci_below=int(v.ci_high.lt(0).sum()),
                                    ci_includes_zero=int(v.interval_side.eq("includes_zero").sum())))
    summary = pd.DataFrame(summary)
    assert (summary.positive + summary.negative + summary.unavailable == summary.defined).all()
    assert (summary.ci_above + summary.ci_below + summary.ci_includes_zero == summary.intervals).all()
    refs = strength[strength.symbol.isin(ORIGINAL)].copy()
    assert len(refs) == 15 and refs.has_interval.sum() == 14
    return d, summary, selected, refs, forest_order


def heatmaps(fig, d):
    panel_letter(fig, "a", 3.5)
    x0 = 39.0
    for k, (t, name) in enumerate(zip(SETS, ["Matrix-related  ·  Hallmark EMT", "Oxidative phosphorylation"])):
        x = x0 + 70.2 * k
        text(fig, x + 33.6, 9.4, name, size=7.8, weight="bold", ha="center")
        ax = axis(fig, x, 12, 67.0, 44.8, name)
        a = d[d.pathway.eq(t)].pivot(index="block", columns="symbol", values="effect").reindex(BLOCKS)
        a = a.reindex(sorted(a.columns), axis=1)
        norm = np.array([0.5] * 11 + [12] * 5)
        ax.imshow(np.ma.masked_invalid(a.to_numpy() / norm[:, None]), interpolation="nearest",
                  vmin=-1, vmax=1, aspect="auto", cmap=CMAP)
        for j in [6.5, 10.5, 13.5]:
            ax.axhline(j, c="white", lw=0.85)
        ax.set_axis_off()
    for j, val in enumerate(ROW_LABELS):
        text(fig, x0 - 1.15, 12 + 2.8 * (j + 0.5), val, size=7, ha="right")
    key = axis(fig, 3, 59.0, 22.4, 1.9, "effect_key")
    key.imshow(np.linspace(-1, 1, 150)[None, :], cmap=CMAP, aspect="auto")
    key.set_axis_off()
    text(fig, 26.8, 60.0, "Negative to positive", size=7)
    key2 = axis(fig, 53.6, 59.0, 2.3, 1.9, "missing_key")
    key2.add_patch(Rectangle((0, 0), 1, 1, fc=MISSING, ec="none"))
    key2.set_axis_off()
    text(fig, 57.0, 60.0, "Unavailable", size=7)
    text(fig, 77.8, 60.0, "Colour limits: ±0.5 log₂ fold change, ±12% or ±12 pp", size=7)


def counts_panel(fig, counts):
    panel_letter(fig, "b", 69.4)
    t = counts[counts.scope.eq("both_training_positive")].set_index(["pathway", "endpoint"])
    ys = [82.2, 86.1, 90.0]
    text(fig, 3, 77.9, "Endpoint (participants)", size=7, weight="bold")
    for y, e in zip(ys, LONG):
        text(fig, 3, y, ROW_LABELS[BLOCKS.index(e)], size=7)
    for col, (term, label) in enumerate(zip(SETS, ["Matrix-related", "Oxidative phosphorylation"])):
        s = t.loc[term].iloc[0]
        x = 46 + 69.4 * col
        text(fig, x+26.8, 74.4, f"{label}   {s.both_positive}/{s.jointly_estimable}", size=7.3, weight="bold", ha="center")
        centers = [x-1.1, x+13.3, x+29.0, x+51.1]
        for xx, h, co in zip(centers, ["Positive", "Negative", "Missing", "CI spans 0"], [POS, NEG, MUTED, INK]):
            text(fig, xx, 78.2, h, size=7, weight="bold", ha="center", color=co)
        for y, e in zip(ys, LONG):
            r = t.loc[term, e]
            for xx, val, co in zip(centers, [r.positive, r.negative, r.unavailable, f"{r.ci_includes_zero}/{r.intervals}"],
                                    [POS, NEG, MUTED, INK]):
                text(fig, xx, y, str(val), size=7.2, color=co, ha="center")


def forest_rows(fig, data, ordered, endpoints, top, height, xs, widths, bounds, main, group_marks=True):
    records = data.set_index(["symbol", "block"], verify_integrity=True)
    names = data.drop_duplicates("symbol").set_index("symbol")
    terms = names.loc[ordered, "pathway"].tolist()
    gap_before = [k for k in range(1,len(ordered)) if terms[k] != terms[k-1]]
    positions = [i + 0.63 * sum(i >= split for split in gap_before) for i in range(len(ordered))]
    total = positions[-1] + 1
    def y_at(y):
        return top + height * (y + 0.5) / total
    for g, pos in zip(ordered, positions):
        text(fig, 8.7, y_at(pos), g, style="italic", size=7.0)
        if main or group_marks:
            text(fig, 27.8, y_at(pos), names.at[g, "training_direction"], size=7.0, color=MUTED, ha="center")
    if group_marks:
        for term, name in zip(SETS, ["Matrix", "Oxidative"]):
            group_positions = [p for p, t in zip(positions, terms) if t == term]
            if group_positions:
                mid = y_at((min(group_positions)+max(group_positions))/2)
                text(fig, 3, mid, name, ha="center", rotation=90, size=7, color=MUTED)
    for j, e in enumerate(endpoints):
        a = axis(fig, xs[j], top, widths[j], height, e)
        b= bounds[j]
        a.set_xlim(-b, b)
        a.set_ylim(positions[-1]+0.5, -0.5)
        a.set_yticks([])
        a.set_xticks([-b, 0, b], [f"−{b:g}", "0", f"+{b:g}"])
        a.tick_params(axis="x", direction="out", length=2, pad=1.7, colors=MUTED)
        a.spines[["top", "left", "right"]].set_visible(False)
        a.spines["bottom"].set_color(LINE)
        a.axvline(0, c="#83949D", ls=(0, (2.5,2.8)), lw=0.66, zorder=0)
        if gap_before:
            for split in gap_before:
                a.axhline((positions[split]+positions[split-1])/2, c="#DFE5E7", lw=0.55)
        for g, pos in zip(ordered, positions):
            v = records.loc[g, e]
            if not v.has_interval:
                a.text(0, pos, "—", color=MUTED, size=7.4, va="center", ha="center",
                       bbox=dict(facecolor="white", edgecolor="none", pad=0.15))
                continue
            lo, val, hi = float(v.ci_low), float(v.effect), float(v.ci_high)
            hit = v.interval_side in ("above_zero", "below_zero")
            c = (POS if lo>0 else NEG) if hit else "#536771"
            clipped = lo < -b or hi>b
            if clipped and not (main and g=="PCOLCE2" and e==LONG[2]):
                raise ValueError(f"Unplanned clipping: {g}, {e}, {lo}, {hi}")
            assert -b<=val<=b
            a.hlines(pos, max(lo,-b), min(hi,b), color=c, lw=1.15 if hit else .77, zorder=2)
            a.scatter([val], [pos], s=15 if hit else 10.5, marker="s" if e==LONG[2] else "o",
                      c=c if hit else WHITE, edgecolors=c, linewidths=.73, zorder=4)
            if clipped:
                for edge, mark in ((-b,"<"), (b,">")):
                    a.scatter([edge],[pos],s=13,marker=mark,c=c,linewidths=0,zorder=3,clip_on=False)
        name, n, unit = ENDPOINT[e]
        text(fig, xs[j]+widths[j]/2, top-6.5, name, ha="center", size=7.2, weight="bold")
        text(fig, xs[j]+widths[j]/2, top-2.7, f"{n}  ·  {unit} per SD", ha="center", size=7.0, color=MUTED)


def main_figure(d, counts, selected, genes):
    fig=page(168)
    heatmaps(fig,d)
    counts_panel(fig,counts)
    panel_letter(fig,"c",96.0)
    top,h=109.5,44.7
    text(fig,8.7,top-2.7,"Gene",size=7.2,weight="bold")
    text(fig,27.8,top-2.7,"Train.",size=7,weight="bold",ha="center")
    forest_rows(fig,selected,genes,LONG,top,h,[36.6,85.7,134.8],[40.5,40.5,40.5],[25,25,90],True)
    text(fig,3,161.2,"Filled point: pointwise 95% CI excludes 0",size=7)
    outlying=selected.loc[(selected.symbol=="PCOLCE2")&(selected.block==LONG[2])].iloc[0]
    foot=f"Arrows: PCOLCE2 95% CI, {outlying.ci_low:+.2f} to {outlying.ci_high:+.2f} pp"
    text(fig,3,165,foot.replace("-","−"),size=7,color=MUTED)
    return fig


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True,help="Frozen release/render_inputs directory.")
    p.add_argument("--out",type=Path,required=True,help="New presentation-only release root.")
    a=p.parse_args(); root=a.out.resolve()
    src=a.inputs.resolve()/"source_data/Fig3_two_pathways_all_members.tsv.gz"
    figdir=root/"figures";sd=root/"source_data";qa=root/"qa"
    for path in [figdir,sd,qa]:path.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":7.2,"axes.linewidth":.56,
                         "xtick.labelsize":7,"ytick.labelsize":7, "pdf.fonttype":42,
                         "svg.fonttype":"none", "svg.hashsalt":"member-interval-figure",
                         "text.color":INK,"axes.labelcolor":INK})
    d,counts,selected,refs,genes=data_tables(src)
    shutil.copyfile(src, sd/src.name)
    counts.to_csv(sd/"Fig3_counts_by_scope.tsv",sep="\t",index=False)
    keep=["pathway","symbol","block","n","status","model","effect","ci_low","ci_high",
          "unit","p","q","wild_q","family_n","masters_log2FC","gse97084_log2FC",
          "positive_in_both_training_studies","interval_side"]
    selected[keep+["training_direction","trigger_endpoint","selected_in_this_endpoint"]].to_csv(
        sd/"Fig3_selected_members_all_endpoints.tsv",sep="\t",index=False,na_rep="NA")
    refs[keep].to_csv(sd/"Fig3_original_examples_all_endpoints.tsv",sep="\t",index=False,na_rep="NA")
    f=main_figure(d,counts,selected,genes)
    geometry = {"Fig3": inspect_type(f)}
    for ext in ["pdf","svg","png"]:
        f.savefig(figdir/f"Fig3_Members.{ext}",dpi=600,facecolor=WHITE)
    plt.close(f)
    out={"source_sha256":digest(src),"frozen_rows":len(d),"unique_symbols":int(d.symbol.nunique()),
         "main_size_mm":[170,168],"type_and_page_bounds":geometry,"primary_gene_models_refitted":0,"originals":[*ORIGINAL],
         "genes_by_set_order":genes,"main_intervals":int(selected.block.isin(LONG).sum()),
         "selected_five_endpoint_rows":int(len(selected)),"missing_original_example":refs.loc[~refs.has_interval,["symbol","block"]].to_dict("records"),
         "selection":"Two illustrated sets; any pointwise CI in three longitudinal outcomes with lower>0 or upper<0",
         "selected_endpoint_gene_family_BH_below_0.05":int(selected.loc[selected.selected_in_this_endpoint,"q"].lt(.05).sum()),
         "matplotlib":matplotlib.__version__,"pandas":pd.__version__,"numpy":np.__version__,"python":platform.python_version()}
    (qa/"Fig3_verification.json").write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
