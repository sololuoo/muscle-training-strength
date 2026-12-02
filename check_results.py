"""Check reported quantities using the aggregate estimates shipped with the code."""
import csv
import gzip
import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parent / "plot_inputs" / "source_data"

def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def check_members():
    table = read_table(DATA / "Fig3_two_pathways_all_members.tsv.gz")
    records = {(r["pathway"], r["symbol"], r["block"]): r for r in table}
    assert len(table) == len(records) == 6400
    genes = {g for group,g,_ in records if group == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"}
    paired = []
    strength = []
    for gene in genes:
        def get(block):
            return records["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", gene, block]
        training = [get("GSE157585_placebo"), get("GSE97084_RT18")]
        if all(r["status"] == "estimated" for r in training):
            positive = all(float(r["effect"]) > 0 for r in training)
            paired.append(positive)
            if positive and get("GSE137832_1RM")["status"] == "estimated":
                strength.append(get("GSE137832_1RM"))
    counts = dict(measured_in_both=len(paired), positive_in_both=sum(paired),
                  estimable_leg_press=len(strength),
                  positive_slope=sum(float(r["effect"])>0 for r in strength),
                  negative_slope=sum(float(r["effect"])<0 for r in strength),
                  interval_includes_zero=sum(float(r["ci_low"])<=0<=float(r["ci_high"]) for r in strength))
    assert list(counts.values()) == [156,108,101,41,60,99]
    assert all(float(r["n"])==18 for r in strength)
    return counts

def check_protein():
    rows = read_table(DATA/"fig45/Fig5_E_FUS_models.tsv")
    fit = next(r for r in rows if r["fiber"]=="II" and r["variant"]=="primary")
    fields = ("effect","effect_CI_low","effect_CI_high","BH_both_fibers","wild_BH_both_fibers")
    values = {k:float(fit[k]) for k in fields}
    assert int(fit["n"])==22 and fit["gene_symbol"]=="FUS"
    for v,ref,tol in zip(values.values(),[10.21,6.64,13.91,.0486,.9591],[.005,.005,.005,.00005,.00005]):
        assert math.isclose(v,ref,abs_tol=tol)
    extra=next(r for r in rows if r["fiber"]=="II" and r["variant"]=="baseline_protein")
    assert float(extra["effect_CI_low"]) < 0 < float(extra["effect_CI_high"])
    return dict(n=22,**values,baseline_adjusted_effect=float(extra["effect"]))

def check_targets():
    rows=read_table(DATA/"fig45/Fig4_D_model_intervals.tsv")
    summary={}
    for r in rows:
        if r["variant"] == "primary":
            summary[r["name"]] = dict(measured=int(r["measured_genes"]),defined=int(r["definition_genes"]),
                                      n=int(r["n"]),slope_pp=float(r["effect"]),q=float(r["BH_endpoint_layer"]))
    for gene,coverage in (("MTF1",(23,32)),("TFAM",(7,15))):
        s=summary[gene]
        assert (s["measured"],s["defined"])==coverage and s["n"]==8
        assert s["slope_pp"]<0 and round(s["q"],4)==.0408
    return summary

def check_covariance():
    rows=read_table(DATA/"fig6/regulatory_all24_five_variants.tsv")
    counts={}
    for r in rows:
        counts.setdefault((r["pair"],r["lr_id"],r["tf_id"]),set()).add(r["variant"])
    assert len(rows)==120 and len(counts)==24 and all(len(x)==5 for x in counts.values())
    primary=[r for r in rows if r["variant"]=="LR_receptor_removed_TF"]
    signs=[float(r["r"]) for r in primary]
    assert len(primary)==24 and all(float(r["q_planned"])<.05 for r in primary)
    assert sum(v>0 for v in signs)==17 and sum(v<0 for v in signs)==7
    return dict(relations=24,variants=5,positive=17,negative=7)

if __name__=="__main__":
    print(json.dumps(dict(members=check_members(),protein=check_protein(),unsigned_targets=check_targets(),
                          donor_covariance=check_covariance()),indent=2))
