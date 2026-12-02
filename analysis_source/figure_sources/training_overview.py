"""Summarize resource families for the six fitted tissue or myonuclear contrasts."""
from pathlib import Path
import pandas as pd

def family_summary(nuclear, tissue):
    rows=[]
    for block,base in [
        ("Type_I",nuclear/"results/rna/training"),("Type_IIA",nuclear/"results/rna/training"),
        ("GSE157585_placebo",tissue/"results/training"),("GSE97084_RT18",tissue/"results/training"),
        ("GSE117525_healthy_placebo",tissue/"results/training"),("GSE117525_frail_placebo",tissue/"results/training")]:
        for scenario in ("existing_QC","design_filter"):
            for library in ("Hallmark","Reactome","GO_BP"):
                path=base/block/scenario
                coverage=pd.read_csv(path/(library+"_coverage.tsv"),sep="\t")
                camera=pd.read_csv(path/(library+"_camera.tsv.gz"),sep="\t")
                mean=pd.read_csv(path/(library+"_donor_mean.tsv.gz"),sep="\t")
                rows.append(dict(block=block,expression_scenario=scenario,library=library,declared_sets=len(coverage),
                    measured_2plus=int(coverage.estimable.sum()),new_beyond_15_500=int((coverage.estimable&~coverage.old_15_500_rule).sum()),
                    camera_estimated_BH=int(((camera.BH_declared_library<.05)&camera.scenario.eq("estimated_residual_correlation")).sum()),
                    donor_mean_BH=int((mean.BH_declared_library<.05).sum())))
    return pd.DataFrame(rows)

