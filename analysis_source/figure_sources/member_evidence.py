"""Join complete public training and strength models to MSigDB 2025.1.Hs membership.

Run after the training, nuclear_models and RNA strength workflows. Each input is a
directory or file argument. Outputs use source_data/ for rendering and results/
for the normalized, queryable database. The script does not read release estimates.
"""
import argparse
import gzip
import json
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd


TRAIN = {"Type_I":18,"Type_IIA":16,"FAP":18,"Endothelial":18,"Pericyte":8,
         "Satellite":17,"Immune":13,"GSE157585_placebo":24,"GSE97084_RT18":18,
         "GSE117525_healthy_placebo":18,"GSE117525_frail_placebo":14}
NUCLEAR = ("Type_I","Type_IIA")
INTERSTITIAL = ("FAP","Endothelial","Pericyte","Satellite","Immune")
FOCAL_BULK = ("GSE157585_placebo","GSE97084_RT18")
STRENGTH = ("GSE137832_1RM","GSE184951_knee","GSE208639_1RM","GSE167186_legpress","GSE167186_grip")
FOCAL = ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION","HALLMARK_OXIDATIVE_PHOSPHORYLATION")
EXAMPLES = ("FN1","CD44","NDUFS2")
LIBRARIES = {"Hallmark":"h.all","Reactome":"c2.cp.reactome","GO_BP":"c5.go.bp"}
EVIDENCE = ["symbol","status","block","design_n","source_id_count","family_n","family","unit","model",
            "effect","p","q","feature_id","n","ci_low","ci_high","beta_model","t_HC3","wild_q","max_hat","max_cook"]
CROSSWALK = ["block","feature_id","symbol","selected_for_gene_result","retained_in_original_filter",
             "mapping_admissible","mapping_reason","ensembl_mapping_n","symbol_mapping_n",
             "source_symbol_n","source_locus_n","linked_result_symbol"]


def read(path):
    with path.open("rb") as stream: compressed=stream.read(2)==b"\x1f\x8b"
    return pd.read_csv(path,sep="\t",compression="gzip" if compressed else None,low_memory=False,
                       keep_default_na=False,na_values=["","NA","NaN"],dtype={"feature_id":"str"})


def write(frame,path):
    if path.name.endswith(".gz"):
        with path.open("wb") as f, gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0,compresslevel=5) as gz:
            frame.to_csv(gz,sep="\t",index=False,na_rep="NA")
    else:frame.to_csv(path,sep="\t",index=False,na_rep="NA")


def membership(folder):
    rows=[]
    for library,prefix in LIBRARIES.items():
        with (folder/(prefix+".v2025.1.Hs.symbols.gmt")).open(encoding="utf8") as source:
            for line in source:
                name,_,*symbols=line.rstrip("\r\n").split("\t")
                rows.extend((library,name,s) for s in sorted(set(symbols)) if s)
    out=pd.DataFrame(rows,columns=["library","pathway","symbol"])
    if out.duplicated().any():raise ValueError("Duplicate library/pathway/symbol key in GMT files")
    assert len(out)==721108 and out.pathway.nunique()==9420 and out.symbol.nunique()==18647
    return out


def boolean(series):
    result=series.map({True:True,False:False,"TRUE":True,"FALSE":False,"True":True,"False":False})
    if result.isna().any():raise ValueError(f"Undefined flag in {series.name}")
    return result.astype(bool)


def initial(symbols,block,n,ledger,keep):
    fr=pd.DataFrame(index=symbols)
    fr["status"]="absent_from_mapped_scope";fr["block"]=block;fr["design_n"]=n
    matched=ledger.loc[ledger.symbol.notna()].copy()
    fr["source_id_count"]=matched.groupby("symbol").size().reindex(symbols)
    for key,label in [(keep,"filtered_original"),("mapping_admissible","mapping_not_admissible")]:
        if key in matched:
            flags=boolean(matched[key]).groupby(matched.symbol).any()
            fr.loc[fr.index.isin(flags[~flags].index),"status"]=label
    return fr


def assign(fr,model,columns):
    model=model.set_index("symbol")
    if not model.index.is_unique:
        raise ValueError("More than one model estimate for an original representative symbol")
    common=fr.index.intersection(model.index)
    for dest,src in columns.items():
        if src in model: fr[dest]=model[src].reindex(fr.index)
    fr.loc[common,"status"]=np.where(np.isfinite(fr.loc[common,"effect"]),"estimated","nonestimable")
    return fr.reset_index()


def crosswalk(ledger,block,selected,keep):
    out=ledger.copy()
    out["block"]=block
    out["selected_for_gene_result"]=out.feature_id.isin(selected)
    if keep in out:out["retained_in_original_filter"]=boolean(out[keep])
    return out.reindex(columns=CROSSWALK)


def training_block(block,n,bulk,nuclear,features,symbols):
    if block in INTERSTITIAL:
        all_tested=read(nuclear/"pathways"/block/"reused_gene_DE_and_mapping.tsv.gz").rename(columns={"gene_symbol":"symbol"})
        model=all_tested.loc[boolean(all_tested.selected_symbol)].rename(columns={"logFC":"log2FC","BH_within":"BH"})
        ledger=features.copy()
        ledger["existing_keep"]=ledger.feature_id.isin(all_tested.feature_id)
    else:
        base=(nuclear/"rna/training" if block in NUCLEAR else bulk)/block
        scenario=base/"existing_QC"
        all_tested=read(scenario/"all_features_DE.tsv.gz")
        model=read(scenario/"unique_symbol_DE.tsv.gz")
        # The microarray model exports an annotation ledger for every probe.
        # The RNA-seq models export an input-feature ledger covering filtered genes.
        ledger_path=scenario/"symbol_mapping_ledger.tsv" if block.startswith("GSE117525_") else base/"design_filter/feature_filter_ledger.tsv"
        ledger=read(ledger_path)
    keep="existing_keep"
    fr=initial(symbols,block,n,ledger,keep)
    fr["family_n"]=int(all_tested.PValue.notna().sum());fr["family"]=f"training:{block}:all tested features"
    fr["model"]="paired limma" if "117525" in block else "paired edgeR QL"
    fr["unit"]="log2 fold change"
    fr=assign(fr,model,{"effect":"log2FC","p":"PValue","q":"BH","feature_id":"feature_id","ci_low":"CI_low","ci_high":"CI_high"})
    fr["n"]=np.where(fr.status.eq("estimated"),n,np.nan)
    return fr,crosswalk(ledger,block,model.feature_id,keep)


def strength_block(block,root,symbols):
    study=block.split("_")[0]
    exp=root/"expression/existing_QC"/study
    if not (exp/"symbol_mapping.tsv").is_file():
        raise FileNotFoundError(f"Missing representative-feature ledger for {study}. Run analysis/rna_normalize.R with existing_QC crosswalk-only.")
    ledger=read(exp/"feature_filter_ledger.tsv")
    source_map=read(exp/"symbol_mapping.tsv")
    # Only the Ion AmpliSeq source originally defined a feature-level adjudication
    # and locus-count field. The all-TRUE compatibility flag in other public input
    # files is an implementation detail, and is absent in their archived metadata.
    if study!="GSE137832":
        ledger=ledger.drop(columns=["mapping_admissible","source_symbol_n","source_locus_n"],errors="ignore")
    frame=read(root/"results/rna/strength/existing_QC_reviewed"/block/"primary.tsv.gz")
    model=frame[frame.layer.eq("Gene") & frame.variant.eq("primary")].rename(columns={"name":"symbol"})
    if model.empty or model.effect_unit.dropna().nunique()!=1:raise ValueError(f"Invalid gene model: {block}")
    original_filter="existing_CPM_keep"
    fr=initial(symbols,block,int(model.n.max()),ledger,original_filter)
    fr["family_n"]=len(model);fr["family"]=f"{block}:Gene:original BH_endpoint_layer"
    fr["unit"]=model.effect_unit.dropna().iloc[0];fr["model"]="HC3+t / "+block
    fr=assign(fr,model,{"effect":"effect","p":"PValue","q":"BH_endpoint_layer","feature_id":"feature_id","n":"n",
                        "ci_low":"effect_CI_low","ci_high":"effect_CI_high","beta_model":"beta","t_HC3":"t_HC3",
                        "wild_q":"wild_BH_endpoint_layer","max_hat":"max_hat","max_cook":"max_cook"})
    ledger["linked_result_symbol"]=ledger.symbol.where(ledger.symbol.isin(model.symbol))
    raw=ledger[[c for c in ["feature_id","symbol","mapping_admissible","source_symbol_n","source_locus_n",
                            original_filter,"linked_result_symbol"] if c in ledger]]
    selected=source_map.loc[boolean(source_map.selected_symbol),"feature_id"]
    return fr,crosswalk(raw,study,selected,original_filter)


def display_tables(focus,out):
    summaries=[];signs=[];reviewed=[];both_denoms=[];pages=[]
    for (term,block),part in focus.groupby(["pathway","block"]):
        v=part[part.status.eq("estimated")]
        summaries.append(dict(pathway=term,block=block,defined=len(part),estimated=len(v),positive=int((v.effect>0).sum()),
            negative=int((v.effect<0).sum()),BH05=int((v.q<.05).sum()),median_effect=v.effect.median(),
            CI_spans_zero=int(((v.ci_low<=0)&(v.ci_high>=0)).sum()),available_CI=int(v.ci_low.notna().sum())))
    for section,term in enumerate(FOCAL,1):
        group=focus[focus.pathway.eq(term)]
        effects=group.pivot(index="symbol",columns="block",values="effect")
        bh=group.pivot(index="symbol",columns="block",values="q")
        joint=effects[list(FOCAL_BULK)].notna().all(axis=1)
        positive=(effects[list(FOCAL_BULK)]>0).all(axis=1)
        for i,symbol in enumerate(sorted(effects.index)):
            pages.append(dict(pathway=term,symbol=symbol,supplement_page=f"S3_{section}_{i//32+1:02d}"))
        for endpoint in STRENGTH:
            selected=effects[[*FOCAL_BULK,endpoint]]
            codes=selected.apply(lambda col:np.select([col.isna(),col.gt(0),col.lt(0)],["unavailable","positive","negative"],default="zero"))
            codes.columns=["MASTERS","GSE97084","strength"]
            tally=codes.groupby(list(codes.columns)).size().reset_index(name="n_genes")
            tally["pathway"]=term;tally["endpoint"]=endpoint;tally["n_defined"]=len(group.symbol.unique());tally["n_joint_estimable"]=len(selected.dropna())
            signs.append(tally)
            if endpoint not in STRENGTH[:3]:continue
            all_endpoint=group.loc[group.block.eq(endpoint)].set_index("symbol")
            end=all_endpoint.loc[positive[positive].index]
            estimates=end.effect.dropna()
            bounded=end.dropna(subset=["ci_low","ci_high"])
            reviewed.append(dict(pathway=term,defined=len(effects),training_measured_both=int(joint.sum()),
                positive_both=int(positive.sum()),positive_BH05_both=int((positive & (bh[list(FOCAL_BULK)]<.05).all(axis=1)).sum()),endpoint=endpoint,
                estimable=len(estimates),positive=int((estimates>0).sum()),negative=int((estimates<0).sum()),
                unavailable=int(end.effect.isna().sum()),CI_includes_zero=int(((bounded.ci_low<=0)&(bounded.ci_high>=0)).sum()),CI_available=len(bounded)))
            for label,scope in [("whole defined set",all_endpoint),("positive in both training studies",end)]:
                ci=scope.dropna(subset=["ci_low","ci_high"])
                both_denoms.append(dict(pathway=term,endpoint=endpoint,scope=label,defined=len(scope),estimated=int(scope.effect.notna().sum()),
                    CI_includes_zero=int(((ci.ci_low<=0)&(ci.ci_high>=0)).sum()),CI_available=len(ci)))
    write(pd.DataFrame(summaries),out/"Fig3_member_summary.tsv")
    write(pd.concat(signs,ignore_index=True),out/"Fig3_same_gene_signs.tsv")
    write(pd.DataFrame(reviewed),out/"Fig3_denominator_counts.tsv")
    write(pd.DataFrame(both_denoms),out/"Fig3_both_denominators.tsv")
    write(pd.DataFrame(pages),out/"Fig3_page_index.tsv")
    write(focus.loc[focus.symbol.isin(EXAMPLES)],out/"Fig3_named_members_original_models.tsv")


def build(args):
    out=args.output_dir.resolve()
    if out.exists() and any(out.iterdir()):raise FileExistsError(f"Choose an empty output directory: {out}")
    data=out/"source_data";data.mkdir(exist_ok=True,parents=True)
    results=out/"results";results.mkdir(exist_ok=True)
    sets=membership(args.gmt_dir)
    symbols=pd.Index(sorted(sets.symbol.unique()),name="symbol")
    features=read(args.pseudobulk_features).rename(columns={"gene_symbol":"symbol"})
    frames=[];cross=[]
    for block,n in TRAIN.items():
        fr,cw=training_block(block,n,args.training_dir,args.nuclear_results,features,symbols)
        frames.append(fr);cross.append(cw)
    seen=set()
    for block in STRENGTH:
        fr,cw=strength_block(block,args.rna_outputs,symbols)
        frames.append(fr)
        study=block.split("_")[0]
        if study not in seen:cross.append(cw);seen.add(study)
    evidence=pd.concat(frames,ignore_index=True).reindex(columns=EVIDENCE)
    feature_map=pd.concat(cross,ignore_index=True)
    # Preserve the published True/False/NA metadata representation when combining
    # platforms that expose mapping-admissibility flags with platforms that do not.
    feature_map["mapping_admissible"]=feature_map["mapping_admissible"].astype("boolean")
    assert len(evidence)==298352 and not evidence.duplicated(["symbol","block"]).any()
    focus=sets[sets.pathway.isin(FOCAL)].merge(evidence,on="symbol",validate="many_to_many").sort_values(["pathway","symbol","block"])
    assert len(focus)==6400 and len(feature_map)==612439
    write(sets,data/"member_definitions_all.tsv.gz");write(evidence,data/"member_gene_model_values_all.tsv.gz")
    write(feature_map,data/"member_source_feature_crosswalk.tsv.gz");write(focus,data/"Fig3_two_pathways_all_members.tsv.gz")
    display_tables(focus,data)
    with sqlite3.connect(results/"member_evidence.sqlite") as db:
        sets.to_sql("membership",db,index=False);evidence.to_sql("gene_model",db,index=False)
        db.executescript("""CREATE UNIQUE INDEX ix_members ON membership(library,pathway,symbol);
            CREATE UNIQUE INDEX ix_values ON gene_model(symbol,block);
            CREATE VIEW member_long AS SELECT m.library,m.pathway,g.* FROM membership m JOIN gene_model g USING(symbol);""")
        count=db.execute("SELECT count(*) FROM member_long").fetchone()[0]
        assert count==11537728
    info=dict(sets=sets.pathway.nunique(),defined_symbols=len(symbols),membership_rows=len(sets),blocks=len(TRAIN)+len(STRENGTH),
              gene_model_rows=len(evidence),crosswalk_rows=len(feature_map),long_view_rows=count,focal_rows=len(focus))
    (results/"build_summary.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--training-dir",type=Path,required=True,help="training/results/training with four whole-muscle contrasts")
    p.add_argument("--nuclear-results",type=Path,required=True,help="Nuclear-model results containing rna/training and pathways")
    p.add_argument("--pseudobulk-features",type=Path,required=True,help="Full unfiltered pseudobulk features.tsv (gzip magic accepted)")
    p.add_argument("--rna-outputs",type=Path,required=True,help="RNA workflow outputs holding expression and results/rna/strength")
    p.add_argument("--gmt-dir",type=Path,required=True,help="Licensed 2025.1.Hs GMT resources")
    p.add_argument("--output-dir",type=Path,required=True)
    build(p.parse_args())
