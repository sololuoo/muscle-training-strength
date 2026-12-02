"""Assemble published expression counts, annotations, network definitions and the clinical model design."""

from pathlib import Path
import json
import pandas as pd
import numpy as np
from public_inputs import geo_samples, sha256

CONFIG = Path(__file__).resolve().parents[1] / "config"
STUDIES = ["GSE137832", "GSE184951", "GSE208639", "GSE167186"]


def build_counts(raw, root):
    for st in STUDIES:
        dest = root / "inputs" / st
        dest.mkdir(parents=True, exist_ok=True)
        sample = pd.read_csv(CONFIG / f"{st}_sample_keys.tsv", sep="\t", dtype=str)
        geo = geo_samples(raw / f"{st}.soft")
        if not set(sample.sample_id) <= set(geo):
            raise ValueError(f"Unmatched GEO samples in {st}")
        if st == "GSE137832":
            expr = pd.read_csv(raw / "GSE137832_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
            expr.index = expr.index.astype(str)
            expr = expr[sample.sample_id]
        elif st == "GSE167186":
            expr = pd.read_csv(raw / "GSE167186_counts.csv.gz", index_col=0)
            if list(sample.matrix_column) != [geo[k]["title"] for k in sample.sample_id]:
                raise ValueError("GSE167186 matrix labels and GEO titles differ")
            expr = expr[sample.matrix_column].set_axis(sample.sample_id, axis=1)
        else:
            columns = []
            for gsm in sample.sample_id:
                paths = list(raw.glob(gsm + "_*gz"))
                if len(paths) != 1:
                    raise ValueError(f"Expected one count file for {gsm}")
                frame = pd.read_csv(paths[0], sep="\t", header=None, keep_default_na=False)
                if st == "GSE208639":
                    if list(frame.iloc[:4, 0]) != [
                        "N_unmapped",
                        "N_multimapping",
                        "N_noFeature",
                        "N_ambiguous",
                    ]:
                        raise ValueError("Unexpected STAR summary counters")
                    frame = frame.iloc[4:]
                    col = 3
                else:
                    frame = frame[frame.iloc[:, 0].astype(str).str.match(r"^ENSG\d+")]
                    col = 2
                values = frame.set_index(0)[col].rename(gsm)
                if columns and not values.index.equals(columns[0].index):
                    raise ValueError(f"Different gene rows across specimens in {st}")
                columns.append(values)
            expr = pd.concat(columns, axis=1)
        if st == "GSE167186":
            annotation = pd.DataFrame(
                dict(
                    feature_id=expr.index,
                    gene_id=pd.NA,
                    symbol=expr.index,
                    source_gene_id=expr.index,
                    mapping_admissible=True,
                )
            )
        else:
            annotation = pd.read_csv(CONFIG / f"{st}_annotation.tsv.gz", sep="\t", dtype={"feature_id": str})
            if not set(annotation.feature_id) == set(expr.index.astype(str)):
                raise ValueError(f"Public count identifiers differ from frozen annotation in {st}")
            expr = expr.loc[annotation.feature_id]
        if (
            expr.index.has_duplicates
            or not np.isfinite(expr.values).all()
            or (expr.values < 0).any()
            or (expr.values != np.floor(expr.values)).any()
        ):
            raise ValueError(f"Invalid count matrix for {st}")
        expr.rename_axis("feature_id").to_csv(dest / "counts.tsv.gz", sep="\t")
        annotation.to_csv(dest / "features.tsv", sep="\t", index=False, na_rep="NA")
        sample.to_csv(dest / "samples.tsv", sep="\t", index=False)


def prepare_resources(raw, root):
    dest = root / "resources"
    dest.mkdir(exist_ok=True, parents=True)
    frame = pd.read_csv(raw / "collectri.tsv", sep="\t")

    def logical(values):
        return values.astype(str).str.lower().isin(["true", "1", "yes"])

    stim = logical(frame.is_stimulation)
    inh = logical(frame.is_inhibition)
    frame["source"] = frame.source_genesymbol
    frame["target"] = frame.target_genesymbol
    frame["weight"] = stim.astype(int) - inh.astype(int)
    frame["signed_admissible"] = (stim ^ inh) & frame.source.notna() & frame.target.notna()
    frame.to_csv(dest / "collectri_edge_ledger.tsv", sep="\t", index=False)
    edges = frame.loc[frame.signed_admissible, ["source", "target", "weight"]].drop_duplicates()
    count = edges.groupby(["source", "target"]).weight.nunique()
    edges = (
        edges.set_index(["source", "target"])
        .drop(index=count[count > 1].index)
        .reset_index()
        .drop_duplicates(["source", "target"])
    )
    if (len(edges), edges.source.nunique()) != (57889, 1176):
        raise ValueError("CollecTRI signed resource count differs")
    edges.to_csv(dest / "collectri_signed.tsv", sep="\t", index=False)
    (dest / "collectri_manifest.json").write_text(
        json.dumps(dict(raw_sha256=sha256(raw / "collectri.tsv"), signed_edges=len(edges)))
    )
    import shutil

    for source in raw.glob("*.gmt"):
        shutil.copyfile(source, dest / source.name)
    if (raw / "liana.csv").exists():
        liana = pd.read_csv(raw / "liana.csv")
        lr = liana[liana.resource.str.lower().eq("consensus")][
            ["source_genesymbol", "target_genesymbol"]
        ].drop_duplicates()
        lr.columns = ["ligand", "receptor"]
        if len(lr) != 4620:
            raise ValueError("LIANA consensus entity count differs")
        lr.to_csv(dest / "liana_consensus.tsv", sep="\t", index=False)
        (dest / "liana_manifest.json").write_text(
            json.dumps(dict(raw_sha256=sha256(raw / "liana.csv"), entities=len(lr)))
        )


def clinical_model_inputs(root):
    source = pd.read_csv(root / "clinical/clinical_endpoints.tsv", sep="\t", dtype={"donor_id": str})
    lookup = {
        "GSE137832/leg_press_1RM": "GSE137832_1RM",
        "GSE184951/knee_extension": "GSE184951_knee",
        "GSE208639/four_1RM_change": "GSE208639_1RM",
        "GSE167186/leg_press": "GSE167186_legpress",
        "GSE167186/grip": "GSE167186_grip",
    }
    records = []
    for record in source.itertuples():
        ep = lookup[record.study + "/" + record.endpoint]
        person = record.donor_id if record.study == "GSE137832" else record.study + "::" + record.donor_id
        records.append(
            dict(
                study_id=record.study,
                endpoint_id=ep,
                donor_id=person,
                pre_sample_id=record.baseline_gsm,
                post_sample_id=record.post_gsm,
                force_outcome=record.outcome,
                force_baseline=record.baseline,
                age=record.age,
                arm=record.arm,
                longitudinal=record.study != "GSE167186",
            )
        )
    allrows = pd.DataFrame(records)
    order = {ep: sorted(frame.donor_id.astype(str), key=int if ep == "GSE137832_1RM" else str)
             for ep, frame in allrows.groupby("endpoint_id", sort=True)}
    tables = []
    for ep, ids in order.items():
        sub = allrows[allrows.endpoint_id.eq(ep)].set_index("donor_id")
        if set(sub.index) != set(ids):
            raise ValueError("Endpoint participant identity mismatch: " + ep)
        tables.append(sub.loc[ids].reset_index())
    pd.concat(tables).to_csv(root / "clinical/model_design.tsv", sep="\t", index=False, na_rep="NA")
