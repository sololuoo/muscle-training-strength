"""Reconstruct the public gel-well/sample/participant bridge and quantitative protein layers."""

import re
from pathlib import Path
import numpy as np
import pandas as pd


def build(data, root):
    output = root / "results/protein"
    output.mkdir(parents=True)
    for relative in ("resources/protein", "logs/protein", "reviews/protein"):
        (root / relative).mkdir(parents=True, exist_ok=True)
    normalized = pd.read_csv(data / "data_log2_normalized.csv", index_col=0)
    clinical = pd.read_csv(data / "leanmass_1rm_vo2max_data_v2.csv", sep=";")
    metadata = pd.read_csv(data / "Metadata_REX_pooled_fibers.csv", sep=";")
    metadata = metadata[metadata.sample_id.isin(normalized.columns)].copy()
    metadata["id"] = metadata.subject.str.extract(r"^rex(\d+)$", expand=False).astype(int)
    metadata["fiber"] = metadata.fibertype.map({"mhc1": "I", "mhc2": "II"})
    if (
        len(metadata) != 92
        or normalized.shape != (2883, 92)
        or metadata.sample_id.duplicated().any()
        or metadata.duplicated(["id", "trial", "fiber"]).any()
        or metadata.fiber.isna().any()
    ):
        raise ValueError("Invalid protein sample bridge")
    people = (
        clinical[clinical.id.isin(metadata.id)]
        .pivot(index="id", columns="trial", values="lp_1rm")
        .sort_index()
    )
    if people.shape != (23, 2) or (people <= 0).any().any() or people.isna().any().any():
        raise ValueError("Missing paired leg press or unexpected participant count")
    demographics = clinical.loc[clinical.trial.eq("pre")].set_index("id").loc[people.index]
    if not np.array_equal(metadata.sex, metadata.id.map(demographics.sex)):
        raise ValueError("Protein plate and clinical sex keys disagree")
    people = people.rename(columns={"pre": "F0", "post": "F1"})
    people["sex_male"] = demographics.sex.eq("male").astype(int)
    people["sex"] = demographics.sex
    people["ln_F0"], people["ln_F1"] = np.log(people.F0), np.log(people.F1)
    people.to_csv(output / "people_reused.tsv", sep="\t")
    raw = pd.read_csv(data / "pride_pg_matrix.tsv", sep="\t")
    raw_columns = {re.search(r"_S3-([A-H][0-9]+)_", col).group(1).lower(): col for col in raw.columns[5:]}
    metadata["raw_column"] = metadata.position.map(raw_columns)
    if len(raw_columns) != 96 or metadata.raw_column.isna().any() or raw["Protein.Group"].duplicated().any():
        raise ValueError("PRIDE wells cannot be matched uniquely")
    metadata[["id", "sample_id", "subject", "position", "fiber", "trial", "sex", "raw_column"]].to_csv(
        output / "sample_link_reused.tsv", sep="\t", index=False
    )
    for layer, frame in [
        ("expanded", raw),
        ("github", pd.read_csv(data / "library_based_data_raw.csv")),
        ("author", normalized),
    ]:
        if layer == "author":
            expr = frame.copy()
            annotation = pd.DataFrame(
                {"feature_id": expr.index, "gene_symbol": expr.index, "unique_gene_mapping": True}
            )
        else:
            if not np.array_equal(frame["Protein.Group"], raw["Protein.Group"]) or len(frame) != 3197:
                raise ValueError("Protein group IDs or order changed")
            values = frame[metadata.raw_column].to_numpy(dtype=float, copy=True)
            values[values <= 0] = np.nan
            x = np.log2(values)
            med = np.nanmedian(x, axis=0)
            expr = pd.DataFrame(
                x - med + np.median(med), columns=metadata.sample_id, index=frame["Protein.Group"]
            )
            genes = raw.Genes.fillna("")
            annotation = pd.DataFrame(
                {
                    "feature_id": raw["Protein.Group"],
                    "gene_symbol": genes,
                    "unique_gene_mapping": genes.str.match(r"^[A-Za-z0-9_.-]+$"),
                }
            )
        expr.index.name = "feature_id"
        expr.to_csv(output / f"{layer}_expression.tsv.gz", sep="\t")
        annotation.to_csv(output / f"{layer}_annotation.tsv", sep="\t", index=False)
        for fiber in ("I", "II"):
            subset = metadata[metadata.fiber.eq(fiber)]
            times = {}
            for time in ("pre", "post"):
                names = subset.loc[subset.trial.eq(time)].set_index("id").loc[people.index, "sample_id"]
                times[time] = expr.loc[:, names].set_axis(people.index, axis=1)
            times["delta"] = times["post"] - times["pre"]
            for name, matrix in times.items():
                matrix.to_csv(output / f"{layer}_{fiber}_{name}.tsv.gz", sep="\t")
    return output
