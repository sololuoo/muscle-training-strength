"""Recover the published donor pairs and regulatory sample order from the reviewed pseudobulk metadata."""
from collections import defaultdict
import csv
from pathlib import Path

REGULATORY_CLASSES = ("Endothelial", "FAP", "Immune", "Pericyte", "Satellite", "Type_I", "Type_IIA")


def collect_pairs(directory, excluded):
    if not excluded:
        raise ValueError("The study-specific excluded donor must be provided.")
    groups = defaultdict(lambda: defaultdict(dict))
    with (Path(directory) / "metadata_primary_review_refined.tsv").open(newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if row["donor_id"] == excluded or int(row["n_nuclei"]) < 30 or int(row["library_umi"]) < 10000:
                continue
            legs = groups[row["cell_type"]][row["donor_id"]]
            status = row["trained_status"]
            if status not in {"Trained", "Untrained"} or status in legs:
                raise ValueError("Expected unique trained status per donor and nuclear class.")
            legs[status] = row
    return {ct: {person: legs for person, legs in sorted(people.items()) if len(legs) == 2}
            for ct, people in groups.items()}


def write_table(path, columns, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def donor_table(directory, excluded, output):
    by_class = collect_pairs(directory, excluded)
    return write_table(output, ["cell_type", "donor_ids"],
                       [dict(cell_type=ct, donor_ids=";".join(by_class[ct])) for ct in ("Type_I", "Type_IIA", "Type_IIX")])


def regulatory_table(directory, excluded, output):
    by_class = collect_pairs(directory, excluded)
    rows = []
    for ct in REGULATORY_CLASSES:
        for legs in by_class[ct].values():
            for status in ("Trained", "Untrained"):
                row = legs[status]
                rows.append({k: row[k] for k in ("cell_type", "pseudobulk_id", "library_umi")})
    return write_table(output, ["cell_type", "pseudobulk_id", "library_umi"], rows)
