"""Summarize donors and disease strata directly from the 49 fitted direction matrices."""

import csv
import json
from pathlib import Path
import sys


def write_coverage(results):
    rows = []
    for evidence in sorted((results / "correlations").glob("*/donors.json")):
        info = json.loads(evidence.read_text())
        donors = info["donors"]
        if len(donors) != len(set(donors)) or len(donors) != info["n"]:
            raise ValueError("Donor count differs from the fitted matrix: " + evidence.parent.name)
        rows.append(
            dict(
                pair=evidence.parent.name,
                n_common_donors=info["n"],
                disease_design_rank=info["disease_design_rank"],
            )
        )
    if len(rows) != 49:
        raise ValueError("Expected 49 fitted cell-type directions")
    with (results / "all_direction_donor_coverage.tsv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    write_coverage(Path(sys.argv[1]))
