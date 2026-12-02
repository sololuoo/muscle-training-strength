"""Rebuild strength endpoints from public GEO records and original spreadsheet cells."""

import collections
import json
import re
from pathlib import Path
from public_inputs import geo_samples, read_workbook, write_tsv


def paired_samples(study, data_dir, pattern):
    result = {}
    for gsm, sample in geo_samples(data_dir / f"{study}.soft").items():
        match = pattern.fullmatch(sample["title"])
        if match is None:
            continue
        values = match.groupdict()
        key = (values["person"], values["time"].lower())
        if key in result:
            raise ValueError(f"Nonunique {study} subject/time key {key}")
        result[key] = (gsm, values.get("arm"))
    return result


def row(
    study, endpoint, person, unit, source, locator, outcome, pre="", baseline="", post="", age="", arm=""
):
    return dict(
        study=study,
        endpoint=endpoint,
        donor_id=person,
        unit=unit,
        source=source,
        locator=locator,
        outcome=outcome,
        baseline=pre,
        baseline_gsm=baseline,
        post_gsm=post,
        age=age,
        arm=arm,
    )


def build(data_dir, output):
    data_dir, output = Path(data_dir), Path(output)
    records, excluded = [], []
    samples = geo_samples(data_dir / "GSE167186.soft")
    for gsm, s in sorted(samples.items()):
        if s.get("group") not in {"Old Healthy", "Sarcopenia"} or not s["title"].startswith("X_"):
            continue
        for endpoint, field in [("leg_press", "leg press (kg)"), ("grip", "grip strength (kg)")]:
            value = s.get(field, "")
            if value.lower() in {"na", "", "n/a"}:
                excluded.append(
                    dict(
                        study="GSE167186",
                        endpoint=endpoint,
                        donor_id=s["title"],
                        reason="missing measurement in GEO",
                    )
                )
                continue
            if float(value) <= 0:
                raise ValueError(f"Invalid strength in {gsm}")
            records.append(
                row(
                    "GSE167186",
                    endpoint,
                    s["title"],
                    "kg",
                    "GSE167186.soft",
                    f"{gsm} !Sample_characteristics_ch1 {field}",
                    float(value),
                    baseline=gsm,
                    age=float(s["age"]),
                )
            )
    phenotype = "GSE184951_knee.xlsx"
    cells = read_workbook(data_dir / phenotype)["Sheet1"]
    sample_ids = paired_samples(
        "GSE184951", data_dir, re.compile(r"Sample (?P<person>\d+) (?P<time>pre|post) treatment", re.I)
    )
    for i in range(6, 17):
        person = str(cells[f"B{i}"])
        records.append(
            row(
                "GSE184951",
                "knee_extension",
                person,
                "Nm",
                phenotype,
                f"Sheet1!B{i},AG{i},AH{i}",
                float(cells[f"AH{i}"]),
                float(cells[f"AG{i}"]),
                sample_ids[person, "pre"][0],
                sample_ids[person, "post"][0],
            )
        )
    phenotype = "GSE208639_strength.xlsx"
    cells = read_workbook(data_dir / phenotype)["Figure 3E"]
    sample_ids = paired_samples(
        "GSE208639", data_dir, re.compile(r"(?:Muscle|Muslce), (?P<time>Pre|Post)-training, (?P<person>\d+)")
    )
    for i in range(2, 11):
        person = str(cells[f"A{i}"]).removeprefix("DM1-")
        if i == 5:  # The source supplement row excluded for pain at week 12.
            excluded.append(
                dict(
                    study="GSE208639",
                    endpoint="four_1RM_change",
                    donor_id=person,
                    reason="week-12 strength excluded for pain in source study",
                )
            )
            continue
        records.append(
            row(
                "GSE208639",
                "four_1RM_change",
                person,
                "percentage points",
                phenotype,
                f"Figure 3E!A{i}:B{i}",
                float(cells[f"B{i}"]),
                baseline=sample_ids[person, "pre"][0],
                post=sample_ids[person, "post"][0],
            )
        )
    phenotype = "GSE137832_physiology.xlsx"
    cells = read_workbook(data_dir / phenotype)["S2 Table"]
    if (cells["I1"], cells["J1"], cells["A20"].strip()) != (
        "leg press1",
        "leg press2",
        "note: 1=pre, 2=post;",
    ):
        raise ValueError("GSE137832 spreadsheet headers differ")
    sample_ids = paired_samples(
        "GSE137832",
        data_dir,
        re.compile(r"(?P<person>\d+)[AD]_(?P<arm>Concurrent|Endurance|Resistance)_(?P<time>Pre|Post)"),
    )
    arms = {"Concurrent": "CET", "Endurance": "END", "Resistance": "RES"}
    for i in range(2, 20):
        person = str(cells[f"A{i}"]).strip().removeprefix("CSCS ")
        arm = cells[f"B{i}"]
        pre, pre_arm = sample_ids[person, "pre"]
        post, post_arm = sample_ids[person, "post"]
        if arms[pre_arm] != arm or arms[post_arm] != arm:
            raise ValueError(f"Training-arm mismatch at S2 row {i}")
        records.append(
            row(
                "GSE137832",
                "leg_press_1RM",
                person,
                "source unit unspecified",
                phenotype,
                f"S2 Table!A{i},I{i},J{i}",
                float(cells[f"J{i}"]),
                float(cells[f"I{i}"]),
                pre,
                post,
                float(cells[f"C{i}"]),
                arm,
            )
        )
    expected = {
        "GSE137832/leg_press_1RM": 18,
        "GSE184951/knee_extension": 11,
        "GSE208639/four_1RM_change": 8,
        "GSE167186/leg_press": 51,
        "GSE167186/grip": 51,
    }
    counts = collections.Counter(f"{r['study']}/{r['endpoint']}" for r in records)
    ids = {(r["study"], r["endpoint"], r["donor_id"]) for r in records}
    if counts != expected or len(ids) != len(records):
        raise ValueError(f"Clinical cohort or unique patient counts differ: {counts}")
    groups = [
        {r["donor_id"] for r in records if r["study"] == "GSE167186" and r["endpoint"] == key}
        for key in ("leg_press", "grip")
    ]
    shared = len(set.intersection(*groups))
    if shared != 49:
        raise ValueError("Cross-sectional endpoint overlap differs")
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "clinical_endpoints.tsv", records)
    write_tsv(output / "clinical_exclusions.tsv", excluded)
    summary = dict(
        endpoint_records=len(records),
        counts=counts,
        shared_leg_press_and_grip=shared,
        QMT="withheld from all models",
        measurement_unit_GSE137832="unspecified in primary source",
    )
    (output / "clinical_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary
