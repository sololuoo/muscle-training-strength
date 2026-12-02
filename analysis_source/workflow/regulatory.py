"""Fit the seven cell-class, 49-direction regulatory families from donor/leg count aggregates."""

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from public_inputs import sha256, verify_inputs
from rna_input import prepare_resources
from nuclear_pairs import regulatory_table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        required=True,
        help="Verified public resources fetched with --scope resources",
    )
    parser.add_argument(
        "--pseudobulk-dir",
        type=Path,
        required=True,
        help="Donor-by-leg pseudobulk output of the nuclear workflow",
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument(
        "--mode",
        choices=["all", "union", "design_filter"],
        default="all",
        help="Union-filter primary family, design-only sensitivity, or both",
    )
    args = parser.parse_args()
    raw, pb, root = args.data_dir.resolve(), args.pseudobulk_dir.resolve(), args.output_dir.resolve()
    source = ROOT / "analysis/regulatory"
    modes = ["union", "design_filter"] if args.mode == "all" else [args.mode]
    for mode in modes:
        if (root / "results/regulatory" / mode).exists():
            raise FileExistsError("Choose an empty output directory for the requested regulatory analysis")
        for folder in ("logs/regulatory", "reviews/regulatory", "resources/regulatory"):
            (root / folder / mode).mkdir(parents=True, exist_ok=True)
    stamp = time.monotonic()
    inputs = {
        name: sha256(pb / name)
        for name in (
            "features.tsv",
            "metadata_primary_review_refined.tsv",
            "raw_counts_primary_review_refined.mtx",
        )
    }
    (root / "pseudobulk_input_sha256.json").write_text(json.dumps(inputs, indent=2) + "\n")
    verify_inputs(raw, "resources", ROOT / "config/public_inputs.json")
    prepare_resources(raw, root)
    donor_order = regulatory_table(pb, os.environ.get("ATLAS_EXCLUDED_DONOR"), root / "regulatory_sample_order.tsv")
    env = dict(
        os.environ,
        OMP_NUM_THREADS="4",
        OPENBLAS_NUM_THREADS="4",
        MKL_NUM_THREADS="4",
        NUMEXPR_NUM_THREADS="4",
    )
    reports = {}
    for mode in modes:
        commands = [
            [
                args.rscript,
                str(source / "prepare.R"),
                str(root),
                str(pb),
                str(donor_order),
                mode,
            ]
        ]
        for filename in [
            "open_regulatory_union.py",
            "self_input_sensitivity_union.py",
            "unified_shared_input_BH.py",
            "add_planned_BH_union.py",
        ]:
            commands.append([sys.executable, "-u", str(source / filename), str(root), mode])
        for command in commands:
            subprocess.run(command, env=env, check=True)
        results = root / "results/regulatory" / mode
        subprocess.run([sys.executable, str(source / "donor_coverage.py"), str(results)], env=env, check=True)
        metrics = json.loads((results / "unified_shared_input_summary.json").read_text())
        expected = (92477779, 24) if mode == "union" else (66563391, 123)
        if (metrics["planned"], metrics["estimable"], metrics["BH_planned05"]) != (271882380, *expected):
            raise ValueError("Unified declared family differs from the reviewed analysis: " + mode)
        hits = pd.read_csv(results / "unified_shared_input_BH_hits.tsv.gz", sep="\t")
        passing = hits[hits.BH_planned.lt(0.05)].copy()
        positive = int(passing.r.gt(0).sum())
        if len(passing) != expected[1] or (mode == "union" and positive != 17):
            raise ValueError("Discovery directions differ in " + mode)
        passing.to_csv(results / "published_resource_family_hits.tsv", sep="\t", index=False)
        reports[mode] = dict(regulatory=metrics, positive=positive, negative=len(passing) - positive)
    receipt = dict(elapsed_seconds=round(time.monotonic() - stamp, 2), input_sha256=inputs, scenarios=reports)
    if "union" in reports:
        receipt.update(reports["union"])
    (root / "analysis_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
