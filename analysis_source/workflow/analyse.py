"""Fit published models from independently verified public inputs."""

import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from public_inputs import verify_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--scope", choices=["clinical", "protein", "clinical-protein", "rna"], default="clinical-protein"
    )
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument(
        "--with-proda",
        action="store_true",
        help="Also fit published missingness-aware protein sensitivity (requires proDA)",
    )
    parser.add_argument(
        "--rna-scenario", choices=["existing_QC", "design_filter", "feature_union", "all"], default="all"
    )
    args = parser.parse_args()
    data, output = args.data_dir.resolve(), args.output_dir.resolve()
    output.mkdir(exist_ok=True, parents=True)
    start = time.monotonic()
    receipt = dict(scope=args.scope, python=sys.version, platform=platform.platform())
    manifest = ROOT / "config/public_inputs.json"
    if args.scope in {"clinical", "clinical-protein", "rna"}:
        verify_inputs(data, "clinical", manifest)
        from clinical import build

        receipt["clinical"] = build(data, output / "clinical")
    if args.scope in {"protein", "clinical-protein"}:
        verify_inputs(data, "protein", manifest)
        from protein_prepare import build
        from protein_verify import check

        if (output / "results/protein").exists():
            raise FileExistsError("Use a new output directory for a new protein analysis.")
        products = build(data, output)
        env = dict(
            os.environ,
            PROTEIN_LAYERS="expanded,author,github",
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
        env.pop("PROTEIN_OUTPUT_SUBDIR", None)
        for cmd in (
            [args.rscript, str(ROOT / "analysis/protein_training.R"), str(output)],
            [sys.executable, str(ROOT / "analysis/protein_strength.py"), str(output)],
        ):
            subprocess.run(cmd, env=env, check=True)
        if args.with_proda:
            subprocess.run(
                [args.rscript, str(ROOT / "analysis/protein_proda_sensitivity.R"), str(output)],
                env=env,
                check=True,
            )
        receipt["protein"] = check(products)
    if args.scope == "rna":
        from rna_input import build_counts, clinical_model_inputs, prepare_resources

        verify_inputs(data, "rna", manifest)
        verify_inputs(data, "resources", manifest)
        clinical_model_inputs(output)
        build_counts(data, output)
        prepare_resources(data, output)
        selected = (
            ["existing_QC", "design_filter", "feature_union"]
            if args.rna_scenario == "all"
            else [args.rna_scenario]
        )
        env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
        for scenario in selected:
            subprocess.run(
                [args.rscript, str(ROOT / "analysis/rna_normalize.R"), str(output), scenario],
                env=env,
                check=True,
            )
            commands = [ROOT / "analysis/rna_strength.py"]
            if scenario != "feature_union":
                commands.append(ROOT / "analysis/rna_unsigned.py")
            for command in commands:
                subprocess.run(
                    [sys.executable, "-u", str(command), str(output), "--expression-scenario", scenario],
                    env=env,
                    check=True,
                )
        receipt["rna_expression_scenarios"] = selected
    receipt["elapsed_seconds"] = round(time.monotonic() - start, 2)
    (output / "analysis_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
