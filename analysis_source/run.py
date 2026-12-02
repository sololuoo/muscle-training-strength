"""Run the muscle-training release from public molecular and physiological data."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
STAGES = ("nuclei", "nuclear-models", "training", "protein", "rna", "spatial", "regulatory", "figure-sources")

def analyse(argv):
    parser = argparse.ArgumentParser(description="Fit all published study modules and construct drawing inputs.")
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--env-dir", required=True, type=Path, help="Directory containing scrna, bulk2, ST_rna and protein environments")
    parser.add_argument("--stage", choices=("all", *STAGES), default="all")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--nuclear-r-library", type=Path, help="Installed and verified nuclear R overlay")
    parser.add_argument("--protein-r-library", type=Path, help="Additional R library containing proDA 1.20.0")
    args = parser.parse_args(argv)
    data, out, envs = (v.resolve() for v in (args.data_dir, args.output_dir, args.env_dir))
    if args.workers < 1 or data == out or data in out.parents:
        parser.error("Use a separate working directory and at least one worker")
    out.mkdir(parents=True, exist_ok=True)
    logs = out / "logs"
    logs.mkdir(exist_ok=True)
    images = out / "release" / "render_inputs"
    pb = out / "nuclei" / "pseudobulk"
    selected = STAGES if args.stage == "all" else (args.stage,)
    needed = {
        "nuclei": ("nuclei/config/cluster_review.tsv", "nuclei/config/review_export_format.tsv"),
    }
    missing = [name for stage in selected for name in needed.get(stage, ()) if not (ROOT/name).is_file()]
    if missing:
        parser.error("The requested nuclear stages need the reviewed input files listed in README.md: " + ", ".join(missing))
    for stage, variable in (("nuclei", "ATLAS_EXCLUDED_DONOR"), ("nuclear-models", "ATLAS_EXCLUDED_DONOR"),
                            ("regulatory", "ATLAS_EXCLUDED_DONOR"), ("spatial", "SPATIAL_OMITTED_DONOR")):
        if stage in selected and not os.environ.get(variable):
            parser.error(f"Set {variable} to the source-defined donor key for the {stage} stage (see README.md).")
    for stage in selected:
        start = time.monotonic()
        log = logs / (stage + ".log")
        if log.exists():
            parser.error(f"{log} exists. Preserve it and use a clean directory for the stage you want to repeat.")
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        if stage=="protein":
            # edgeR and limma are supplied by bulk2. An overlay can add the fixed proDA build.
            env["R_LIBS_USER"]=str(envs/"bulk2/lib/R/library")
        overlay = args.nuclear_r_library if stage == "nuclei" else args.protein_r_library if stage == "protein" else None
        if overlay:
            env["R_LIBS_USER"] = os.pathsep.join([str(overlay.resolve()),env["R_LIBS_USER"]]) if stage=="protein" else str(overlay.resolve())
        def call(interpreter, script, *values):
            command = [str(envs/interpreter/"bin/python"), str(ROOT/script), *map(str, values)]
            print("Running", stage, Path(script).name, flush=True)
            with log.open("a") as handle:
                subprocess.run(command, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True)
        output = out / stage
        dirs = ("--data-dir", data, "--output-dir", output)
        bulk_r = envs / "bulk2/bin/Rscript"
        if stage == "nuclei":
            call("scrna", "nuclei/run.py", *dirs, "--workers", args.workers, "--rscript", envs/"scrna/bin/Rscript")
        elif stage == "nuclear-models":
            call("scrna", "nuclear_models/run.py", *dirs, "--pseudobulk-dir", pb, "--rscript", bulk_r)
        elif stage == "training":
            call("scrna", "training/run.py", *dirs, "--rscript", bulk_r)
        elif stage == "protein":
            call("protein", "workflow/analyse.py", *dirs, "--scope", "clinical-protein", "--rscript", envs/"protein/bin/Rscript",
                 "--with-proda")
        elif stage == "rna":
            call("protein", "workflow/analyse.py", *dirs, "--scope", "rna", "--rscript", bulk_r)
        elif stage == "spatial":
            call("ST_rna", "spatial/run.py", *dirs, "--rscript", envs/"ST_rna/bin/Rscript")
        elif stage == "regulatory":
            call("protein", "workflow/regulatory.py", *dirs, "--pseudobulk-dir", pb, "--rscript", bulk_r)
        else:
            dest = ("--render-inputs", images)
            call("scrna", "figure_sources/training.py", "--nuclear-models", out/"nuclear-models", "--training", out/"training",
                 "--data-dir", data, "--atlas", out/"nuclei/atlas", *dest)
            call("scrna", "figure_sources/strength.py", "--protein", out/"protein", "--rna", out/"rna", *dest)
            call("ST_rna", "figure_sources/spatial.py", "--spatial", out/"spatial", *dest)
            call("scrna", "figure_sources/regulatory.py", "--regulatory", out/"regulatory", *dest)
            members = out / "figure-sources" / "members"
            call("scrna", "figure_sources/member_evidence.py", "--training-dir", out/"training/results/training",
                 "--nuclear-results", out/"nuclear-models/results", "--pseudobulk-features", pb/"features.tsv",
                 "--rna-outputs", out/"rna", "--gmt-dir", data, "--output-dir", members)
            for src in (members/"source_data").glob("Fig3_*"):
                shutil.copy2(src, images/"source_data"/src.name)
        with log.open("a") as handle:
            handle.write(f"Elapsed seconds {time.monotonic()-start:.2f}\n")

def main():
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
        print("Usage: python run.py {fetch,analyse} [options]\nUse the command with --help to see its arguments.")
        return
    command, *flags = sys.argv[1:]
    if not any(v in flags for v in ("-h", "--help")) and not (ROOT / "config/public_inputs.json").is_file():
        raise SystemExit("Prepare the public metadata with prepare.py and use run.py from the resulting working directory.")
    if command == "analyse":
        analyse(flags)
    elif command == "fetch":
        subprocess.run([sys.executable, str(ROOT/"workflow"/(command+".py")), *flags], check=True)
    else:
        raise SystemExit("Unknown command " + command)

if __name__ == "__main__":
    main()

