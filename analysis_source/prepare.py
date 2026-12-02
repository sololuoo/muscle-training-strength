"""Prepare an isolated working copy with study-specific metadata obtained by the reader."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile
import urllib.request

from public_metadata import build_metadata

HERE = Path(__file__).resolve().parent
GEO_STUDIES = ("GSE137832", "GSE184951", "GSE208639", "GSE167186", "GSE157585", "GSE97084", "GSE117525", "GSE270703")
ATLAS_SDRF = "E-MTAB-15009.sdrf.txt"
REVIEW_FILES = ("nuclei/config/cluster_review.tsv", "nuclei/config/review_export_format.tsv",
                "nuclei/config/review_rules.json")


def materialize(raw, cache, filename, alternatives, url):
    target = raw / filename
    if cache:
        for name in (filename, *alternatives):
            candidate = cache / name
            if candidate.is_file():
                shutil.copyfile(candidate, target)
                return
    request = urllib.request.Request(url, headers={"User-Agent": "muscle-training-strength/1"})
    with urllib.request.urlopen(request, timeout=90) as response, target.open("wb") as handle:
        shutil.copyfileobj(response, handle)


def prepare(workdir, cache=None, reviews=None):
    if (HERE / "config/public_inputs.json").exists():
        raise ValueError("Start preparation from the original public repository.")
    repository = HERE.parent
    if workdir == repository or repository in workdir.parents or workdir in repository.parents:
        raise ValueError("Choose a working directory outside the source repository.")
    workdir.mkdir(parents=True, exist_ok=True)
    final = workdir / "analysis_source"
    if final.exists():
        raise FileExistsError(f"Prepared workflow already exists: {final}")
    with tempfile.TemporaryDirectory(prefix=".prepare-", dir=workdir) as temporary:
        staging = Path(temporary)
        engine = staging / "analysis_source"
        shutil.copytree(HERE, engine, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".git", ".envs", ".venv", ".pytest_cache"))
        records = staging / "metadata"
        records.mkdir()
        for study in GEO_STUDIES:
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{study[:-3]}nnn/{study}/soft/{study}_family.soft.gz"
            materialize(records, cache, study + ".soft", (study + ".soft.gz", study + "_family.soft",
                        study + "_family.soft.gz", study + "_samples_current.soft"), url)
        materialize(records, cache, ATLAS_SDRF, (),
                    "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/009/E-MTAB-15009/Files/" + ATLAS_SDRF)
        _, resolved = build_metadata(engine, records)
        manifest = json.loads((engine / "config/public_inputs.json").read_text())
        if resolved != 188 or len({row["file"] for row in manifest}) != 188:
            raise ValueError(f"Resolved {resolved} of 188 study inputs. Check the source metadata.")
        if reviews:
            for name in REVIEW_FILES:
                if (reviews / name).is_file():
                    shutil.copyfile(reviews / name, engine / name)
        engine.rename(final)
    return final


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--metadata-cache", type=Path, help="Optional directory of original study metadata files")
    parser.add_argument("--review-inputs", type=Path, help="Optional original cluster review files in the documented layout")
    args = parser.parse_args()
    print(prepare(args.work_dir.resolve(), args.metadata_cache, args.review_inputs))
