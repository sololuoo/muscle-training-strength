"""Install the verified Bioconductor and CRAN source builds used by the historical dropout model."""

import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

PACKAGES = [
    (
        "extraDistr",
        "1.10.0.5",
        "84014c85bd23cea3a9e19d87c061da3531a8e81c6c137b2b8e0db3d8c7f8636c",
        [
            "https://cloud.r-project.org/src/contrib/Archive/extraDistr/",
            "https://cloud.r-project.org/src/contrib/",
        ],
    ),
    (
        "proDA",
        "1.20.0",
        "6add0b0a820c313b105a4562ebc71212fd1e033149143edd9d697bdb8cf93cd0",
        [
            "https://bioconductor.org/packages/3.20/bioc/src/contrib/",
            "https://bioconductor.statistik.tu-dortmund.de/packages/3.20/bioc/src/contrib/",
        ],
    ),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--library", type=Path, required=True, help="Private writable R library for these source packages"
    )
    parser.add_argument("--r", default="R")
    parser.add_argument(
        "--source-cache", type=Path, help="Optional cache of the two original byte-identical source tarballs"
    )
    args = parser.parse_args()
    lib = args.library.resolve()
    lib.mkdir(exist_ok=True, parents=True)
    env = dict(
        os.environ,
        R_LIBS_USER=str(lib)
        + (os.pathsep + os.environ["R_LIBS_USER"] if os.environ.get("R_LIBS_USER") else ""),
    )
    with tempfile.TemporaryDirectory() as work:
        for name, version, digest, mirrors in PACKAGES:
            filename = f"{name}_{version}.tar.gz"
            urls = [u + filename for u in mirrors]
            if args.source_cache and (args.source_cache / filename).is_file():
                urls.insert(0, (args.source_cache / filename).resolve().as_uri())
            for url in urls:
                try:
                    with urllib.request.urlopen(url, timeout=45) as response:
                        data = response.read()
                    if hashlib.sha256(data).hexdigest() != digest:
                        raise ValueError("Source digest differs")
                    break
                except (OSError, ValueError) as exc:
                    print(f"{filename}: {exc}", flush=True)
            else:
                raise RuntimeError("Could not obtain verified " + filename)
            path = Path(work) / filename
            path.write_bytes(data)
            subprocess.run(
                [args.r, "CMD", "INSTALL", "--library=" + str(lib), str(path)], env=env, check=True
            )
            subprocess.run(
                [
                    args.r,
                    "--quiet",
                    "--vanilla",
                    "-e",
                    f'stopifnot(as.character(packageVersion("{name}", lib.loc=Sys.getenv("PRODA_PRIVATE_LIB")))=="{version}")',
                ],
                env=dict(env, PRODA_PRIVATE_LIB=str(lib)),
                check=True,
            )
            print(filename, digest, flush=True)


if __name__ == "__main__":
    main()
