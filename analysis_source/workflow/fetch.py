"""Download public files, retain content hashes and verify offline caches."""

import argparse
import concurrent.futures
import json
import http.client
import os
import shutil
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from public_inputs import fingerprint, sha256


def download_ranges(url, output, size, timeout, attempts):
    """Check each HTTP reply before joining byte ranges of the versioned RefSeq archive."""
    chunk = 1 << 20
    ranges = [(start, min(start + chunk, size) - 1) for start in range(0, size, chunk)]

    def get(interval):
        start, end = interval
        request = urllib.request.Request(
            url,
            headers={
                "Range": f"bytes={start}-{end}",
                "Accept-Encoding": "identity",
                "User-Agent": "muscle-training-reproduction/1.0",
            },
        )
        for attempt in range(attempts):
            try:
                with urllib.request.urlopen(request, timeout=timeout) as response:
                    if (
                        response.status != 206
                        or response.headers.get("Content-Range") != f"bytes {start}-{end}/{size}"
                    ):
                        raise ValueError("Incorrect HTTP byte-range response")
                    data = response.read()
                if len(data) != end - start + 1:
                    raise ValueError("Incomplete HTTP byte range")
                return start, data
            except (OSError, ValueError, http.client.IncompleteRead):
                if attempt + 1 == attempts:
                    raise
                time.sleep(2**attempt)

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for start, data in pool.map(get, ranges):
            output.seek(start)
            output.write(data)


def fetch_one(source, data_dir, cache_dir, attempts, timeout):
    target = data_dir / source["file"]
    expected = source["digest"]
    if target.exists():
        if fingerprint(target, source["method"]) != expected:
            raise ValueError(f"Existing file fails verification: {target}")
        return dict(file=target.name, source="existing verified input", sha256=sha256(target))
    mirrors = list(source["urls"])
    if cache_dir and (cache_dir / target.name).is_file():
        mirrors.insert(0, (cache_dir / target.name).as_uri())
    errors = []
    for url in mirrors:
        for attempt in range(attempts):
            temp = None
            try:
                with tempfile.NamedTemporaryFile(
                    dir=target.parent, prefix=f".{target.name}.", delete=False
                ) as out:
                    temp = Path(out.name)
                    request = urllib.request.Request(
                        url, headers={"User-Agent": "muscle-training-reproduction/1.0"}
                    )
                    # A retry uses the ordinary stream if an HTTPS mirror cannot serve byte ranges.
                    if attempt == 0 and source.get("range_transfer_bytes") and url.startswith("https:"):
                        download_ranges(url, out, source["range_transfer_bytes"], timeout, attempts)
                    else:
                        with urllib.request.urlopen(request, timeout=timeout) as remote:
                            shutil.copyfileobj(remote, out, length=1 << 20)
                if fingerprint(temp, source["method"]) != expected:
                    raise ValueError("unexpected content fingerprint")
                os.replace(temp, target)
                return dict(
                    file=target.name,
                    source="verified local public-file cache" if url.startswith("file:") else url,
                    sha256=sha256(target),
                    bytes=target.stat().st_size,
                )
            except (OSError, ValueError, EOFError, http.client.IncompleteRead) as exc:
                errors.append(f"{type(exc).__name__}: {exc}")
                if attempt + 1 < attempts:
                    time.sleep(2**attempt)
            finally:
                if temp is not None:
                    temp.unlink(missing_ok=True)
    raise RuntimeError(f"{target.name} failed: {' | '.join(errors)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument(
        "--scope", action="append", help="May be repeated. Defaults to all registered inputs."
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        help="Optional directory holding originally downloaded public files by manifest filename",
    )
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--attempts", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=90, help="Maximum seconds per blocking network read")
    args = parser.parse_args()
    if args.jobs < 1 or args.attempts < 1 or args.timeout < 1:
        parser.error("jobs and attempts must be positive")
    records = json.loads((ROOT / "config/public_inputs.json").read_text())
    scopes = set(args.scope or ())
    known = {r["scope"] for r in records}
    if scopes - known:
        parser.error("Unknown scope(s): " + ", ".join(sorted(scopes - known)))
    selected = [r for r in records if not scopes or r["scope"] in scopes]
    data = args.data_dir.resolve()
    data.mkdir(parents=True, exist_ok=True)
    cache = args.cache_dir.resolve() if args.cache_dir else None
    records = []
    errors = []
    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = {
            pool.submit(fetch_one, item, data, cache, args.attempts, args.timeout): item for item in selected
        }
        for result in concurrent.futures.as_completed(tasks):
            try:
                record = result.result()
                records.append(record)
                print("verified", record["file"], flush=True)
            except Exception as exc:
                errors.append(str(exc))
                print(str(exc), file=sys.stderr, flush=True)
    label = "-".join(sorted(scopes)) or "all"
    receipt = dict(
        selected=len(selected),
        verified=sorted(records, key=lambda x: x["file"]),
        errors=errors,
        elapsed_seconds=round(time.monotonic() - start, 2),
    )
    (data / f"fetch-{label}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
