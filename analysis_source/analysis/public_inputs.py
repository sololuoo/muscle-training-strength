"""Read and verify the public records used in the muscle-training analyses."""

import csv
import gzip
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree


def sha256(path):
    with Path(path).open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
        return digest.hexdigest()


def geo_samples(path):
    with Path(path).open("rb") as binary:
        compressed = binary.read(2) == b"\x1f\x8b"
        binary.seek(0)
        stream = gzip.GzipFile(fileobj=binary) if compressed else binary
        samples = {}
        current = None
        for line in io.TextIOWrapper(stream, encoding="utf-8-sig"):
            line = line.strip()
            if line.startswith("^"):
                current = None
                if line.startswith("^SAMPLE = "):
                    gsm = line.split(" = ", 1)[1]
                    if gsm in samples:
                        raise ValueError(f"Duplicate sample record {gsm}")
                    current = samples[gsm] = {}
            elif current is not None:
                if line.startswith("!Sample_title = "):
                    current["title"] = line.split(" = ", 1)[1]
                elif line.startswith("!Sample_characteristics_ch1 = "):
                    field, sep, value = line.split(" = ", 1)[1].partition(": ")
                    if sep and field.lower() in {"age", "group", "leg press (kg)", "grip strength (kg)"}:
                        current[field.lower()] = value
    if not samples or any("title" not in x for x in samples.values()):
        raise ValueError(f"No complete sample records in {path}")
    return samples


def fingerprint(path, method):
    if method == "sha256":
        return sha256(path)
    if method == "geo-samples-v1":
        body = json.dumps(geo_samples(path), separators=(",", ":"), sort_keys=True).encode()
        return hashlib.sha256(body).hexdigest()
    if method == "collectri-complete-table-v1":
        # OmniPath can reorder rows or the references/sources inside a cell across requests.
        columns = [
            "source",
            "target",
            "source_genesymbol",
            "target_genesymbol",
            "is_directed",
            "is_stimulation",
            "is_inhibition",
            "consensus_direction",
            "consensus_stimulation",
            "consensus_inhibition",
            "sources",
            "references",
        ]
        with Path(path).open(encoding="utf-8-sig", newline="") as stream:
            source = csv.DictReader(stream, delimiter="\t")
            if source.fieldnames != columns:
                raise ValueError("Unexpected OmniPath interaction columns")
            rows = []
            for row in source:
                for field in ("sources", "references"):
                    row[field] = ";".join(sorted(row[field].split(";")))
                rows.append(tuple(row[field] for field in columns))
        digest = hashlib.sha256()
        for row in sorted(rows):
            digest.update((json.dumps(row, separators=(",", ":"), ensure_ascii=False) + "\n").encode())
        return digest.hexdigest()
    raise ValueError(f"Unknown fingerprint {method}")


def read_workbook(path):
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    relid = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    with zipfile.ZipFile(path) as archive:
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = [
                "".join(v.itertext()) for v in ElementTree.fromstring(archive.read("xl/sharedStrings.xml"))
            ]
        targets = {
            r.attrib["Id"]: r.attrib["Target"]
            for r in ElementTree.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        }
        sheets = {}
        for sheet in ElementTree.fromstring(archive.read("xl/workbook.xml")).findall("s:sheets/s:sheet", ns):
            name = targets[sheet.attrib[relid]]
            name = name.lstrip("/") if name.startswith("/") else "xl/" + name
            cells = {}
            for cell in ElementTree.fromstring(archive.read(name)).findall(".//s:c", ns):
                val = cell.findtext("s:v", namespaces=ns)
                if cell.attrib.get("t") == "inlineStr":
                    val = "".join(cell.find("s:is", ns).itertext())
                if val is not None:
                    cells[cell.attrib["r"]] = strings[int(val)] if cell.attrib.get("t") == "s" else val
            sheets[sheet.attrib["name"]] = cells
    return sheets


def write_tsv(path, records):
    if not records:
        raise ValueError(f"Empty table: {path}")
    with Path(path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def verify_inputs(data_dir, scope, manifest):
    sources = [s for s in json.loads(Path(manifest).read_text()) if s["scope"] == scope]
    if not sources:
        raise ValueError(f"No inputs registered for {scope}")
    for s in sources:
        path = Path(data_dir) / s["file"]
        if fingerprint(path, s["method"]) != s["digest"]:
            raise ValueError(f"Input mismatch: {path}")
    return sources
