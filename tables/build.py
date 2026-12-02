"""Build the seven journal supplementary workbooks from result tables on disk."""

import argparse
import csv
import gzip
import hashlib
import json
import shutil
import tarfile
import tempfile
from pathlib import Path

from openpyxl import Workbook
from openpyxl.compat.strings import safe_string
from openpyxl.styles import Alignment, Border, Font, Side
from openpyxl.utils import get_column_letter

import sources
import summaries
from content import SHEETS, TITLES


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load_source_files(inputs, tmp, required):
    if not required:
        return
    expected = {row["archive_member"]: row["sha256"] for row in records(inputs / "Figure_source_tables.tsv")}
    archive = inputs / "Workbook_source_tables.tar.gz"
    if archive.exists():
        for row in records(inputs / "Workbook_cache_checksums.tsv"):
            name = row["file"]
            if Path(name).name != name or file_hash(inputs / name) != row["sha256"]:
                raise ValueError(f"Compact input checksum mismatch: {name}")
        cache = records(inputs / "Workbook_source_manifest.tsv")
        if not required.issubset({row["original_member"] for row in cache}):
            raise ValueError("The compact input manifest lacks required source tables")
        selected = {}
        for row in cache:
            original = row["original_member"]
            if original in required:
                if expected[original] != row["original_sha256"]:
                    raise ValueError(f"Original input checksum mismatch: {original}")
                selected[row["cache_member"]] = row["cached_sha256"]
    else:
        archive = inputs / "Figure_source_tables.tar.gz"
        selected = {name: expected[name] for name in required}
    pending = set(selected)
    with tarfile.open(archive, mode="r|*") as stream:
        for member in stream:
            if member.name not in pending:
                continue
            output = tmp / member.name
            if not member.isfile() or tmp.resolve() not in output.resolve().parents:
                raise ValueError(f"Invalid table archive entry: {member.name}")
            output.parent.mkdir(parents=True, exist_ok=True)
            with output.open("wb") as target:
                shutil.copyfileobj(stream.extractfile(member), target)
            if file_hash(output) != selected[member.name]:
                raise ValueError(f"Source table checksum mismatch: {member.name}")
            pending.remove(member.name)
    if pending:
        raise ValueError(f"Source table archive is incomplete: {sorted(pending)}")


def spreadsheet_value(key, value):
    value = sources.clean(key, value)
    # Preserve the numeric precision of the original Excel interchange before aggregation.
    return float(safe_string(value)) if isinstance(value, float) else value


def final_records(number, source, selected_path, catalogues):
    result = []
    for name, title, headers, raw_rows, origin in sources.collect(number, source, *catalogues):
        rows = [[spreadsheet_value(k, x) for k, x in zip(headers, row, strict=True)] for row in raw_rows]
        sheet_name, title, columns, values = summaries.update(name, headers, rows, title, origin, number)
        result.append((sheet_name, title, "Source   " + origin, columns, values))
    if number == 3:
        if not selected_path.is_file():
            raise FileNotFoundError(f"Supply the output of the Figure 3 member selection: {selected_path}")
        headers, rows = summaries.load_rows(selected_path)
        if len(rows) != 60 or len({row[headers.index("symbol")] for row in rows}) != 12:
            raise ValueError("The final Figure 3c selection must contain 12 genes across five endpoints")
        result.append(("Figure 3c genes", "All 12 genes selected by their nominal longitudinal interval, including all five endpoints and original multiplicity estimates.", "Source: Fig3_selected_members_all_endpoints.tsv", headers, rows))
    return result


THICK = Side(style="medium", color="FF000000")
THIN = Side(style="thin", color="FF000000")
HEADER = Border(top=THICK, bottom=THIN)
FOOTER = Border(bottom=THICK)
WRAP = Alignment(wrap_text=True, vertical="center")
NORMAL = Alignment(vertical="center")
META_FONT = Font(name="Arial", size=10, color="FF000000")
TITLE_FONT = Font(name="Arial", size=13, bold=True, color="FF000000")
HEADER_FONT = Font(name="Arial", size=10, bold=True, color="FF000000")


def write_sheet(sheet, heading, title, origin, columns, rows, measured):
    fields = [summaries.clean(x) for x in columns]
    rows = [[summaries.clean(x) for x in row] for row in rows]
    width = len(fields)
    for index, value in enumerate((heading, title, origin), 1):
        sheet.merge_cells(start_row=index, start_column=1, end_row=index, end_column=max(2, width))
        cell = sheet.cell(index, 1, value)
        cell.font = TITLE_FONT if index == 1 else META_FONT
        cell.alignment = WRAP
    for col, field in enumerate(fields, 1):
        cell = sheet.cell(5, col, field)
        cell.font, cell.border, cell.alignment = HEADER_FONT, HEADER, WRAP
        lengths = [len(str(row[col - 1])) for row in rows[:80] if row[col - 1] is not None]
        sheet.column_dimensions[get_column_letter(col)].width = min(61, max(13, len(str(field)) + 3, max(lengths, default=0) + 2))
    for row_no, values in enumerate(rows, 6):
        for col, value in enumerate(values, 1):
            cell = sheet.cell(row_no, col, value)
            cell.alignment = WRAP if isinstance(value, str) else NORMAL
            if row_no == 5 + len(rows):
                cell.border = FOOTER
            if isinstance(value, str) and value.startswith("https://") and ("URL" in fields[col-1] or fields[col-1] == "Public study record"):
                cell.hyperlink = value
    sheet.freeze_panes = "C6" if width > 3 else "A6"
    sheet.sheet_view.showGridLines = False
    sheet.auto_filter.ref = f"A5:{get_column_letter(width)}{5 + len(rows)}"
    sheet.sheet_format.defaultRowHeight = 16
    sheet.row_dimensions[1].height = 24
    sheet.row_dimensions[2].height = 30
    sheet.row_dimensions[3].height = 26
    for row, height in measured.items():
        sheet.row_dimensions[int(row)].height = float(height)


def build(number, result, output, heights):
    workbook = Workbook()
    workbook.remove(workbook.active)
    workbook.properties.creator = "Study authors"
    contents = workbook.create_sheet("Contents")
    descriptors = [(name, title, len(rows)) for name, title, origin, fields, rows in result]
    write_sheet(contents, f"Supplementary Table {number}    /    Contents", TITLES[number][0],
                f"File index | Additional file {number + 1}", ["Worksheet", "Contents", "Data rows"],
                descriptors, heights["xl/worksheets/sheet1.xml"])
    for i, (name, title, origin, fields, rows) in enumerate(result, 2):
        sheet = workbook.create_sheet(name)
        write_sheet(sheet, f"Supplementary Table {number}    /    {name}", title, origin, fields, rows,
                    heights[f"xl/worksheets/sheet{i}.xml"])
        contents.cell(i + 4, 1).hyperlink = "#'" + name.replace("'", "''") + "'!A1"
    output.mkdir(exist_ok=True, parents=True)
    target = output / f"Additional_file_{number + 1}.xlsx"
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        staged = Path(tmp) / target.name
        workbook.save(staged)
        staged.replace(target)
    workbook.close()
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, help="Directory containing the source archive and its four TSV inventories.")
    parser.add_argument("--source-dir", type=Path, help="Use a directory of calculated source tables with the member paths defined in content.py in place of the archived table inputs.")
    parser.add_argument("--selected-members", type=Path, help="Figure 3 analysis output. Defaults to Fig3_selected_members_all_endpoints.tsv under --inputs.")
    parser.add_argument("--only", type=int, choices=range(1, 8), help="Build just one numbered Supplemental Table (1–7).")
    args = parser.parse_args()
    numbers = [args.only] if args.only else list(range(1, 8))
    if numbers != [1] and not args.inputs:
        parser.error("--inputs is required for Supplementary Tables 2–7")
    inputs = args.inputs or Path(".")
    catalogues = [[], [], [], []]
    if numbers != [1]:
        catalogues = [records(inputs / filename) for filename in
                      ("Historical_tables.tsv", "Figure_source_tables.tsv", "Regulatory_matrix_files.tsv", "Archive_volumes.tsv")]
    required = {path for number in numbers for _, path, _ in SHEETS.get(number, [])}
    if 5 in numbers:
        required.add(sources.SCREEN)
    selected = args.selected_members or inputs / "Fig3_selected_members_all_endpoints.tsv"
    heights = json.loads(gzip.decompress(Path(__file__).with_name("row_heights.json.gz").read_bytes()))
    with tempfile.TemporaryDirectory() as temp:
        source = args.source_dir or Path(temp)
        if args.source_dir:
            missing = [name for name in sorted(required) if not (source / name).is_file()]
            if missing:
                raise FileNotFoundError(f"Source table directory lacks {len(missing)} file(s): " + ", ".join(missing))
        else:
            load_source_files(inputs, source, required)
        for number in numbers:
            result = final_records(number, source, selected, catalogues)
            path = build(number, result, args.output_dir, heights[f"Additional_file_{number + 1}.xlsx"])
            print(f"{path.name}: {len(result) + 1} worksheets", flush=True)


if __name__ == "__main__":
    main()
