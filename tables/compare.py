"""Compare scientific contents, source links, layout rules and file structure with journal workbooks."""

import argparse
import csv
import math
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from openpyxl import load_workbook


NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
OFFICE_REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def header_footers(package, sheet_name, xf, borders):
    root = ET.fromstring(package.read(sheet_name))
    filtered = root.find(NS + "autoFilter").get("ref")
    last_row = int(re.search(r"\d+$", filtered).group())
    sample = {}
    for row in root.find(NS + "sheetData").findall(NS + "row"):
        index = int(row.get("r"))
        if index not in (5, last_row):
            continue
        for cell in row.findall(NS + "c"):
            border_id = int(xf[int(cell.get("s", 0))].get("borderId", 0))
            sides = {}
            for side in borders[border_id]:
                if side.get("style"):
                    color = side.find(NS + "color")
                    sides[side.tag.rsplit("}", 1)[-1]] = (side.get("style"), color.get("rgb") if color is not None else None)
            if sides:
                sample[cell.get("r")] = sides
    name = Path(sheet_name).name
    rels_path = "xl/worksheets/_rels/" + name + ".rels"
    rels = ({r.get("Id"): r.get("Target") for r in ET.fromstring(package.read(rels_path))}
            if rels_path in package.namelist() else {})
    links = {el.get("ref"): (el.get("location"), rels.get(el.get(OFFICE_REL + "id")))
             for el in root.iter(NS + "hyperlink")}
    heights = {row.get("r"): float(row.get("ht")) for row in root.iter(NS + "row") if row.get("ht")}
    widths = [(col.get("min"), col.get("max"), float(col.get("width"))) for col in root.iter(NS + "col")]
    return filtered, sample, links, heights, widths


def styles(package):
    root = ET.fromstring(package.read("xl/styles.xml"))
    return root.find(NS + "cellXfs"), root.find(NS + "borders")


def compare_file(reference, new):
    gold = load_workbook(reference, read_only=True, data_only=False)
    actual = load_workbook(new, read_only=True, data_only=False)
    if gold.sheetnames != actual.sheetnames:
        raise ValueError(f"{new.name}: worksheet names or order differ")
    checks = []
    with ZipFile(reference) as ref_package, ZipFile(new) as package:
        ref_styles, new_styles = styles(ref_package), styles(package)
        for index, name in enumerate(gold.sheetnames, 1):
            ref_sheet = gold[name]
            new_sheet = actual[name]
            if (ref_sheet.max_row, ref_sheet.max_column) != (new_sheet.max_row, new_sheet.max_column):
                raise ValueError(f"{new.name}/{name}: dimensions differ")
            counts = dict(blank=0, number=0, text=0, boolean=0, numeric_roundoff=0)
            for i, (a, b) in enumerate(zip(ref_sheet.values, new_sheet.values, strict=True), 1):
                for j, (x, y) in enumerate(zip(a, b, strict=True), 1):
                    if x is None:
                        same = y is None
                        counts["blank"] += 1
                    elif isinstance(x, bool):
                        same = type(y) is bool and x == y
                        counts["boolean"] += 1
                    elif isinstance(x, (int, float)):
                        same = (type(y) in (int, float) and math.isclose(x, y, rel_tol=2e-15, abs_tol=1e-300))
                        counts["number"] += 1
                        counts["numeric_roundoff"] += (x != y)
                    else:
                        same = type(x) is type(y) and x == y
                        counts["text"] += 1
                    if not same:
                        raise ValueError(f"{new.name}/{name}: cell ({i}, {j}) differs from the reference")
            sheet_path = f"xl/worksheets/sheet{index}.xml"
            before = header_footers(ref_package, sheet_path, *ref_styles)
            after = header_footers(package, sheet_path, *new_styles)
            for key, a, b in zip(("auto-filter", "three-line borders", "links", "heights", "widths"), before, after):
                if a != b:
                    raise ValueError(f"{new.name}/{name}: {key} differ from the reference")
            checks.append(dict(file=new.name, worksheet=name, data_rows=ref_sheet.max_row - 5,
                               columns=ref_sheet.max_column, links=len(before[2]), **counts,
                               identical_units_headers_and_missing_mask=True, matched_three_line_layout=True))
    gold.close()
    actual.close()
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--rebuilt", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()
    rows = []
    for file_index in range(2, 9):
        filename = f"Additional_file_{file_index}.xlsx"
        rows.extend(compare_file(args.reference / filename, args.rebuilt / filename))
    if len(rows) != 74:
        raise ValueError("Expected 74 final worksheets")
    args.report.parent.mkdir(parents=True, exist_ok=True)
    with args.report.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} worksheet comparisons passed.")


if __name__ == "__main__":
    main()
