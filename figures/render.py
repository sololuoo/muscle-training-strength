"""Render the manuscript illustrations from gene-level estimates and display coordinates."""
import argparse
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
STEMS = ("Fig1_Atlas", "Fig2_Enrichment", "Fig3_Members", "Fig4_FUS", "Fig5_RNA",
         "Fig6_SpatialNetwork")


def run(script, inputs, out, interpreter):
    cmd = [os.environ.get(interpreter, sys.executable), str(HERE / script),
           "--inputs", str(inputs), "--out", str(out)]
    subprocess.run(cmd, check=True)


def publish_main(out, numbers):
    for num in numbers:
        for ext in ("pdf", "png", "svg"):
            rendered = out / "figures" / f"{STEMS[num - 1]}.{ext}"
            rendered.replace(rendered.with_name(f"Figure_{num}.{ext}"))


def assemble_supplement(folder):
    from pypdf import PdfReader, PdfWriter
    writer = PdfWriter()
    titles = ["Nuclear identity markers", "Full Hallmark results", "Member-by-member atlas",
              "Nuclear training responses", "RNA and muscle strength", "Paired spatial expression",
              "Capture spots and optical-mask coverage", "Extracellular matrix spatial expression",
              "NDUFS2 spatial expression", "PDLIM3 spatial expression", "Donor covariance estimates",
              "Member-level intervals and full scales"]
    panels = folder / "panels"
    for number, title in enumerate(titles, 1):
        start = len(writer.pages)
        if number == 3:
            pages = sorted(panels.glob("S03_*.pdf"))
            if len(pages) != 14:
                raise ValueError(f"Expected 14 member-atlas pages, found {len(pages)}")
            for path in pages:
                writer.add_page(PdfReader(path).pages[0])
        elif 6 <= number <= 10:
            spatial = PdfReader(folder / "Spatial_pages.pdf")
            if len(spatial.pages) != 5:
                raise ValueError("Expected five spatial pages")
            writer.add_page(spatial.pages[number - 6])
        elif number == 12:
            reader = PdfReader(folder / "Figure_S12.pdf")
            for page in reader.pages:
                writer.add_page(page)
        else:
            writer.add_page(PdfReader(panels / f"S{number:02d}.pdf").pages[0])
        parent = writer.add_outline_item(f"S{number}. {title}",start)
        if number == 3:
            for index in range(14):
                group = "Matrix-related" if index < 7 else "Oxidative phosphorylation"
                first = (index % 7) * 32 + 1
                writer.add_outline_item(f"{group}, members {first}–{min(first + 31, 200)}",
                                        start + index, parent=parent)
        elif number == 12:
            for index, label in enumerate(("Original examples", "Longitudinal intervals",
                                           "Cross-sectional intervals")):
                writer.add_outline_item(label, start + index, parent=parent)
    if len(writer.pages) != 27:
        raise ValueError(f"Expected 27 supplement pages, found {len(writer.pages)}")
    writer.add_metadata({"/Title":"Supplementary Figures S1–S12",
                         "/Subject":"Muscle transcript responses and individual strength"})
    writer.write(folder / "Additional_file_1.pdf")
    writer.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=("core","main","supplement","all"), default="core")
    parser.add_argument("--inputs", type=Path, default=HERE.parent / "plot_inputs",
                        help="Directory with source_data/ and, for full rendering, atlas/.")
    parser.add_argument("--supplement-inputs", type=Path, help="Optional distinct input tree for S1–S5 and S11.")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    inp, out = args.inputs.resolve(), args.out.resolve()
    sinp = (args.supplement_inputs or inp).resolve()
    if any(src == out or src in out.parents for src in (inp, sinp)):
        parser.error("Select an output directory outside each input tree.")
    member_file = inp / "source_data/Fig3_two_pathways_all_members.tsv.gz"
    if not member_file.is_file():
        parser.error(f"Member estimates missing at {member_file}. See docs/figures.md.")
    if args.only in ("main", "all") and not (inp / "atlas/all_retained_nuclei_umap.tsv.gz").is_file():
        parser.error("Full main figures require the locally staged atlas and plot inputs described in docs/figures.md.")
    if args.only in ("supplement","all") and not (sinp / "atlas/display_gene_expression.tsv.gz").is_file():
        parser.error("The full supplement requires locally staged display expression and model tables. See docs/figures.md.")
    out.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLBACKEND","Agg")
    os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
    if args.only in ("core","main","all"):
        if args.only != "core":
            run("fig12.py", inp, out, "FIG12_PYTHON")
            run("fig45.py", inp, out, "FIG45_PYTHON")
            run("fig6.py", inp, out, "FIG6_PYTHON")
        run("fig3.py", inp, out, "FIG3_PYTHON")
        publish_main(out, (3,) if args.only == "core" else range(1, 7))
    if args.only in ("core","supplement","all"):
        supplement = out / "supplement"
        run("member_intervals.py", inp, supplement / "Figure_S12.pdf", "FIG3_PYTHON")
        if args.only != "core":
            run("supplement_panels.py", sinp, supplement / "panels", "SUPPLEMENT_PYTHON")
            run("spatial_supplement.py", inp, supplement / "Spatial_pages.pdf", "FIG6_PYTHON")
            assemble_supplement(supplement)


if __name__ == "__main__":
    main()
