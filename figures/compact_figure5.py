"""Remove three obsolete figure-heading rules and trim Figure 5 at its top edge."""
import argparse
from io import BytesIO
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter
from pypdf.generic import DecodedStreamObject, NameObject, RectangleObject


WIDTH_MM, SOURCE_HEIGHT_MM, FINAL_HEIGHT_MM = 170, 166, 149
PT_PER_MM = 72 / 25.4
# Main Figure 5's three old heading rules, measured in PDF page coordinates (pt).
# Each entry contains x0, x1, and its y coordinate measured from the bottom.
RULES = (
    (5.354331, 476.535433, 439.370079),
    (8.031496, 281.102362, 422.362205),
    (297.165354, 476.535433, 422.362205),
)


def trimmed_pdf(source, destination):
    reader=PdfReader(BytesIO(source.read_bytes()))
    if len(reader.pages)!=1:
        raise ValueError("Expected a single-page figure")
    writer=PdfWriter()
    writer.clone_document_from_reader(reader)
    page=writer.pages[0]
    width,height=map(float,(page.mediabox.width,page.mediabox.height))
    if abs(width/PT_PER_MM-WIDTH_MM)>.01 or abs(height/PT_PER_MM-SOURCE_HEIGHT_MM)>.01:
        raise ValueError("Expected the original 170 × 166 mm Figure 5 canvas")
    text=page.extract_text().replace(" ","")
    if not all(t in text for t in ("11,684","23/32","7/15")):
        raise ValueError("Input is missing Figure 5’s gene-model or target-set identifiers")
    raw=page.get_contents().get_data()
    removed=[]
    for x1,x2,y in RULES:
        pieces=(f"{x1:.6f}",f"{y:.6f}","m",f"{x2:.6f}",f"{y:.6f}","l","S")
        pattern=rb"(?m)^"+rb"\s+".join(re.escape(s.encode("ascii")) for s in pieces)+rb"\s*?(?=\n|$)"
        raw,n=re.subn(pattern,b"",raw)
        removed.append(n)
    if removed not in ([0,0,0],[1,1,1]):
        raise ValueError(f"Expected all three identified rules or a clean source canvas; saw {removed}")
    if any(removed):
        # Preserve every other byte of the decoded painting instructions.
        cleaned=DecodedStreamObject()
        cleaned.set_data(raw)
        page[NameObject("/Contents")]=writer._add_object(cleaned.flate_encode())
    left,bottom,right,_=map(float,page.mediabox)
    bounds=RectangleObject((left,bottom,right,bottom+FINAL_HEIGHT_MM*PT_PER_MM))
    page.mediabox=bounds
    page.cropbox=RectangleObject(bounds)
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.open("wb") as output:
        writer.write(output)
    return sum(removed)


def trimmed_svg(source,destination):
    """Crop the SVG viewport, preserving its embedded data layers and coordinates."""
    svg=source.read_bytes()
    marker=re.search(rb"<svg\b[^>]+>",svg)
    if marker is None:
        raise ValueError("SVG root missing")
    root=marker.group()
    vb=re.search(rb'\bviewBox="([^"]+)"',root)
    x,y,w,h=map(float,vb.group(1).split())
    if abs(h/PT_PER_MM-SOURCE_HEIGHT_MM)>.01 or abs(w/PT_PER_MM-WIDTH_MM)>.01:
        raise ValueError("SVG has an unexpected size")
    newh=FINAL_HEIGHT_MM*PT_PER_MM
    newbox=f'viewBox="{x:g} {y+h-newh:.9f} {w:.9f} {newh:.9f}"'.encode()
    root=re.sub(rb'\bviewBox="[^"]+"',newbox,root,count=1)
    root=re.sub(rb'\bheight="[^"]+"',f'height="{newh:.9f}pt"'.encode(),root,count=1)
    svg=svg[:marker.start()]+root+svg[marker.end():]
    expected=[(x1,h-rule_y,x2,h-rule_y) for x1,x2,rule_y in RULES]
    removed=[0,0,0]
    def remove_rule(match):
        d=re.search(rb'\bd="([^"]+)"',match.group())
        if not d:
            return match.group()
        parts=d.group(1).split()
        if len(parts)==6 and parts[0]==b"M" and parts[3]==b"L":
            xy=tuple(float(parts[k]) for k in (1,2,4,5))
            for i,coords in enumerate(expected):
                if all(abs(a-b)<.00002 for a,b in zip(xy,coords)):
                    removed[i]+=1
                    return b""
        return match.group()
    svg=re.sub(rb"<path\b[^>]+/>",remove_rule,svg)
    if removed not in ([0,0,0],[1,1,1]):
        raise ValueError(f"Ambiguous SVG heading rules: {removed}")
    destination.parent.mkdir(parents=True,exist_ok=True)
    destination.write_bytes(svg)
    return sum(removed)


def rasterize(pdf,output,dpi):
    output.parent.mkdir(parents=True,exist_ok=True)
    try:
        import fitz
    except ImportError:
        fitz=None
    if fitz is not None:
        with fitz.open(pdf) as document:
            document[0].get_pixmap(dpi=dpi,alpha=False).save(output)
        return
    try:
        import pypdfium2
    except ImportError:
        pypdfium2=None
    if pypdfium2 is not None:
        with pypdfium2.PdfDocument(str(pdf)) as document:
            image=document[0].render(scale=dpi/72).to_pil()
            image.save(output,dpi=(dpi,dpi))
        return
    executable=shutil.which("pdftoppm")
    if not executable:
        raise ImportError("PNG export requires PyMuPDF, pypdfium2, or pdftoppm")
    with TemporaryDirectory() as temporary:
        prefix=Path(temporary)/"figure"
        subprocess.run([executable,"-singlefile","-r",str(dpi),"-png",str(pdf),str(prefix)],check=True)
        shutil.copyfile(prefix.with_suffix(".png"),output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf",required=True,type=Path)
    parser.add_argument("--out-pdf",required=True,type=Path)
    parser.add_argument("--svg",type=Path)
    parser.add_argument("--out-svg",type=Path)
    parser.add_argument("--out-png",type=Path)
    parser.add_argument("--dpi",type=int,default=450)
    args=parser.parse_args()
    if bool(args.svg)!=bool(args.out_svg):
        parser.error("--svg and --out-svg must be supplied together")
    removed=trimmed_pdf(args.pdf,args.out_pdf)
    print(f"PDF: 170 × 149 mm; {removed} obsolete heading rules removed")
    if args.svg:
        print(f"SVG: {trimmed_svg(args.svg,args.out_svg)} obsolete heading rules removed")
    if args.out_png:
        rasterize(args.out_pdf,args.out_png,args.dpi)


if __name__=="__main__":
    main()
