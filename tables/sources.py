"""Map the article's source result tables and archive indexes to worksheet records."""
import collections
import csv
import gzip
import math
import re
from content import CLINICAL, RESOURCES, SHEETS, STATS, STUDIES

SCREEN="S_all_strength_volcano.tsv.gz"
CACHED_HITS="screen/Primary_gene_BH05.tsv"


NUMERIC=re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")
CJK=re.compile(r"[\u3400-\u9fff]")
ID_FIELD=re.compile(r"^(?:.*_id|id|barcode|symbol|gene_symbol|name|sample|donor|cell|gene|chromosome|participant|source|anchor_cell)$",re.I)
GROUPS_FOR={2:{"S02"},3:{"S02","S03","S04"},4:{"S06","S07","S09"},5:{"S03","S04","S05"},6:{"S08","S10"}}


def data(path):
    opener=gzip.open if str(path).endswith(".gz") else open
    with opener(path,"rt",encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t")
        headers=[value or "Correlation setting" for value in next(reader)]
        return headers,list(reader)


def screen_hits(path):
    fields,rows=data(path)
    idx=fields.index("BH_endpoint_layer")
    return fields,[r for r in rows if r[idx] not in ("NA","","nan") and float(r[idx])<.05]


def clean(key,item):
    if not isinstance(item,str) or item=="": return item if item!="" else None
    if CJK.search(item): raise ValueError(f"Unexpected non-English field in {key}")
    if item in ("True","False","TRUE","FALSE"): return item.lower()=="true"
    if NUMERIC.fullmatch(item) and not ID_FIELD.search(key):
        if len(item.split(".")[0].lstrip("+-"))>15 or (item.startswith("0") and len(item)>1 and item[1].isdigit()): return item
        number=float(item)
        if math.isfinite(number):
            return int(item) if re.fullmatch(r"[+-]?\d+",item) else number
    return item


def make_rows(records, omit=()):
    fields=[k for k in records[0] if k not in omit]
    return fields,[[r.get(k) for k in fields] for r in records]


def portal(acc):
    if acc=="E-MTAB-15009": return RESOURCES[0][-1]
    if acc=="PXD056664": return RESOURCES[1][-1]
    return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="+acc


def figure_group(name):
    if name.startswith(("atlas/","fig12/","Fig2_","S_all_training_")): return 2
    if name.startswith(("member_","Fig3_","reviewed/")): return 3
    if name.startswith(("fig45/Fig5_","fig45/protein_")): return 4
    if name.startswith(("fig45/Fig4_","fig45/rna_","fig45/S_all","open_rna/","Fig4_","S_all_strength_")): return 5
    if name.startswith("fig6/"): return 6
    return 7


def collect(number,source,history,figures,matrix,volumes):
    tabs=[]
    def add(name,description,headers,rows,origin):
        tabs.append((name,description,headers,rows,origin))
    if number==1:
        add("Study designs","Participants contributing to each analysis. Sample overlap is described by study.",
            ["Accession","Modality","Design","Participants","Sample structure","Role","Original data URL"],
            [(*s,portal(s[0])) for s in STUDIES],"Original study repositories")
        add("Strength endpoints","The original phenotype and comparison determine the interpretation of each effect.",
            ["Accession","Outcome","Participants","Design","Model outcome","Covariates","Reported effect","Clinical source and measurement","Clinical source URL"],
            CLINICAL,"Original clinical tables and public study records")
        add("Statistical interpretation","Model definitions, units, correction families and unavailable entries.",
            ["Field or term","Definition","Interpretation"],STATS,"Manuscript methods")
        add("Resource credits","Source resources used in the study and their documentation.",
            ["Resource","Use","Attribution and interpretation","Source URL"],RESOURCES,"Original providers")
    elif number in SHEETS:
        for name,key,description in SHEETS[number]:
            fields,records=data(source/key)
            if number==3 and name=="Atlas pages":
                page_col=fields.index("supplement_page")
                fields+=["S3_atlas_page","S1_to_S11_book_page"]
                for row in records:
                    _,section,subpage=row[page_col].split("_")
                    page=(int(section)-1)*7+int(subpage)
                    row.extend([page,page+2])
                description="Legacy page key, standalone S3 atlas page and printed page in the complete S1–S11 supplement for all 400 memberships."
            add(name,description,fields,records,key)
        if number==5:
            fields,hits=screen_hits(source/SCREEN) if (source/SCREEN).exists() else data(source/CACHED_HITS)
            add("Gene screen BH results","Every gene meeting BH < 0.05 in a plotted endpoint-specific primary gene screen.",fields,hits,SCREEN)
        if number==3:
            add("Full member reconstruction","The archive represents all 11,537,728 membership-by-block rows through two lossless tables.",
                ["File or command","Use","Rows or keys"],[
                ["member_definitions_all.tsv.gz","MSigDB 2025.1.Hs membership. Keys are library, pathway and gene symbol.",721108],
                ["member_gene_model_values_all.tsv.gz","Model table with one row per unique gene symbol and block.",298352],
                ["member_source_feature_crosswalk.tsv.gz","Source-feature coverage for matching and unavailable entries.",612439],
                ["query_member_evidence.py --source-dir SOURCE","Check keys, completeness, all 16 blocks for every symbol, and every focal record.",11537728],
                ["query_member_evidence.py --source-dir SOURCE --pathway SET --output results.tsv","Export a single full pathway. Use --block to select an endpoint.",9420]
                ],"Files inside Figure_source_tables.tar.gz; scripts/query_member_evidence.py")
        subset=[r for r in figures if figure_group(r["archive_member"])==number]
        add("Full figure sources","Complete archived tables for these figures, including full screens, coordinates and coverage where applicable.",
            *make_rows(subset),"Figure_source_tables.tsv")
        grouped=collections.Counter(r["group"] for r in history)
        add("Related historical results","Supplementary Table 7 indexes every original table, its version, complete archive member and checksum.",
            ["Group","Analysis domain","Indexed tables","Lookup"],[
                [g,next(r["group_title"] for r in history if r["group"]==g),grouped[g],"Supplementary Table 7 / Historical tables"] for g in sorted(GROUPS_FOR[number])],"Historical_tables.tsv")
    elif number==7:
        by=collections.defaultdict(list)
        for r in history: by[r["group"]].append(r)
        add("Archive groups","Counts describe files and data rows. Different versions, cohorts and model families can overlap.",
            ["Group","Analysis domain","Indexed files","Data rows","Original source bytes"],[
            [g,r[0]["group_title"],len(r),sum(int(x["rows"]) for x in r),sum(int(x["bytes"]) for x in r)] for g,r in sorted(by.items())],"Historical_tables.tsv")
        add("Historical tables","Use the archive and member columns to retrieve any of the 921 records, including aliases for byte-identical files.",
            *make_rows(history,omit=("fields",)),"Historical_tables.tsv (includes every original column name)")
        add("Figure source tables","Full figure tables, including raw atlas coordinates and the reviewed Figure 3 denominator checks.",
            *make_rows(figures),"Figure_source_tables.tsv")
        add("Regulatory matrix files","Lossless RGLZ files and their paired JSON metadata. The matrix volume also includes the original verification manifest and decoder.",
            *make_rows(matrix),"Regulatory_matrix_files.tsv")
        add("Volume checksums","Each volume is validated by comparing extracted member bytes with the original SHA-256.",
            *make_rows(volumes),"Archive_volumes.tsv")
        add("File retrieval","Use the volume and archive member as a pair. Relative names resolve from the supplied full_results directory.",
            ["Item","How to use it"],[
                ["Archived historical results","Historical_tables.tsv maps all 921 source paths to 763 byte-unique payloads. Files from a single analysis group may share payloads with other groups."],
                ["One table","python scripts/read_release_table.py --full-results FULL_RESULTS --entry T0120 --output table.tsv.gz"],
                ["All rows for a gene set","Extract the two normalized member tables, then run scripts/query_member_evidence.py --source-dir SOURCE --pathway SET."],
                ["Matrix files","Use the listed path in Regulatory_matrices.tar. The manifest gives original array names, shapes, types and checksums. The included decoder restores numerical arrays."],
                ["Text data","Names may reflect older figures or model filters. Source tables preserve their exact original bytes and numerical values. See Table 1 for units and family definitions."],
                ["Distribution","This index identifies release attachments by name. Portal URLs in Table 1 identify the underlying original studies. No public repository identifier for this derived release has been assigned."]
            ],"Release package")
    return tabs

