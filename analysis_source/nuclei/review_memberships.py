"""Apply the read-only manual cluster decisions to fresh per-library barcode calls."""
import sys
from pathlib import Path
from run import apply_review, read_rows

if __name__=="__main__":
    out=Path(sys.argv[1]).resolve()
    samples=[row["sample_id"] for row in read_rows(out/"sample_sheet.tsv")]
    count=apply_review(out,samples)
    print(f"Verified {count} cluster marker tables and {len(samples)} complete barcode ledgers")
