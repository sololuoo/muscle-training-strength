# Reproducing Supplementary Tables 1–7

The seven workbooks are named `Additional_file_2.xlsx` through `Additional_file_8.xlsx`. They contain 74 worksheets including the seven Contents sheets. Run the following commands from the repository root with Python 3.10 or later and openpyxl 3.1.5 (the version used for the independent comparison). The workbooks preserve the article's original statistical families, endpoint units, missing values, table order and corrected study descriptions.

```bash
python tables/build.py --only 1 --output-dir output/tables
python tables/build.py --inputs /path/to/table-inputs --output-dir output/tables
python tables/compare.py --reference /path/to/final-journal-workbooks \
  --rebuilt output/tables --report output/table-comparison.tsv
```

The first command builds the study-design workbook using the study records and endpoint definitions in `tables/content.py`. The next command builds all seven from tabular inputs. Only the final comparison command opens published Excel files.

## Inputs for the remaining workbooks

1. Place four publication inventories in the input directory. Their names are `Historical_tables.tsv`, `Figure_source_tables.tsv`, `Regulatory_matrix_files.tsv` and `Archive_volumes.tsv`. They describe archived results, including checksums and historical aliases. A numerical model run cannot supply these publication-era file records.
2. Supply the 45 source tables through one of the following routes. With the original archive, place `Figure_source_tables.tar.gz` beside the inventories. With the compact workbook cache, provide `Workbook_source_tables.tar.gz`, `Workbook_source_manifest.tsv` and `Workbook_cache_checksums.tsv` instead. Checks cover archived memberships and file digests. The cache contains all worksheet records used in the final tables, including the qualifying row of a 58,778-row RNA screen. The code also accepts a directory of calculated source tables with the relative paths listed in `tables/content.py`. Use `--source-dir /path/to/source-tables` and include the full `S_all_strength_volcano.tsv.gz` in that directory. This route applies the original within-endpoint BH filter to the complete screen.
3. Supply `Fig3_selected_members_all_endpoints.tsv` in the input directory, or point `--selected-members` to that file under the Figure 3 renderer's output. This is the published interval-based display selection. Twelve distinct genes contribute five endpoint records each. The table preserves effect scale, confidence limits, original multiplicity fields, direction and unavailable estimates.

Individual protein pairs, nuclear-class counts per library, donor coordinates and spatial spot rows are read locally for aggregation. Full primary input files, donor-linked source tables and third-party resource memberships are obtained under their original access conditions. The public repository includes the tabulation code and study descriptions. Access to the corresponding source inputs is required for the complete seven-workbook rebuild. The final submitted workbooks provide their aggregate estimates for direct reading. File inventories give fingerprints for historical outputs, while access to the volumes depends on their distribution route.

The archive sheet retains its published command examples verbatim. The original archive reader and member-query examples refer to the historical release's script locations. Read the current repository instructions before using them with an authorized copy of those volumes.

| Supplementary table | Article content | Data handling |
|---|---|---|
| 1 | Study designs, strength endpoints, statistics, resource credits | Incorporates the two training protocols in GSE117525, 51 men per cross-sectional endpoint (49 shared, 53 unique), the per-participant unit limitation of GSE137832, and the terminal paired-leg estimand. |
| 2 | Nucleus atlas and training | Aggregates paired coverage, composition and fraction changes by cell class. Uses donor-pair mean expression and competitive enrichment as separate results. |
| 3 | Member-level training and strength estimates | Includes all 400 illustrated memberships across 16 blocks, 400 atlas page assignments and the 60 Figure 3c endpoint records. Preserves both endpoint-specific confidence-interval denominators and the original testing families. |
| 4 | Fibre proteomics | Keeps protein and group-specific model estimates, with observed-abundance counts by time, complete-pair changes, and ranges of omitted-participant estimates. |
| 5 | RNA strength | Keeps endpoint screen sizes and intervals, summarizes donor coordinates and paired target expression, and reports every gene meeting its original within-endpoint BH threshold. |
| 6 | Spatial and regulatory | Aggregates donor, slide and spot statistics by the original configuration. All 24 covariance relations and five original model variants are tabulated. |
| 7 | Complete result inventory | Restores the archive index and checksums supplied with the paper. Removes sample-level filenames from the public historical index. |

## Comparison

`compare.py` checks sheet names and order, all cells (numeric, text, boolean and missing), endpoint labels, units, headers, internal and external hyperlinks, filters, row heights, column widths and the printed three-line rules. Numerical comparison tolerates only Excel serialization roundoff (relative tolerance 2 × 10⁻¹⁵, absolute tolerance 10⁻³⁰⁰). The final-edition test found no unequal numeric values. These checks compare cell contents and selected presentation attributes. File metadata such as ZIP creation time can differ.
