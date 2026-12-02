# Analysis code for skeletal muscle training and individual strength

This repository accompanies *Matrix transcript responses to resistance training and their relation to individual strength in human skeletal muscle*. It follows the same named genes from average responses in independent training studies into cohorts with measured strength. Fibre-specific protein estimates, unsigned RNA target-expression scores, spatial measurements and donor covariance address additional questions in the paper.

## Reproduce Figure 3 and Supplementary Figure S12

From the repository root, use a Python environment with NumPy, pandas and Matplotlib. For the published Figure 3 layout the Linux CPU environment used NumPy 2.2.6, pandas 2.3.3 and Matplotlib 3.10.9. In an active Python 3.12 environment, install the plotting libraries and render the figure with

```bash
python -m pip install numpy==2.2.6 pandas==2.3.3 matplotlib==3.10.9
python figures/render.py --only core --out ../muscle-fig3
```

The command draws `figures/Figure_3.pdf` (also PNG and SVG) and `supplement/Figure_S12.pdf` under the output directory. Both use the bundled aggregate table of 400 gene-set memberships across 16 study blocks (6,400 rows). The output includes the selected members and endpoint estimates. Each plot is computed from the tabulated estimates. This path requires no clinical supplements or network access.

To check the numbers directly with the Python standard library:

```bash
python check_results.py
```

Among the 156 matrix-related genes measured in both training cohorts, 108 had positive mean-change estimates in both. Of these, 101 had an estimable slope in the separate 18-man leg-press cohort. The slopes were positive for 41 genes and negative for 60, and 99 pointwise confidence intervals contained zero. The check also reads the primary and baseline-adjusted FUS estimates, MTF1 and TFAM target coverage, and the five covariance estimates for each of the 24 reported relations. The supplied summaries retain the original units and correction families.

## Recalculate the studies and reproduce the other figures and tables

| Task | Start here | Inputs and scope |
| --- | --- | --- |
| Calculate model estimates | [Analysis instructions](analysis_source/README.md) | Fetch public expression and clinical data, rebuild local sample links and use the recorded Linux CPU environments. The analyses include the paired-leg nuclear comparison, four tissue training comparisons, five RNA strength endpoints, protein models, spatial estimates and donor covariance. |
| Rebuild all six main and twelve supplementary figures | [Figure instructions and required inputs](docs/figures.md) | The complete illustrations also use nuclear expression, participant-level plot coordinates and spatial measurements. The guide identifies the source of each and how to stage the inputs. |
| Generate the seven supplementary workbooks | [Table instructions](docs/tables.md) | The study-design workbook runs directly from the code. The full seven-workbook build reads source TSVs and archive indexes, or an authorized tabular cache. |
| Find the source of each result | [Manuscript-to-code index](docs/manuscript-map.md) | Maps manuscript sections, figures and supplementary tables to the scientific programs and cohort designs. |

For the study-design workbook, install `openpyxl` and run:

```bash
python tables/build.py --only 1 --output-dir ../muscle-tables
```

Whole-study calculations use separate working directories. The analysis documentation distinguishes inputs derived from public metadata from the three original nuclear annotation files needed to reconstruct the reviewed cell labels. The workflow rebuilds the donor order from its inputs. Some supplementary outputs also use archived table inventories. Study accession links are provided in the source manifests and Supplementary Table 1. See [third-party resource credits](THIRD_PARTY.md) before retrieving or redistributing any source data.

The repository citation is in [CITATION.cff](CITATION.cff). Cite the paper and the original studies or resources used in a reanalysis.
