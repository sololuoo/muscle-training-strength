# Reproducing the figures

Run the commands below from the repository root. For Figure 3 and Figure S12, install NumPy, pandas and Matplotlib. The manuscript rendering used NumPy 2.2.6, pandas 2.3.3 and Matplotlib 3.10.9 for these two figures.

```bash
python -m pip install numpy==2.2.6 pandas==2.3.3 matplotlib==3.10.9
python figures/render.py --only core --out ../muscle-fig3
```

This draws `../muscle-fig3/figures/Figure_3.pdf`, with SVG and PNG counterparts, and `../muscle-fig3/supplement/Figure_S12.pdf` (three pages). The renderer reads one bundled aggregate table, `plot_inputs/source_data/Fig3_two_pathways_all_members.tsv.gz`. It contains 6,400 gene-by-comparison estimates, including unavailable estimates, for 400 distinct genes across 16 comparisons. The gene order, two-study signs, pointwise confidence intervals and multiple-testing results come from the table. The script also produces the gene counts and 60 selected gene–endpoint rows. The other bundled aggregates support independent checks of reported results.

The manuscript uses the human MSigDB 2025.1.Hs Hallmark collection. The two illustrated sets are HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION and HALLMARK_OXIDATIVE_PHOSPHORYLATION. Their membership is attributed to MSigDB, © Broad Institute, Inc., Massachusetts Institute of Technology, and Regents of the University of California, under CC BY 4.0. The study authors matched membership to gene identifiers, attached their model estimates, and selected two sets for display. The resource citation is Liberzon et al., *Cell Systems* (2015). [Hallmark collection](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H) · [Resource paper](https://doi.org/10.1016/j.cels.2015.12.004) · [MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Building the complete display inputs

Set `PLOT_INPUTS` to a new local directory for results derived from the source studies. Set `NUCLEI`, `NUCLEAR_MODELS`, `TRAINING`, `RNA`, `PROTEIN`, `SPATIAL` and `REGULATORY` to their respective analysis output directories. The rendering unit is a nucleus for UMAP markers, a participant for paired strength plots, and a capture spot for the spatial map. The corresponding records are reconstructed in the analysis environment.

| Output | Inputs to drawing | How to obtain the inputs |
|---|---|---|
| Figures 1–2, S1, S2, S4 | Nuclear coordinates, cellular marker expression and label anchors, donor-pair coverage, training differential expression, pathway ranks and sensitivity summaries | Finish the atlas, training and nuclear model stages. The training adapter gathers their tables. The atlas-label script calculates the density-based UMAP anchor and the within-gene relative mean for each displayed marker. |
| Figure 3, S3, S12 | Two sets × 200 members × 16 comparisons | Use the bundled estimate table or rebuild it from nuclear, whole-muscle and strength model outputs with `analysis_source/figure_sources/member_evidence.py`. |
| Figures 4–5, S5 | Fibre-specific protein models, paired FUS values, omitted-participant fits, five gene-level strength families, target RNA changes and adjusted scatter coordinates | The strength adapter extracts fitted results and calculates plotting coordinates from the numerical model arrays. The target RNA heatmap and the three paired protein data panels require local participant-linked data. The historical numerical file prefix `Fig5_` supplies final Figure 4 and `Fig4_` supplies final Figure 5. |
| Figure 6, S6–S11 | Slide dimensions, optical-mask membership, measured spot locations and expression, paired spatial estimates, and all 24 regulatory relationships and their sensitivity variants | Run the spatial and donor-covariance models, then the spatial and regulatory adapters. The renderer uses measured locations, mask flags and co-ordinates for the five donor pairs. It generates the ten slide maps from these measurements. |

Stage the figure tables as follows. Use the appropriate analysis environment for each adapter. `HALLMARK_RESOURCES` contains the versioned human GMT named in the analysis documentation. The nucleus atlas directory contains the four output files written by the reviewed atlas stage.

```bash
mkdir -p "$PLOT_INPUTS/source_data"
python analysis_source/figure_sources/training.py \
  --nuclear-models "$NUCLEAR_MODELS" --training "$TRAINING" \
  --data-dir "$HALLMARK_RESOURCES" --atlas "$NUCLEI/atlas" --render-inputs "$PLOT_INPUTS"
python figures/atlas_labels.py --inputs "$PLOT_INPUTS"
cp plot_inputs/source_data/Fig3_two_pathways_all_members.tsv.gz "$PLOT_INPUTS/source_data/"
python analysis_source/figure_sources/strength.py \
  --rna "$RNA" --protein "$PROTEIN" --render-inputs "$PLOT_INPUTS"
python analysis_source/figure_sources/spatial.py --spatial "$SPATIAL" --render-inputs "$PLOT_INPUTS"
python analysis_source/figure_sources/regulatory.py --regulatory "$REGULATORY" --render-inputs "$PLOT_INPUTS"
```

To recalculate the member table, run the following command with an empty output directory. Use the resulting `$MEMBERS/source_data/Fig3_two_pathways_all_members.tsv.gz` in the display tree.

```bash
python analysis_source/figure_sources/member_evidence.py \
  --training-dir "$TRAINING/results/training" --nuclear-results "$NUCLEAR_MODELS/results" \
  --pseudobulk-features "$PSEUDOBULK_FEATURES" --rna-outputs "$RNA" \
  --gmt-dir "$LICENSED_GMTS" --output-dir "$MEMBERS"
```

Exact reanalysis of the nuclear and regulatory branches depends on the reviewed nucleus-level annotations and matching rules described with the model code. The spatial comparison needs the deposited imagery to reconstruct the optical mask and the original choice of omitted pair for the sensitivity model. The plot code reads the numerical outputs from these stages. The complete rendering check used the authors’ frozen display inputs. The source-to-model reconstruction status is documented with the analyses.

## Drawing the full set

Use a Python environment with pypdf for the entry point and Figure 5 PDF trimming. The matplotlib renderers also require SciPy, NumPy and pandas, with Pillow for raster output. DejaVu Sans and Liberation Sans give the final figure metrics. On the validation machine the plotting environments were `scrna` for Figures 1–3, S1–S5, S11 and S12, `protein` for Figures 4–5, and `ST_rna` for Figure 6 and S6–S10. Numerical package versions are provided in `analysis_source/envs/`. Set `FIG12_PYTHON`, `FIG3_PYTHON`, `FIG45_PYTHON`, `FIG6_PYTHON`, `SUPPLEMENT_PYTHON` and `PDF_PYTHON` if distinct Python executables are required. By default, each renderer uses the entry point's interpreter.

```bash
python figures/render.py --only main --inputs "$PLOT_INPUTS" --out ../muscle-figures/main
python figures/render.py --only supplement --inputs "$PLOT_INPUTS" --out ../muscle-figures/supp
python figures/render.py --only all --inputs "$PLOT_INPUTS" --out ../muscle-figures/complete
```

`--supplement-inputs OTHER_PLOT_INPUTS` supports an alternative complete input layout for S1–S5 and S11. S6–S10 and S12 use `--inputs`. The output contains `figures/Figure_1.pdf` through `Figure_6.pdf` and the bookmarked `supplement/Additional_file_1.pdf` (27 pages, including 14 member-atlas pages). The full supplement draws each statistical panel before assembly. S2 identifies both GSE117525 protocols. S4 labels its test significance as −log₁₀(P).
